"""Assign joint VCF calls to ClonalBG seven-class model families and infer working backgrounds."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXECUTABLE = "clonalbg-intake.exe" if os.name == "nt" else "clonalbg-intake"
BLOCK = 1024 * 1024


def find_source_root() -> Path:
    for candidate in (ROOT / "src", Path(__file__).resolve().parent / "src"):
        if (candidate / "intake.cpp").is_file():
            return candidate
    raise ValueError("Cannot locate C++ source directory containing intake.cpp")


def needs_rebuild(binary: Path, src_dir: Path) -> bool:
    if not binary.is_file():
        return True
    bin_mtime = binary.stat().st_mtime
    for src_file in src_dir.glob("*"):
        if src_file.suffix in {".cpp", ".hpp"} and src_file.stat().st_mtime > bin_mtime:
            return True
    return False


def engine(path: Path | None, directory: Path) -> Path:
    if path:
        path = path.resolve()
        if not path.is_file():
            raise ValueError(f"Missing --engine executable: {path}")
        return path
    src_dir = find_source_root()
    installed = Path(__file__).resolve().parent / "bin" / EXECUTABLE
    repo_bin = ROOT / "bin" / EXECUTABLE
    for candidate in (installed, repo_bin):
        if candidate.is_file() and not needs_rebuild(candidate, src_dir):
            return candidate
    compiler = os.environ.get("CXX") or shutil.which("c++") or shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise ValueError("A C++17 compiler is required. Set CXX or pass a compiled program with --engine.")
    installed.parent.mkdir(parents=True, exist_ok=True)
    target = installed
    try:
        subprocess.run(
            [compiler, "-std=c++17", "-O3", str(src_dir / "intake.cpp"), "-o", str(target)],
            check=True,
        )
        return target
    except OSError:
        binary = directory / EXECUTABLE
        subprocess.run(
            [compiler, "-std=c++17", "-O3", str(src_dir / "intake.cpp"), "-o", str(binary)],
            check=True,
        )
        return binary


def open_data(path: Path, mode: str):
    return gzip.open(path, mode) if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else path.open(mode)


@contextmanager
def staged_output(path: Path):
    if path.exists():
        raise FileExistsError(f"Output already exists: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=path.suffix, delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        yield temporary
    finally:
        temporary.unlink(missing_ok=True)


def publish(source: Path, target: Path):
    if os.name == "nt":
        source.rename(target)
    else:
        os.link(source, target)


def stream_scan(program: Path, args: argparse.Namespace, intake_path: Path, background_path: Path):
    mode = "all" if args.include_nonpass else "passed"
    command = [
        str(program),
        "--max-missing", str(args.max_missing),
        "--p-bg", str(args.p_bg),
        "--min-samples", str(args.min_samples),
        "--min-groups", str(args.min_groups),
        "--min-dp", str(args.min_dp),
        "--min-ad", str(args.min_ad),
        "--hom-dp", str(args.hom_dp),
        str(args.samples),
        str(background_path),
        mode,
    ]
    with open_data(args.vcf, "rb") as raw, open_data(intake_path, "wb") as output:
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as worker:
            def send():
                with worker.stdin as incoming:
                    try:
                        shutil.copyfileobj(raw, incoming, BLOCK)
                    except BrokenPipeError:
                        pass

            with ThreadPoolExecutor(max_workers=1) as threads:
                task = threads.submit(send)
                try:
                    with worker.stdout as results:
                        shutil.copyfileobj(results, output, BLOCK)
                    task.result()
                    if worker.wait():
                        raise ValueError("VCF processing failed; see the diagnostic above")
                except BaseException:
                    worker.kill()
                    raise


def add_arguments(parser: argparse.ArgumentParser):
    parser.add_argument("--vcf", required=True, type=Path, help="coordinate-sorted joint VCF (.vcf or .vcf.gz)")
    parser.add_argument("--samples", required=True, type=Path, help="TSV with sample_id/group_id (or sample/mother_group/role)")
    parser.add_argument("--output", required=True, type=Path, help="output candidate TSV or .tsv.gz")
    parser.add_argument("--background", required=True, type=Path, help="output per-record background TSV or .tsv.gz")
    parser.add_argument("--engine", type=Path, help="precompiled clonalbg-intake executable")
    parser.add_argument("--include-nonpass", action="store_true", help="also emit failed or unevaluable candidate slots")
    parser.add_argument("--max-missing", type=float, default=0.50, help="maximum site missingness fraction (default 0.50)")
    parser.add_argument("--p-bg", type=float, default=0.99, help="minimum normalized PL posterior to support a background genotype (default 0.99)")
    parser.add_argument("--min-samples", type=int, default=5, help="minimum supporting derived samples for a background genotype (default 5)")
    parser.add_argument("--min-groups", type=int, default=3, help="minimum supporting clonal groups for a background genotype (default 3)")
    parser.add_argument("--min-dp", type=int, default=8, help="minimum VCF FORMAT/DP for novel variant nomination (default 8)")
    parser.add_argument("--min-ad", type=int, default=2, help="minimum VCF target AD for novel variant nomination (default 2)")
    parser.add_argument("--hom-dp", type=int, default=20, help="minimum VCF DP/AD for apparent-loss homozygote checks (default 20)")


def run(args: argparse.Namespace):
    if args.output.resolve() == args.background.resolve():
        raise ValueError("--output and --background must be different files")
    with tempfile.TemporaryDirectory() as scratch, ExitStack() as stack:
        directory = Path(scratch)
        program = engine(args.engine, directory)
        intake_path = stack.enter_context(staged_output(args.output))
        background_path = stack.enter_context(staged_output(args.background))
        compressed_bg = args.background.suffix.lower() in {".gz", ".bgz", ".bgzf"}
        raw_bg = directory / "background.tsv" if compressed_bg else background_path
        stream_scan(program, args, intake_path, raw_bg)
        if compressed_bg:
            with raw_bg.open("rb") as source, gzip.open(background_path, "wb") as out:
                shutil.copyfileobj(source, out, BLOCK)
        publish(background_path, args.background)
        try:
            publish(intake_path, args.output)
        except BaseException:
            args.background.unlink(missing_ok=True)
            raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        run(args)
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"intake: {error}")


if __name__ == "__main__":
    main()
