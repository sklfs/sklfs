"""Assign joint VCF calls to SMMutDB model families and write the working background."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, ExitStack
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXECUTABLE = "smmutdb-intake.exe" if os.name == "nt" else "smmutdb-intake"
BLOCK = 1024 * 1024


def engine(path, directory):
    if path:
        path = path.resolve()
        if not path.is_file():
            raise ValueError(f"Missing --engine executable: {path}")
        return path
    installed = ROOT / "bin" / EXECUTABLE
    if installed.is_file():
        return installed
    compiler = os.environ.get("CXX") or shutil.which("c++") or shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise ValueError("A C++17 compiler is required. Set CXX or pass a compiled program with --engine.")
    binary = directory / EXECUTABLE
    subprocess.run([compiler, "-std=c++17", "-O3", str(ROOT / "src" / "intake.cpp"), "-o", str(binary)], check=True)
    return binary


def open_data(path, mode):
    return gzip.open(path, mode) if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else path.open(mode)


@contextmanager
def staged_output(path):
    if path.exists():
        raise FileExistsError(f"Output already exists: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=path.suffix, delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        yield temporary
    finally:
        temporary.unlink(missing_ok=True)


def publish(source, target):
    if os.name == "nt":
        source.rename(target)
    else:
        os.link(source, target)


def stream_scan(program, args, intake_path, background_path):
    mode = "all" if args.include_nonpass else "passed"
    command = [program, args.samples, background_path, mode]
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path, help="coordinate-sorted joint VCF (.vcf or .vcf.gz)")
    parser.add_argument("--samples", required=True, type=Path, help="TSV with sample, mother_group and role")
    parser.add_argument("--output", required=True, type=Path, help="new candidate TSV or TSV.gz")
    parser.add_argument("--background", required=True, type=Path, help="new per-record background TSV or TSV.gz")
    parser.add_argument("--engine", type=Path, help="precompiled smmutdb-intake executable")
    parser.add_argument("--include-nonpass", action="store_true", help="also emit failed or unevaluable candidate slots")
    args = parser.parse_args()
    if args.output.resolve() == args.background.resolve():
        parser.error("--output and --background must be different files")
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
            args.background.unlink()
            raise


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"intake: {error}")

