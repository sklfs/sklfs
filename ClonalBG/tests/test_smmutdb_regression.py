"""Regression check against an external SMMutDB pure-515 fixture directory.

Pass ``--fixture-dir PATH`` when running directly, or set the
``CLONALBG_FIXTURE_DIR`` environment variable when running via pytest.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import os
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from clonalbg import cli

ENV_VAR = "CLONALBG_FIXTURE_DIR"


def read_tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run_regression(base: Path) -> None:
    fx = base / "fixture"
    if not fx.is_dir():
        raise FileNotFoundError(f"Missing fixture subdirectory under {base}")

    sums_file = base / "SHA256SUMS.txt"
    if sums_file.is_file():
        for line in sums_file.read_text(encoding="utf-8").splitlines():
            h, rel = line.split("  ", 1)
            p = base / rel
            if rel.startswith("fixture/") or p.is_file():
                obs = hashlib.sha256(p.read_bytes()).hexdigest()
                assert obs == h, f"Fixture SHA256 mismatch: {rel}"

    with tempfile.TemporaryDirectory(prefix="clonalbg_reg_") as tmp:
        d = Path(tmp)

        intake_out = d / "intake.tsv"
        bg_out = d / "background.tsv"
        cli.main([
            "intake",
            "--vcf", str(fx / "cohort.vcf.gz"),
            "--samples", str(fx / "samples.tsv"),
            "--include-nonpass",
            "--background", str(bg_out),
            "--output", str(intake_out),
        ])
        gold_intake = read_tsv(fx / "intake.tsv")
        obs_intake = read_tsv(intake_out)
        key_fields = (
            "sample", "mother_group", "chrom", "pos", "ref", "alt", "gt",
            "family", "model", "channel", "target", "vcf_gate", "reason",
        )
        obs_by_key = {tuple(r[k] for k in key_fields): r for r in obs_intake}
        for gr in gold_intake:
            k = tuple(gr[f] for f in key_fields)
            assert k in obs_by_key, f"Missing intake nomination: {k}"

        def run_grade(evidence=fx / "fragments.tsv", counter=fx / "counterevidence.tsv", expect_ok=True):
            out = d / "graded.tsv"
            try:
                cli.main([
                    "grade",
                    "--intake", str(fx / "intake.tsv"),
                    "--evidence", str(evidence),
                    "--sample-qc", str(fx / "sample_qc.tsv"),
                    "--counterevidence", str(counter),
                    "--output", str(out),
                ])
                if not expect_ok:
                    raise AssertionError("Expected failure but succeeded")
                return read_tsv(out)
            except SystemExit as exc:
                if expect_ok:
                    raise AssertionError(f"Unexpected failure: {exc}") from exc
                return None

        obs = run_grade()
        gold = read_tsv(fx / "expected_targets.tsv")
        assert obs == gold, f"Target mismatch: {len(obs)} vs {len(gold)}"

        rank = ["STRICT", "LENIENT_PRIORITY", "PENDING", "NOT_QUALIFIED"]
        slots = collections.defaultdict(list)
        for r in obs:
            slots["|".join(r[n] for n in ("sample", "chrom", "pos", "ref", "alt"))].append(r["tier"])
        obs_slots = [
            {"slot_key": k, "tier": min(ts, key=rank.index), "targets": str(len(ts))}
            for k, ts in slots.items()
        ]
        assert obs_slots == read_tsv(fx / "expected_slots.tsv"), "Slot mismatch"

        # Negative checks for malformed evidence ordering and duplicate counterevidence rows
        lines = (fx / "fragments.tsv").read_bytes().splitlines(True)
        bad_ev = d / "bad_ev.tsv"
        bad_ev.write_bytes(b"".join([lines[0], *reversed(lines[1:])]))
        run_grade(evidence=bad_ev, expect_ok=False)

        clines = (fx / "counterevidence.tsv").read_bytes().splitlines(True)
        bad_ce = d / "bad_ce.tsv"
        bad_ce.write_bytes(b"".join(clines + [clines[1]]))
        run_grade(counter=bad_ce, expect_ok=False)

        # Counterevidence override check
        empty_ce = d / "empty_ce.tsv"
        empty_ce.write_bytes(clines[0])
        without = run_grade(counter=empty_ce)
        changed = [(a["tier"], b["tier"]) for a, b in zip(obs, without) if a != b]
        assert changed and set(changed) == {("NOT_QUALIFIED", "PENDING")}, changed

        print(
            f"SMMutDB fixture regression verified: {len(slots)} slots, {len(obs)} targets, "
            f"intake matched {len(gold_intake)}/{len(gold_intake)}, "
            f"override changes={len(changed)}, negative_tests=2"
        )


def test_smmutdb_regression() -> None:
    env_dir = os.environ.get(ENV_VAR, "").strip()
    if not env_dir or not Path(env_dir).is_dir():
        import pytest

        pytest.skip(f"Set {ENV_VAR} to run the SMMutDB fixture regression test.")
    run_regression(Path(env_dir))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Run ClonalBG against an SMMutDB regression fixture.")
    parser.add_argument("--fixture-dir", type=Path, help=f"Path to fixture parent directory (or set {ENV_VAR})")
    args = parser.parse_args(argv)

    target = args.fixture_dir
    if target is None:
        env_dir = os.environ.get(ENV_VAR, "").strip()
        target = Path(env_dir) if env_dir else None

    if target is None:
        print(f"SKIP: pass --fixture-dir PATH or set {ENV_VAR} to run the SMMutDB regression fixture.")
        return 0

    run_regression(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
