"""Check outputs from the example joint VCF, including rejected genotypes."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path


HERE = Path(__file__).resolve().parent
# Position, family, model, tier, target labels, number of evaluable outgroups.
SITES = (
    (201, "M1", "B11", "STRICT", ("G",), 11),
    (501, "M2", "B11", "LENIENT_PRIORITY", ("G",), None),
    (801, "M3", "B21", "STRICT", ("A",), 11),
    (1101, "M4", "B21", "STRICT", ("ACC",), 11),
    (1401, "M5", "C06", "PENDING", ("T",), None),
    (1701, "M6", "B31", "PENDING", ("G,A",), 11),
    (2001, "M7", "C01", "PENDING", ("C",), None),
    (2301, "M6", "C03", "PENDING", ("C", "CT"), None),
    (2601, "M1", "B11", "NOT_QUALIFIED", (".",), None),
    (2901, "M1", "B11", "STRICT", ("A", "C"), 11),
    (3201, "M1", "B11", "STRICT", ("A",), 11),
)


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: expected {expected!r}, found {actual!r}")


def check_grades(path):
    rows = read_table(path)
    by_target = {(int(r["pos"]), r["target"]): r for r in rows}
    check(len(by_target), len(rows), "unique position/target keys")
    wanted = {(pos, target) for pos, _, _, _, targets, _ in SITES for target in targets}
    check(sorted(by_target), sorted(wanted), "position/target keys")
    slots = defaultdict(set)
    indexed = Counter()
    for pos, family, model, tier, targets, groups in SITES:
        for target in targets:
            r = by_target[pos, target]
            label = f"chrDemo:{pos} ({target})"
            check((r["sample"], r["mother_group"], r["chrom"]), ("D01", "G01", "chrDemo"), label)
            check((r["family"], r["model"], r["tier"]), (family, model, tier), label)
            observed = tuple(r[f] for f in ("outgroup_evaluable", "weak_groups", "credible_groups"))
            check(observed, (str(groups), "0", "0") if groups is not None else (".", ".", "."), label)
            check(r["indexed"], "0" if target == "." else "1", label)
            slots[family, tier].add((r["sample"], r["chrom"], pos, r["ref"], r["alt"]))
            indexed[family, tier] += int(r["indexed"])
    return {(f, t, str(len(keys)), str(indexed[f, t])) for (f, t), keys in slots.items()}


def count_rows(path):
    return [tuple(row[f] for f in ("family", "tier", "slots", "indexed_targets")) for row in read_table(path)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grades", type=Path, required=True)
    parser.add_argument("--counts", type=Path, help="family summary printed by grade.py")
    parser.add_argument("--fragments", type=Path, help="fresh output from evidence/count.py")
    args = parser.parse_args()
    try:
        expected = sorted(count_rows(HERE / "expected_counts.tsv"))
        check(sorted(check_grades(args.grades)), expected, "counts inferred from target rows")
        if args.counts:
            check(sorted(count_rows(args.counts)), expected, "family summary")
        if args.fragments:
            saved = read_table(HERE / "fragments.tsv")
            recounted = read_table(args.fragments)
            check(len(recounted), len(saved), "fragment rows")
            for row, reference in zip(recounted, saved):
                check(row, reference, f"fragment counts at {reference['pos']} ({reference['target']})")
    except (OSError, KeyError, ValueError) as exc:
        parser.exit(1, f"Example check failed: {exc}\n")
    print("Example passed: 11 genotypes, 12 indexed targets and one rejected genotype.")


if __name__ == "__main__":
    main()
