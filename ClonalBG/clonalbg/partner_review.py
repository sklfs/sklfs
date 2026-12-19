"""Recover C01/C02 background-partner redetections from follow-up assay tables."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import tempfile

from clonalbg.count import read_tsv

IDENTITY = ("sample", "chrom", "pos", "ref", "slot_key", "category")
DUAL = ("record_type", "bam_eval_tier", "partner_alleles", "credible_partners",
        "wide_den", "strict_den", "wide_allele_counts", "strict_allele_counts")
LOCAL_WINDOW = ("local_window_comparison", "local_evidence_status", "window_evidence_status",
                "local_reported_alleles", "window_reported_partners")
OUTPUT = ("slot_key", "chrom", "model", "record_type", "vcf_state", "grade", "reason", "partners")
REASON = "background_partner_detected_in_both_protocols"


def allele_set(value):
    alleles = json.loads(value)
    if not isinstance(alleles, list) or not all(isinstance(a, str) and a for a in alleles):
        raise ValueError("expected a JSON list of allele strings")
    if len(alleles) != len(set(alleles)):
        raise ValueError("repeated allele in assay list")
    return set(alleles)


def fragment_partners(row):
    if row["bam_eval_tier"] != "PARTNER_DETECTED":
        return set()
    candidates = allele_set(row["partner_alleles"])
    supported = candidates.copy()
    for protocol, minimum in (("wide", 3), ("strict", 4)):
        counts = json.loads(row[f"{protocol}_allele_counts"])
        denominator = int(row[f"{protocol}_den"])
        if denominator < 1 or not isinstance(counts, dict):
            raise ValueError(f"invalid {protocol} fragment measurement")
        for allele in candidates:
            n, forward, reverse = counts.get(allele, [0, 0, 0])
            if (not all(type(x) is int for x in (n, forward, reverse)) or min(forward, reverse) < 0
                    or forward + reverse != n or n > denominator):
                raise ValueError(f"invalid {protocol} counts for {allele}")
            if n < minimum or min(forward, reverse) == 0 or 10 * n < denominator:
                supported.discard(allele)
    if not supported or supported != allele_set(row["credible_partners"]):
        raise ValueError("reported partners disagree with the two fragment measurements")
    return supported


def window_partners(row):
    if (row["local_window_comparison"] != "REPRODUCED_ALL"
            or row["local_evidence_status"] != "LOCAL_PARTNER_SUPPORTED"):
        return set()
    same = allele_set(row["local_reported_alleles"]) & allele_set(row["window_reported_partners"])
    if row["window_evidence_status"] != "DUAL_ANCHOR_PARTNER_SUPPORTED" or not same:
        raise ValueError("local and two-anchor window assays disagree on the reported partner")
    return same


def collect(path, representation, seen):
    mixed = representation == "MIXED"
    required = IDENTITY + (LOCAL_WINDOW if mixed else DUAL)
    with read_tsv(path, required) as rows:
        alt = "ordered_ALT" if "ordered_ALT" in rows.fieldnames else "alt"
        if alt not in rows.fieldnames:
            raise ValueError(f"{path}: expected ordered_ALT or alt")
        for row in rows:
            if not mixed and row["record_type"] != representation:
                continue
            key = row["slot_key"]
            try:
                if None in row or None in row.values():
                    raise ValueError("wrong number of TSV columns")
                if row["category"] not in {"C01", "C02"}:
                    if mixed or row["bam_eval_tier"] == "PARTNER_DETECTED":
                        raise ValueError("partner review requires C01 or C02")
                    continue
                fields = [row[k] for k in ("sample", "chrom", "pos", "ref", alt)]
                if not all(fields) or "|".join(fields) != key or int(row["pos"]) < 1:
                    raise ValueError("raw VCF slot key disagrees with the sample or record fields")
                if key in seen:
                    raise ValueError("duplicate slot across assay records")
                seen.add(key)
                partners = window_partners(row) if mixed else fragment_partners(row)
                if not partners:
                    continue
                if not partners <= {row["ref"], *row[alt].split(",")}:
                    raise ValueError("reported partner is absent from the raw VCF allele list")
                if any(row.get(k, "PASS") != "PASS" for k in ("vcf_state", "vcf_gate")):
                    raise ValueError("partner redetection requires a VCF-passing slot")
                yield (key, row["chrom"], row["category"], representation, "PASS", "not_qualified",
                       REASON, json.dumps(sorted(partners), separators=(",", ":")))
            except (ValueError, KeyError, TypeError) as exc:
                raise ValueError(f"{path}:{rows.line_num} ({key}): {exc}") from exc


def add_arguments(parser: argparse.ArgumentParser):
    parser.add_argument("--snp", type=Path, help="SNP fragment assay TSV")
    parser.add_argument("--indel", type=Path, help="explicit-indel fragment assay TSV")
    parser.add_argument("--mixed", type=Path, help="mixed-record local and two-anchor window assay TSV")
    parser.add_argument("--output", required=True, type=Path, help="counterevidence TSV (.tsv or .tsv.gz)")


def run(args: argparse.Namespace):
    inputs = [(args.snp, "PURE_SNP"), (args.indel, "INDEL_REPRESENTATION"), (args.mixed, "MIXED")]
    if not any(path for path, _ in inputs):
        raise ValueError("supply at least one assay table")
    if any(path and path.resolve() == args.output.resolve() for path, _ in inputs):
        raise ValueError("output must differ from the assay tables")
    seen = set()
    records = [record for path, kind in inputs if path for record in collect(path, kind, seen)]
    records.sort(key=lambda r: (r[2], r[0]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=args.output.parent, prefix=".partner-review-")
    os.close(fd)
    temporary = Path(name)
    try:
        opener = gzip.open if args.output.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
        with opener(temporary, "wt", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(OUTPUT)
            writer.writerows(records)
        os.replace(temporary, args.output)
    finally:
        temporary.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
