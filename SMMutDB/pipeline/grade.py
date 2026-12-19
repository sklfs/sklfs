"""Assign first-collection display tiers to nominated grapevine genotypes."""

import argparse
import csv
import gzip
import os
from collections import Counter
from itertools import groupby
from operator import itemgetter
from pathlib import Path
import sys
import tempfile
from typing import NamedTuple


SLOT = ("sample", "chrom", "pos", "ref", "alt")
TARGET = SLOT + ("target",)
INTAKE = ("sample", "mother_group", "chrom", "pos", "ref", "alt", "gt",
          "background_gt", "family", "model", "channel", "target", "vcf_gate", "reason")
GROUPS = ("outgroup_evaluable", "weak_groups", "credible_groups")
EVIDENCE = TARGET + ("focal_status",) + GROUPS
GRADED = INTAKE + ("focal_status", "focal_reason", *GROUPS, "outgroup_gate",
                   "sample_qc_gate", "tier", "decision_reason", "indexed")
TIERS = ("STRICT", "LENIENT_PRIORITY", "PENDING", "NOT_QUALIFIED")
QC_STATES = {
    "PASS": "PASS", "not_high_tail_no_clean_claim": "PASS",
    "FAIL_THRESHOLD": "FAIL_THRESHOLD", "high_tail_review_only": "FAIL_THRESHOLD",
    "UNABLE_TO_EVAL": "UNABLE_TO_EVAL", "unscored": "UNABLE_TO_EVAL",
    "NOT_RUN": "NOT_RUN",
}
COUNTEREVIDENCE = "background_partner_detected_in_both_protocols"
CLASSICAL = "simple_indel_hom_background_1_15"
EXPANDED_SHORT = "haplo_indel_het_background_1_15"
CHANNELS = {
    ("M1", "B11"): {"novel_snp"},
    ("M2", "B11"): {"novel_snp"},
    ("M3", "B21"): {CLASSICAL},
    ("M4", "B21"): {EXPANDED_SHORT, "haplo_indel_het_background_16_50",
                    "haplo_indel_hom_background_16_50"},
    ("M6", "B31"): {"novel_combo"},
}
RESEARCH_FAMILIES = {
    "C01": "M7", "C02": "M7", "C03": "M6",
    **{f"C{i:02d}": "M5" for i in range(4, 17)},
}
MISSING = {"", "."}


def read_table(path, required):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required).issubset(fields):
            raise ValueError(f"{path}: expected columns {', '.join(required)}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong number of fields")
            yield row


def sample_quality(path):
    result = {}
    if path:
        for row in read_table(path, ("sample", "qc_state")):
            sample, state = row["sample"], row["qc_state"]
            if not sample or sample in result or state not in QC_STATES:
                raise ValueError(f"Invalid or duplicate sample QC record: {sample!r}, {state!r}")
            result[sample] = QC_STATES[state]
    return result


def counterevidence(path):
    """Read independently reviewed C01/C02 partner redetections, keyed by slot."""
    result = {}
    if path:
        for row in read_table(path, ("slot_key", "model", "reason")):
            slot = tuple(row["slot_key"].split("|"))
            if (len(slot) != len(SLOT) or not all(slot) or row["model"] not in {"C01", "C02"}
                    or row["reason"] != COUNTEREVIDENCE or row.get("vcf_state", "PASS") != "PASS"
                    or row.get("grade", "not_qualified") != "not_qualified" or slot in result):
                raise ValueError(f"Invalid or duplicate partner-redetection record: {row['slot_key']}")
            result[slot] = row["model"]
    return result


class Decision(NamedTuple):
    tier: str
    reason: str
    outgroup_gate: str = "NOT_RUN"
    sample_qc_gate: str = "NOT_RUN"


def classify(row, focal, counts, qc, counter_model):
    family, model, channel = row["family"], row["model"], row["channel"]
    formal = (family, model) in CHANNELS
    if formal:
        if channel not in CHANNELS[family, model]:
            raise ValueError(f"Unexpected channel for {family}/{model}: {channel}")
    elif family != RESEARCH_FAMILIES.get(model):
        raise ValueError(f"Unrecognized family/model: {family}/{model}")

    if counter_model and (family != "M7" or model != counter_model or row["vcf_gate"] != "PASS"):
        raise ValueError("Partner redetection does not match a VCF-passing apparent-loss slot")
    if row["vcf_gate"] != "PASS":
        if row["vcf_gate"] not in {"FAIL_THRESHOLD", "UNABLE_TO_EVAL"} or row["target"] not in MISSING:
            raise ValueError("Invalid VCF nonpass record")
        if focal != "NOT_RUN":
            raise ValueError("Read evidence supplied for a VCF nonpass")
        return Decision("NOT_QUALIFIED", "vcf_" + row["vcf_gate"].lower())
    if row["target"] in MISSING:
        raise ValueError("VCF nomination missing its target allele")
    if not formal:
        if focal not in {"NOT_RUN", "LOCAL_EVIDENCE_ONLY", "UNABLE_TO_EVAL"}:
            raise ValueError(f"Formal focal status supplied for {model}: {focal}")
        if counter_model:
            return Decision("NOT_QUALIFIED", COUNTEREVIDENCE)
        return Decision("PENDING", "complex_branch_review")

    lenient_eligible = family in {"M1", "M2", "M3"}
    if focal == "BROAD_ONLY":
        return Decision("LENIENT_PRIORITY" if lenient_eligible else "PENDING", "broad_only")
    if focal in {"NOT_RUN", "FAIL_THRESHOLD", "UNABLE_TO_EVAL"}:
        return Decision("PENDING", "focal_" + focal.lower())
    if focal != "BOTH":
        raise ValueError(f"Unknown focal status for {model}: {focal}")
    if counts is None:
        return Decision("PENDING", "outgroups_not_assessed")
    evaluable, weak, credible = counts
    if evaluable < 10:
        return Decision("LENIENT_PRIORITY" if lenient_eligible else "PENDING",
                        "insufficient_outgroup_coverage", "UNABLE_TO_EVAL")
    if weak > 5 or credible > 3 or 4 * max(weak, credible) >= evaluable:
        return Decision("PENDING", "outgroup_sharing", "FAIL_THRESHOLD")
    if not lenient_eligible and channel != EXPANDED_SHORT:
        return Decision("PENDING", "channel_outside_priority_tiers", "PASS")
    if qc == "PASS":
        return Decision("STRICT", "all_gates_pass", "PASS", qc)
    if qc == "NOT_RUN":
        return Decision("PENDING", "sample_qc_not_run", "PASS", qc)
    return Decision("LENIENT_PRIORITY" if lenient_eligible else "PENDING",
                    "sample_qc_review", "PASS", qc)


def group_counts(evidence):
    if evidence is None:
        return None
    values = [evidence[name] for name in GROUPS]
    if all(value in {"", ".", "NA"} for value in values):
        return None
    if evidence["focal_status"] != "BOTH" or not all(value.isascii() and value.isdigit() for value in values):
        raise ValueError(f"Unexpected outgroup counts: {values}")
    evaluable, weak, credible = map(int, values)
    if max(weak, credible) > evaluable:
        raise ValueError("Outgroup sharing count exceeds the number of evaluable groups")
    return evaluable, weak, credible


def grade_stream(args, handle):
    qc = sample_quality(args.sample_qc)
    overrides = counterevidence(args.counterevidence)
    reads = iter(read_table(args.evidence, EVIDENCE)) if args.evidence else iter(())
    evidence = next(reads, None)
    key = itemgetter(*TARGET)
    slot_counts, targets = Counter(), Counter()
    writer = csv.DictWriter(handle, fieldnames=GRADED, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for slot, nominations in groupby(read_table(args.intake, INTAKE), key=itemgetter(*SLOT)):
        strongest = len(TIERS)
        seen = set()
        slot_family = None
        counter_model = overrides.pop(slot, None)
        for row in nominations:
            family, target = row["family"], row["target"]
            if target in seen or (slot_family and family != slot_family):
                raise ValueError(f"Duplicate nomination or inconsistent family at {slot}")
            seen.add(target)
            slot_family = family
            observed = None
            if evidence is not None and key(evidence) == key(row):
                observed = evidence
                evidence = next(reads, None)
            focal = observed["focal_status"] if observed else "NOT_RUN"
            try:
                counts = group_counts(observed)
                decision = classify(row, focal, counts, qc.get(row["sample"], "NOT_RUN"), counter_model)
            except ValueError as exc:
                raise ValueError(f"{slot}, target {target}: {exc}") from exc
            indexed = decision.tier != "NOT_QUALIFIED"
            if indexed:
                targets[family, decision.tier] += 1
            strongest = min(strongest, TIERS.index(decision.tier))
            values = dict(zip(GROUPS, counts if counts is not None else (".", ".", ".")))
            writer.writerow({**{name: row[name] for name in INTAKE}, **values, "focal_status": focal,
                             "focal_reason": observed.get("focal_reason", ".") if observed else ".",
                             "outgroup_gate": decision.outgroup_gate, "sample_qc_gate": decision.sample_qc_gate,
                             "tier": decision.tier, "decision_reason": decision.reason, "indexed": int(indexed)})
        slot_counts[slot_family, TIERS[strongest]] += 1
    if evidence is not None:
        raise ValueError(f"Evidence row missing from intake or out of order: {key(evidence)}")
    if overrides:
        print(f"{len(overrides)} partner-redetection records outside this intake.", file=sys.stderr)
    return slot_counts, targets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intake", type=Path, required=True, help="routed genotypes from intake")
    parser.add_argument("--evidence", type=Path, help="fragment evidence in intake order")
    parser.add_argument("--sample-qc", type=Path, help="TSV with sample and qc_state columns")
    parser.add_argument("--counterevidence", type=Path, help="reviewed C01/C02 partner redetections")
    parser.add_argument("--output", type=Path, required=True, help="graded genotypes (.tsv or .tsv.gz)")
    args = parser.parse_args()
    sources = (args.intake, args.evidence, args.sample_qc, args.counterevidence)
    if any(path and path.resolve() == args.output.resolve() for path in sources):
        parser.error("The output path must differ from the input paths.")
    with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as temp:
        temporary = Path(temp.name)
    try:
        opener = gzip.open if args.output.suffix == ".gz" else open
        with opener(temporary, "wt", encoding="utf-8", newline="") as handle:
            slots, targets = grade_stream(args, handle)
        os.replace(temporary, args.output)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"grade: {exc}\n")
    finally:
        temporary.unlink(missing_ok=True)
    print("family\ttier\tslots\tindexed_targets")
    for family, tier in sorted(slots.keys() | targets.keys(), key=lambda k: (k[0], TIERS.index(k[1]))):
        print(f"{family}\t{tier}\t{slots[family, tier]}\t{targets[family, tier]}")


if __name__ == "__main__":
    main()
