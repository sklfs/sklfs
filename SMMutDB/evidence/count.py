"""Count focal and outgroup fragments for the first-collection SNP, indel and allele-pair channels."""

import argparse
import csv
import gzip
import os
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

import fragments
import haplotypes


KEY = ("sample", "chrom", "pos", "ref", "alt", "target")
COLUMNS = (
    *KEY,
    "focal_status",
    "focal_reason",
    "raw_fragments",
    "raw_lower_bound",
    "broad_n",
    "stringent_n",
    "broad_target",
    "stringent_target",
    "outgroup_evaluable",
    "weak_groups",
    "credible_groups",
)
FORMAL = {"B11": {"M1", "M2"}, "B21": {"M3", "M4"}, "B31": {"M6"}}


@contextmanager
def read_tsv(path, required):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = rows.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(
                f"{path}: expected unique column names including {', '.join(required)}"
            )
        yield rows


def read_roster(path):
    groups = {}
    seen = set()
    with read_tsv(path, ("sample", "mother_group", "role")) as rows:
        for row in rows:
            name, group, role = (row[k] for k in ("sample", "mother_group", "role"))
            if not name or name in seen or role not in {"derived", "control"}:
                raise ValueError(f"Invalid or duplicate sample in {path}: {row!r}")
            seen.add(name)
            if role == "derived":
                if not group or group == ".":
                    raise ValueError(f"Missing mother group for {name}")
                groups[name] = group
    if not groups:
        raise ValueError("No derived plants in sample roster")
    return groups


def read_paths(path, groups):
    paths = {}
    with read_tsv(path, ("sample", "bam")) as rows:
        for row in rows:
            sample = row["sample"]
            if sample in paths or not row["bam"]:
                raise ValueError(f"{path}: duplicate sample or empty BAM path for {sample}")
            paths[sample] = (path.parent / row["bam"]).resolve()
    if paths.keys() != groups.keys():
        raise ValueError(
            "BAM manifest must cover exactly the derived samples; "
            f"missing={sorted(groups.keys() - paths.keys())}, extra={sorted(paths.keys() - groups.keys())}"
        )
    return paths


@contextmanager
def alignment(pysam, path, sample, lengths):
    with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
        if dict(zip(bam.references, bam.lengths)) != lengths:
            raise ValueError(f"BAM and FASTA sequence dictionaries differ: {path}")
        if {rg.get("SM") for rg in bam.header.to_dict().get("RG", [])} != {sample}:
            raise ValueError(f"BAM read-group SM does not match {sample}: {path}")
        yield bam


@dataclass
class Measurement:
    broad_n: int = None
    known_broad_n: int = None
    tight_n: int = None
    broad: tuple = ()
    tight: tuple = ()
    raw: int = None
    raw_lower_bound: int = None
    reason: str = ""
    state: str = ""


def triplet(view, allele):
    strands = view["strands"].get(allele, {})
    return (view["counts"].get(allele, 0), strands.get("fwd", 0), strands.get("rev", 0))


def supported(triple, total, minimum, divisor):
    count, forward, reverse = triple
    return count >= minimum and forward > 0 and reverse > 0 and divisor * count >= total


class Candidate:
    def __init__(self, row, groups, fasta):
        self.key = {k: row[k] for k in KEY}
        self.sample = row["sample"]
        if self.sample not in groups or groups[self.sample] != row["mother_group"]:
            raise ValueError(
                f"Candidate's derived sample or mother group differs from the roster: {self.key}"
            )
        self.group = groups[self.sample]
        self.chrom = row["chrom"]
        self.pos = int(row["pos"])
        self.model = row["model"]
        self.family = row["family"]
        if self.family not in FORMAL[self.model]:
            raise ValueError(f"Unexpected family for {self.model}: {self.family}")
        self.alleles = (row["ref"], *row["alt"].split(","))
        self.targets = tuple(row["target"].split(","))
        self.indices = tuple(self.alleles.index(a) for a in self.targets)
        if len(self.targets) != (2 if self.model == "B31" else 1) or len(set(self.targets)) != len(
            self.targets
        ):
            raise ValueError(f"Unexpected target allele(s): {self.key}")
        if (
            self.pos < 1
            or fasta.fetch(self.chrom, self.pos - 1, self.pos - 1 + len(row["ref"])).upper()
            != row["ref"]
        ):
            raise ValueError(f"VCF REF differs from reference FASTA: {self.key}")
        self.window = self.window_reason = None
        if self.family == "M4":
            self.window, self.window_reason = haplotypes.make_window(
                fasta, (self.chrom, self.pos, row["ref"], row["alt"])
            )

    def measure(self, bam, fasta, focal):
        if self.family == "M4":
            if self.window_reason:
                return Measurement(reason=self.window_reason, state="UNABLE_TO_EVAL")
            e = haplotypes.count_window(bam, self.window, focal_depth_hold=focal)
            if e["why"]:
                return Measurement(
                    raw_lower_bound=e.get("raw_at_least"), reason=e["why"], state="FAIL_THRESHOLD"
                )
            m = Measurement(
                e["broad_n"],
                e["known_broad_n"],
                e["tight_n"],
                tuple(e["broad"][i] for i in self.indices),
                tuple(e["tight"][i] for i in self.indices),
                e["raw"],
            )
            if focal:
                m.reason = haplotypes.focal_outcome(e, self.indices[0])
                if m.reason == "focal_technical_pass":
                    m.state = "BOTH"
                elif m.reason == "focal_target_tight_requirement":
                    m.state = "BROAD_ONLY"
                else:
                    m.state = "FAIL_THRESHOLD"
            return m
        classical = self.family == "M3"
        if classical:
            counts = fragments.exact_indel_counts(bam, fasta, self.chrom, self.pos, self.alleles)
            if counts is None:
                return Measurement(reason="unmeasurable_event_or_flank", state="UNABLE_TO_EVAL")
            prior, broad, tight = counts
        else:
            broad, tight = fragments.snp_counts(bam, self.chrom, self.pos)
            prior = broad
        m = Measurement(
            broad["n"],
            broad["n"],
            tight["n"],
            tuple(triplet(broad, a) for a in self.targets),
            tuple(triplet(tight, a) for a in self.targets),
            prior["total"],
        )
        if focal:
            m.state, m.reason = self.focal_outcome(m, prior, classical)
        return m

    def focal_outcome(self, m, prior, classical):
        pair = self.model == "B31"
        if m.raw > 200:
            return "FAIL_THRESHOLD", ("raw_depth_gt200" if pair else "depth_gate")
        credible = sum(supported(triplet(prior, a), prior["n"], 3, 10) for a in prior["counts"])
        if credible > 2:
            return "FAIL_THRESHOLD", ("broad_third_allele" if pair else "broad_third_gate")
        divisor = 5 if pair else 10
        if not all(supported(t, m.broad_n, 3, divisor) for t in m.broad):
            reason = {
                "M3": "exact_anchored_support_insufficient",
                "M6": "both_alleles_broad_below_workline",
            }
            return "FAIL_THRESHOLD", reason.get(self.family, "novel_broad_support_insufficient")
        if (classical and m.tight_n < 12) or not all(
            supported(t, m.tight_n, 4, divisor) for t in m.tight
        ):
            reason = {"M3": "exact_broad_only", "M6": "both_alleles_broad_only"}
            return "BROAD_ONLY", reason.get(self.family, "novel_broad_only")
        return "BOTH", ("focal_pair_pass" if pair else "presence_probe")


def format_counts(triples):
    return ",".join("/".join(str(v) for v in triplet) for triplet in triples)


def measure_batch(candidates, paths, groups, pysam, fasta, lengths):
    by_sample = defaultdict(list)
    for index, candidate in enumerate(candidates):
        by_sample[candidate.sample].append(index)
    results = [None] * len(candidates)
    passing = []
    for sample, indices in by_sample.items():
        with alignment(pysam, paths[sample], sample, lengths) as bam:
            for i in indices:
                c = candidates[i]
                m = c.measure(bam, fasta, focal=True)
                results[i] = dict(
                    c.key,
                    focal_status=m.state,
                    focal_reason=m.reason,
                    raw_fragments=m.raw,
                    raw_lower_bound=m.raw_lower_bound,
                    broad_n=m.broad_n,
                    stringent_n=m.tight_n,
                    broad_target=format_counts(m.broad),
                    stringent_target=format_counts(m.tight),
                )
                if m.state == "BOTH":
                    passing.append(i)

    flags = {i: (set(), set(), set()) for i in passing}
    for sample, group in groups.items():
        outside = [i for i in passing if candidates[i].group != group]
        if not outside:
            continue
        with alignment(pysam, paths[sample], sample, lengths) as bam:
            for i in outside:
                m = candidates[i].measure(bam, fasta, focal=False)
                if m.known_broad_n is None or m.known_broad_n < 10:
                    continue
                evaluable, weak, credible = flags[i]
                evaluable.add(group)
                if 2 <= min(t[0] for t in m.broad) <= 3:
                    weak.add(group)
                if all(supported(t, m.known_broad_n, 3, 10) for t in m.broad):
                    credible.add(group)
    for i, (ev, weak, credible) in flags.items():
        results[i].update(
            outgroup_evaluable=len(ev), weak_groups=len(weak), credible_groups=len(credible)
        )
    return results


def run(args):
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("Install pysam to read indexed BAM and FASTA files.") from exc
    if args.batch_size < 1:
        raise ValueError("batch size must be positive")
    groups = read_roster(args.samples)
    paths = read_paths(args.bams, groups)
    if args.output.resolve() in {
        p.resolve() for p in (args.intake, args.bams, args.samples, args.reference, *paths.values())
    }:
        raise ValueError("Output path must differ from all inputs")
    if not Path(str(args.reference) + ".fai").is_file():
        raise ValueError("Missing FASTA index (.fai)")
    fd, name = tempfile.mkstemp(dir=args.output.parent, prefix=".fragments-", suffix=".tmp")
    os.close(fd)
    temporary = Path(name)
    try:
        opener = gzip.open if args.output.suffix == ".gz" else open
        with (
            pysam.FastaFile(str(args.reference)) as fasta,
            read_tsv(args.intake, (*KEY, "family", "model", "vcf_gate", "mother_group")) as rows,
            opener(temporary, "wt", encoding="utf-8", newline="") as output,
        ):
            lengths = dict(zip(fasta.references, fasta.lengths))
            writer = csv.DictWriter(output, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            queries = (
                Candidate(row, groups, fasta)
                for row in rows
                if row["vcf_gate"] == "PASS" and row["model"] in FORMAL
            )
            while batch := list(islice(queries, args.batch_size)):
                writer.writerows(measure_batch(batch, paths, groups, pysam, fasta, lengths))
        os.replace(temporary, args.output)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--intake", required=True, type=Path, help="candidate TSV from the VCF intake"
    )
    parser.add_argument(
        "--samples", required=True, type=Path, help="the same sample roster used for the VCF intake"
    )
    parser.add_argument(
        "--bams", required=True, type=Path, help="TSV with sample and bam for every derived plant"
    )
    parser.add_argument("--reference", required=True, type=Path, help="indexed reference FASTA")
    parser.add_argument(
        "--output", required=True, type=Path, help="fragment evidence TSV, optionally ending in .gz"
    )
    parser.add_argument(
        "--batch-size", type=int, default=256, help="number of targets per batch (default 256)"
    )
    args = parser.parse_args()
    try:
        run(args)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
