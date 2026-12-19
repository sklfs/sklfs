"""Count focal and outgroup fragments for SNP, explicit indel, and allele-pair channels."""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import tempfile
from collections import defaultdict
from contextlib import ExitStack, contextmanager, nullcontext
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

from clonalbg import fragments, haplotypes
from clonalbg.roster import derived_groups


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
def read_tsv(path: Path, required: tuple[str, ...]):
    opener = gzip.open if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = rows.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(
                f"{path}: expected unique column names including {', '.join(required)}"
            )
        yield rows


def read_roster(path: Path) -> dict[str, str]:
    return derived_groups(path)


def read_paths(path: Path, groups: dict[str, str]) -> dict[str, Path]:
    paths: dict[str, Path] = {}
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
def alignment(pysam, path: Path, sample: str, lengths: dict[str, int], ignore_rg_sm: bool = False):
    with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
        if dict(zip(bam.references, bam.lengths)) != lengths:
            raise ValueError(f"BAM and FASTA sequence dictionaries differ: {path}")
        if not ignore_rg_sm:
            if {rg.get("SM") for rg in bam.header.to_dict().get("RG", [])} != {sample}:
                raise ValueError(f"BAM read-group SM does not match {sample}: {path}")
        yield bam


@dataclass
class Measurement:
    broad_n: int | None = None
    known_broad_n: int | None = None
    tight_n: int | None = None
    broad: tuple = ()
    tight: tuple = ()
    raw: int | None = None
    raw_lower_bound: int | None = None
    reason: str = ""
    state: str = ""


def triplet(view, allele):
    strands = view["strands"].get(allele, {})
    return (view["counts"].get(allele, 0), strands.get("fwd", 0), strands.get("rev", 0))


def supported(triple, total, minimum, vaf_threshold):
    count, forward, reverse = triple
    if abs(vaf_threshold - 0.10) < 1e-12:
        vaf_ok = 10 * count >= total
    elif abs(vaf_threshold - 0.20) < 1e-12:
        vaf_ok = 5 * count >= total
    else:
        vaf_ok = count >= vaf_threshold * total - 1e-12
    return count >= minimum and forward > 0 and reverse > 0 and vaf_ok


class Candidate:
    def __init__(self, row, groups, fasta):
        self.key = {k: row[k] for k in KEY}
        self.sample = row["sample"]
        if self.sample not in groups or groups[self.sample] != row["mother_group"]:
            raise ValueError(
                f"Candidate's derived sample or group differs from the roster: {self.key}"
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

    def measure(self, bam, fasta, focal: bool, cfg: argparse.Namespace) -> Measurement:
        if self.family == "M4":
            if self.window_reason:
                return Measurement(reason=self.window_reason, state="UNABLE_TO_EVAL")
            e = haplotypes.count_window(
                bam, self.window, focal_depth_hold=focal, max_raw=cfg.max_raw
            )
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
                m.reason = haplotypes.focal_outcome(
                    e,
                    self.indices[0],
                    min_broad=cfg.min_broad,
                    min_stringent=cfg.min_stringent,
                    min_vaf=cfg.min_vaf,
                    min_tight_n=cfg.min_tight_n,
                )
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
            m.state, m.reason = self.focal_outcome(m, prior, classical, cfg)
        return m

    def focal_outcome(self, m: Measurement, prior: dict, classical: bool, cfg: argparse.Namespace):
        pair = self.model == "B31"
        if m.raw > cfg.max_raw:
            return "FAIL_THRESHOLD", ("raw_depth_gt200" if pair else "depth_gate")
        credible = sum(
            supported(triplet(prior, a), prior["n"], cfg.min_broad, cfg.min_vaf)
            for a in prior["counts"]
        )
        if credible > 2:
            return "FAIL_THRESHOLD", ("broad_third_allele" if pair else "broad_third_gate")
        vaf = cfg.pair_vaf if pair else cfg.min_vaf
        if not all(supported(t, m.broad_n, cfg.min_broad, vaf) for t in m.broad):
            reason = {
                "M3": "exact_anchored_support_insufficient",
                "M6": "both_alleles_broad_below_workline",
            }
            return "FAIL_THRESHOLD", reason.get(self.family, "novel_broad_support_insufficient")
        if (classical and m.tight_n < cfg.min_tight_n) or not all(
            supported(t, m.tight_n, cfg.min_stringent, vaf) for t in m.tight
        ):
            reason = {"M3": "exact_broad_only", "M6": "both_alleles_broad_only"}
            return "BROAD_ONLY", reason.get(self.family, "novel_broad_only")
        return "BOTH", ("focal_pair_pass" if pair else "presence_probe")


def format_counts(triples):
    return ",".join("/".join(str(v) for v in item) for item in triples)


def measure_batch(candidates, paths, groups, pysam, fasta, lengths, cfg, bam_cache=None):
    by_sample = defaultdict(list)
    for index, candidate in enumerate(candidates):
        by_sample[candidate.sample].append(index)
    results = [None] * len(candidates)
    passing = []

    def get_bam(sample):
        if bam_cache is not None:
            return bam_cache[sample]
        return alignment(pysam, paths[sample], sample, lengths, cfg.ignore_rg_sm)

    for sample, indices in by_sample.items():
        cm = nullcontext(bam_cache[sample]) if bam_cache is not None else get_bam(sample)
        with cm as bam:
            for i in indices:
                c = candidates[i]
                m = c.measure(bam, fasta, focal=True, cfg=cfg)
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
        cm = nullcontext(bam_cache[sample]) if bam_cache is not None else get_bam(sample)
        with cm as bam:
            for i in outside:
                m = candidates[i].measure(bam, fasta, focal=False, cfg=cfg)
                if m.known_broad_n is None or m.known_broad_n < cfg.outgroup_min_broad_n:
                    continue
                evaluable, weak, credible = flags[i]
                evaluable.add(group)
                if 2 <= min(t[0] for t in m.broad) <= 3:
                    weak.add(group)
                if all(supported(t, m.known_broad_n, cfg.min_broad, cfg.min_vaf) for t in m.broad):
                    credible.add(group)

    for i, (ev, weak, credible) in flags.items():
        results[i].update(
            outgroup_evaluable=len(ev), weak_groups=len(weak), credible_groups=len(credible)
        )
    return results


def add_arguments(parser: argparse.ArgumentParser):
    parser.add_argument("--intake", required=True, type=Path, help="candidate TSV from intake")
    parser.add_argument("--samples", required=True, type=Path, help="sample roster used for intake")
    parser.add_argument("--bams", required=True, type=Path, help="TSV with sample and bam for every derived sample")
    parser.add_argument("--reference", required=True, type=Path, help="indexed reference FASTA")
    parser.add_argument("--output", required=True, type=Path, help="fragment evidence TSV or .tsv.gz")
    parser.add_argument("--batch-size", type=int, default=256, help="number of targets per batch (default 256)")
    parser.add_argument("--max-raw", type=int, default=200, help="maximum raw overlapping templates per focal locus (default 200)")
    parser.add_argument("--min-broad", type=int, default=3, help="minimum broad fragments per allele (default 3)")
    parser.add_argument("--min-stringent", type=int, default=4, help="minimum stringent fragments per allele (default 4)")
    parser.add_argument("--min-vaf", type=float, default=0.10, help="minimum allele fraction for single-allele calls (default 0.10)")
    parser.add_argument("--pair-vaf", type=float, default=0.20, help="minimum allele fraction per allele for B31 pairs (default 0.20)")
    parser.add_argument("--min-tight-n", type=int, default=12, help="minimum stringent informative fragments for indels (default 12)")
    parser.add_argument("--outgroup-min-broad-n", type=int, default=10, help="minimum broad fragments for an outgroup sample to be evaluable (default 10)")
    parser.add_argument("--ignore-rg-sm", action="store_true", help="skip checking BAM @RG SM tag against sample ID")


def run(args: argparse.Namespace):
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
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=args.output.parent, prefix=".fragments-", suffix=".tmp")
    os.close(fd)
    temporary = Path(name)
    try:
        opener = gzip.open if args.output.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
        with (
            pysam.FastaFile(str(args.reference)) as fasta,
            read_tsv(args.intake, (*KEY, "family", "model", "vcf_gate", "mother_group")) as rows,
            opener(temporary, "wt", encoding="utf-8", newline="") as output,
            ExitStack() as stack,
        ):
            lengths = dict(zip(fasta.references, fasta.lengths))
            bam_cache = None
            if len(paths) <= 256:
                bam_cache = {
                    s: stack.enter_context(alignment(pysam, p, s, lengths, args.ignore_rg_sm))
                    for s, p in paths.items()
                }
            writer = csv.DictWriter(output, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            queries = (
                Candidate(row, groups, fasta)
                for row in rows
                if row["vcf_gate"] == "PASS" and row["model"] in FORMAL
            )
            while batch := list(islice(queries, args.batch_size)):
                writer.writerows(measure_batch(batch, paths, groups, pysam, fasta, lengths, args, bam_cache))
        os.replace(temporary, args.output)
    finally:
        temporary.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
