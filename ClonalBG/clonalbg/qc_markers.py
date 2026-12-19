"""Select cohort-consensus markers and count stringent SNP fragments for sample QC."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import heapq
import math
import os
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys
import tempfile

from clonalbg.count import alignment, read_paths, read_roster, read_tsv
from clonalbg.fragments import snp_counts
from clonalbg.roster import read_roster as read_full_roster

BASES = "ACGT"
GENOTYPES = {"0/0", "0/1", "1/1"}
BACKGROUND = ("#CHROM", "POS", "REF", "ALT", "RECORD_TYPE", "SITE_COVERAGE",
              "BACKGROUND_GT", "N_STRONG", "SUPPORT_COUNTS")
MARKERS = ("chrom", "pos", "ref", "alt", "consensus_gt", "gc", "kind", "consensus_n",
           "consensus_groups", "n_strong", "shannon_51", "bin")


def bin_counts(lengths, target_bins=3200):
    total = sum(lengths.values())
    sizes = {chrom: target_bins * length / total for chrom, length in lengths.items()}
    bins = {chrom: math.floor(size) for chrom, size in sizes.items()}
    order = sorted(bins, key=lambda chrom: sizes[chrom] - bins[chrom], reverse=True)
    for chrom in order[:target_bins - sum(bins.values())]:
        bins[chrom] += 1
    return bins


def infer_cohort_scale(background_path: Path):
    max_obs = 0
    max_groups = 0
    with read_tsv(background_path, BACKGROUND) as rows:
        for row in rows:
            if row["SITE_COVERAGE"] != "PASS" or row["SUPPORT_COUNTS"] in {"", "."}:
                continue
            obs = int(row.get("N_STRONG", 0) or 0)
            if obs > max_obs:
                max_obs = obs
            for item in row["SUPPORT_COUNTS"].split(","):
                parts = item.split(":")
                if len(parts) == 3:
                    g = int(parts[2])
                    if g > max_groups:
                        max_groups = g
    return max(max_obs, 1), max(max_groups, 1)


def candidates(path, lengths, selected, min_n, min_groups, min_agreement_pct, target_bins=3200):
    bins = bin_counts(selected, target_bins=target_bins)
    pool = defaultdict(list)
    with read_tsv(path, BACKGROUND) as rows:
        for row in rows:
            chrom = row["#CHROM"]
            if chrom not in lengths:
                raise ValueError(f"Background contig absent from FASTA: {chrom}")
            if (not bins.get(chrom) or row["SITE_COVERAGE"] != "PASS"
                    or row["RECORD_TYPE"] != "PURE_SNP" or row["BACKGROUND_GT"] not in GENOTYPES):
                continue
            pos, ref, alt = int(row["POS"]), row["REF"], row["ALT"]
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES or alt == ref:
                continue
            if not 1 <= pos <= lengths[chrom]:
                raise ValueError(f"Position outside FASTA: {chrom}:{pos}")
            gt = row["BACKGROUND_GT"]
            support = {g: (int(n), int(groups)) for g, n, groups
                       in (s.split(":") for s in row["SUPPORT_COUNTS"].split(","))}
            n, groups = support[gt]
            strong = int(row["N_STRONG"])
            if not (0 < groups <= n <= strong):
                raise ValueError(f"Invalid consensus counts at {chrom}:{pos}")
            if n < min_n or groups < min_groups or 100 * n < min_agreement_pct * strong:
                continue
            b = (pos - 1) * bins[chrom] // lengths[chrom]
            mid = (2 * b + 1) * lengths[chrom] / (2 * bins[chrom])
            kind = "het" if gt == "0/1" else "hom"
            # Deterministic hash for reproducible tie-breaking.
            tie = hashlib.sha256(f"20261122|{chrom}|{pos}".encode()).digest()[:8]
            rank = (-abs(pos - mid), n, groups, -int.from_bytes(tie, "big"))
            entry = (rank, pos, ref, alt, gt, n, groups, strong)
            heap = pool[chrom, b, kind]
            if len(heap) < 32:
                heapq.heappush(heap, entry)
            elif rank > heap[0][0]:
                heapq.heapreplace(heap, entry)
    return bins, pool


def select_markers(fasta, background, lengths, selected, min_n, min_groups, min_agreement_pct, target_bins=3200):
    bins, pool = candidates(background, lengths, selected, min_n, min_groups, min_agreement_pct, target_bins)
    markers = []
    for chrom, n_bins in bins.items():
        chosen = set()
        for b in range(n_bins):
            for kind in ("hom", "het"):
                for _, pos, ref, alt, gt, n, groups, strong in sorted(pool.get((chrom, b, kind), ()), reverse=True):
                    if pos < 26 or pos + 25 > lengths[chrom] or any(p in chosen for p in range(pos - 499, pos + 500)):
                        continue
                    seq = fasta.fetch(chrom, pos - 26, pos + 25).upper()
                    if len(seq) != 51 or seq[25] != ref:
                        raise ValueError(f"Background REF differs from FASTA at {chrom}:{pos}")
                    counts = Counter(seq)
                    if set(counts) - set(BASES) or re.search(r"([ACGT])\1{6}", seq):
                        continue
                    entropy = -sum(c / 51 * math.log2(c / 51) for c in counts.values())
                    if entropy < 1.3:
                        continue
                    gc = round((counts["G"] + counts["C"]) / 51, 6)
                    markers.append((chrom, pos, ref, alt, gt, gc, kind, n, groups, strong, round(entropy, 6), b))
                    chosen.add(pos)
                    break
    return sorted(markers, key=lambda m: (m[0], m[1]))


def resolve_selection_thresholds(args):
    if args.samples:
        entries = [e for e in read_full_roster(args.samples) if e.role == "derived"]
        n_samples = len(entries)
        n_groups = len({e.group for e in entries})
    else:
        n_samples, n_groups = infer_cohort_scale(args.background)
    min_n = args.min_marker_samples if args.min_marker_samples is not None else math.ceil(0.90 * n_samples)
    min_g = args.min_marker_groups if args.min_marker_groups is not None else min(n_groups, min(120, max(2, math.ceil(0.50 * n_groups))))
    min_agree = round(100 * args.min_marker_agreement)
    return min_n, min_g, min_agree, n_samples, n_groups


def select(args, fasta, writer):
    lengths = dict(zip(fasta.references, fasta.lengths))
    selected = lengths
    if args.chromosomes:
        names = [ln.strip() for ln in args.chromosomes.read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
        if not names or len(set(names)) != len(names) or not set(names) <= lengths.keys():
            raise ValueError("--chromosomes needs distinct reference contigs, one per line")
        selected = {chrom: lengths[chrom] for chrom in names}
    min_n, min_g, min_agree, n_samples, n_groups = resolve_selection_thresholds(args)
    markers = select_markers(fasta, args.background, lengths, selected, min_n, min_g, min_agree, args.target_bins)
    if not markers:
        raise ValueError(
            f"No qualifying QC markers (thresholds: min_n={min_n}, min_groups={min_g}, agreement>={min_agree}%)."
        )
    kinds = Counter(m[6] for m in markers)
    if len(markers) < 1000 or min(kinds["hom"], kinds["het"]) < 200 or {m[0] for m in markers} != selected.keys():
        print(
            f"Note: selected {len(markers)} QC markers ({kinds['hom']} hom, {kinds['het']} het) "
            f"for N={n_samples}, G={n_groups} (min_n={min_n}, min_groups={min_g}).",
            file=sys.stderr,
        )
    writer.writerow(MARKERS)
    writer.writerows(markers)


def load_markers(path, fasta, lengths):
    markers = []
    seen = set()
    with read_tsv(path, MARKERS[:6]) as rows:
        for row in rows:
            chrom, pos = row["chrom"], int(row["pos"])
            ref, alt, gt = row["ref"], row["alt"], row["consensus_gt"]
            if (chrom not in lengths or not 1 <= pos <= lengths[chrom] or (chrom, pos) in seen
                    or gt not in GENOTYPES or len(ref) != 1 or len(alt) != 1
                    or ref not in BASES or alt not in BASES or ref == alt
                    or not 0 <= float(row["gc"]) <= 1
                    or fasta.fetch(chrom, pos - 1, pos).upper() != ref):
                raise ValueError(f"Invalid, duplicate or reference-mismatched marker at {chrom}:{pos}")
            seen.add((chrom, pos))
            markers.append((chrom, pos))
    if not markers:
        raise ValueError("Marker file is empty")
    return markers


def count_markers(args, pysam, fasta, writer):
    lengths = dict(zip(fasta.references, fasta.lengths))
    markers = load_markers(args.markers, fasta, lengths)
    bams = read_paths(args.bams, read_roster(args.samples))
    writer.writerow(("sample", "chrom", "pos", "raw", *BASES))
    for sample, path in bams.items():
        with alignment(pysam, path, sample, lengths, getattr(args, "ignore_rg_sm", False)) as bam:
            for chrom, pos in markers:
                _, strict = snp_counts(bam, chrom, pos)
                writer.writerow((sample, chrom, pos, strict["total"],
                                 *(strict["counts"].get(base, 0) for base in BASES)))


def run_select(args):
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("Install pysam to read indexed FASTA files.") from exc
    if args.output.resolve() == args.background.resolve():
        raise ValueError("The output path must differ from --background.")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as temp:
        temporary = Path(temp.name)
    try:
        opener = gzip.open if args.output.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
        with pysam.FastaFile(str(args.reference)) as fasta, opener(temporary, "wt", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            select(args, fasta, writer)
        os.replace(temporary, args.output)
    finally:
        temporary.unlink(missing_ok=True)


def run_count(args):
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("Install pysam to read indexed FASTA and BAM files.") from exc
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as temp:
        temporary = Path(temp.name)
    try:
        opener = gzip.open if args.output.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
        with pysam.FastaFile(str(args.reference)) as fasta, opener(temporary, "wt", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            count_markers(args, pysam, fasta, writer)
        os.replace(temporary, args.output)
    finally:
        temporary.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    marker_parser = sub.add_parser("select", help="select sequence-filtered consensus markers")
    marker_parser.add_argument("--background", type=Path, required=True)
    marker_parser.add_argument("--samples", type=Path, help="optional sample roster to scale cohort thresholds")
    marker_parser.add_argument("--chromosomes", type=Path, help="one FASTA contig per line; default: all contigs")
    marker_parser.add_argument("--min-marker-samples", type=int, help="minimum supporting samples (default: ceil(0.90 * N))")
    marker_parser.add_argument("--min-marker-groups", type=int, help="minimum supporting groups (default: min(120, max(3, ceil(0.50 * G))))")
    marker_parser.add_argument("--min-marker-agreement", type=float, default=0.98, help="minimum fraction of strong calls matching consensus (default 0.98)")
    marker_parser.add_argument("--target-bins", type=int, default=3200, help="genome-wide target bins for marker spacing (default 3200)")

    count_parser = sub.add_parser("count", help="count independent fragments in each derived sample")
    for name in ("markers", "samples", "bams"):
        count_parser.add_argument("--" + name, type=Path, required=True)
    count_parser.add_argument("--ignore-rg-sm", action="store_true", help="skip checking BAM @RG SM tag")

    for action in (marker_parser, count_parser):
        action.add_argument("--reference", required=True, type=Path, help="FASTA with .fai index")
        action.add_argument("--output", required=True, type=Path, help="TSV or .tsv.gz")
    args = parser.parse_args(argv)
    try:
        if args.action == "select":
            run_select(args)
        else:
            run_count(args)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"qc_markers: {exc}\n")


if __name__ == "__main__":
    main()
