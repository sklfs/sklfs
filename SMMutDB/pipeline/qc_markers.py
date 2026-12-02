"""Select cohort-consensus markers and count stringent SNP fragments for sample QC."""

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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "evidence"))
from count import alignment, read_paths, read_roster, read_tsv
from fragments import snp_counts


BASES = "ACGT"
GENOTYPES = {"0/0", "0/1", "1/1"}
BACKGROUND = ("#CHROM", "POS", "REF", "ALT", "RECORD_TYPE", "SITE_COVERAGE",
              "BACKGROUND_GT", "N_STRONG", "SUPPORT_COUNTS")
MARKERS = ("chrom", "pos", "ref", "alt", "consensus_gt", "gc", "kind", "consensus_n",
           "consensus_groups", "n_strong", "shannon_51", "bin")


def bin_counts(lengths):
    total = sum(lengths.values())
    sizes = {chrom: 3200 * length / total for chrom, length in lengths.items()}
    bins = {chrom: math.floor(size) for chrom, size in sizes.items()}
    order = sorted(bins, key=lambda chrom: sizes[chrom] - bins[chrom], reverse=True)
    for chrom in order[:3200 - sum(bins.values())]:
        bins[chrom] += 1
    return bins


def candidates(path, lengths, selected):
    bins = bin_counts(selected)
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
            if n < 464 or groups < 120 or 100 * n < 98 * strong:
                continue
            b = (pos - 1) * bins[chrom] // lengths[chrom]
            mid = (2 * b + 1) * lengths[chrom] / (2 * bins[chrom])
            kind = "het" if gt == "0/1" else "hom"
            tie = hashlib.sha256(f"20261122|{chrom}|{pos}".encode()).digest()[:8]
            rank = (-abs(pos - mid), n, groups, -int.from_bytes(tie, "big"))
            entry = (rank, pos, ref, alt, gt, n, groups, strong)
            heap = pool[chrom, b, kind]
            if len(heap) < 32:
                heapq.heappush(heap, entry)
            elif rank > heap[0][0]:
                heapq.heapreplace(heap, entry)
    return bins, pool


def select_markers(fasta, background, lengths, selected):
    bins, pool = candidates(background, lengths, selected)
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


def select(args, fasta, writer):
    lengths = dict(zip(fasta.references, fasta.lengths))
    selected = lengths
    if args.chromosomes:
        names = args.chromosomes.read_text(encoding="utf-8-sig").splitlines()
        if not names or len(set(names)) != len(names) or not set(names) <= lengths.keys():
            raise ValueError("--chromosomes needs distinct reference contigs, one per line")
        selected = {chrom: lengths[chrom] for chrom in names}
    markers = select_markers(fasta, args.background, lengths, selected)
    if not markers:
        raise ValueError("No qualifying QC markers. Selection requires at least 464 supporting "
                         "plants in at least 120 mother groups and 98% of the strong calls.")
    kinds = Counter(m[6] for m in markers)
    if (len(markers) < 5000 or min(kinds["hom"], kinds["het"]) < 2000
            or {m[0] for m in markers} != selected.keys()):
        print("Partial QC panel: the study used all 19 chromosomes, at least 5,000 markers "
              "and at least 2,000 markers of each class.", file=sys.stderr)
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
        with alignment(pysam, path, sample, lengths) as bam:
            for chrom, pos in markers:
                _, strict = snp_counts(bam, chrom, pos)
                writer.writerow((sample, chrom, pos, strict["total"],
                                 *(strict["counts"].get(base, 0) for base in BASES)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    marker_parser = sub.add_parser("select", help="select sequence-filtered consensus markers")
    marker_parser.add_argument("--background", type=Path, required=True)
    marker_parser.add_argument("--chromosomes", type=Path, help="one FASTA contig per line; default: all contigs")
    count_parser = sub.add_parser("count", help="count independent fragments in each derived sample")
    for name in ("markers", "samples", "bams"):
        count_parser.add_argument("--" + name, type=Path, required=True)
    for action in (marker_parser, count_parser):
        action.add_argument("--reference", required=True, type=Path, help="FASTA with .fai index")
        action.add_argument("--output", required=True, type=Path, help="TSV or .tsv.gz")
    args = parser.parse_args()
    try:
        import pysam
    except ImportError:
        parser.exit(1, "qc_markers: install pysam to read the indexed FASTA and BAM files.\n")
    sources = [v for k, v in vars(args).items() if k != "output" and isinstance(v, Path)]
    if args.output.resolve() in {p.resolve() for p in sources}:
        parser.error("The output path must differ from the input paths.")
    with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as temp:
        temporary = Path(temp.name)
    try:
        opener = gzip.open if args.output.suffix == ".gz" else open
        with pysam.FastaFile(str(args.reference)) as fasta, opener(temporary, "wt", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            if args.action == "select":
                select(args, fasta, writer)
            else:
                count_markers(args, pysam, fasta, writer)
        os.replace(temporary, args.output)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"qc_markers: {exc}\n")
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
