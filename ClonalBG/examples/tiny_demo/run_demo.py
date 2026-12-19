"""Synthetic 15-sample demo for the ClonalBG workflow and three-way benchmark."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from clonalbg import benchmark, cli


def make_reference(rng: random.Random, length: int = 12000) -> dict[str, str]:
    bases = "ACGT"
    return {
        "chrDemo1": "".join(rng.choice(bases) for _ in range(length)),
        "chrDemo2": "".join(rng.choice(bases) for _ in range(length)),
    }


def make_samples(n_groups: int = 5, per_group: int = 3):
    rows = []
    for g in range(1, n_groups + 1):
        for k in range(1, per_group + 1):
            rows.append((f"S_G{g}_{k}", f"G{g:02d}"))
    return rows


def template_reads(ref_seq: str, chrom: str, site1: int, ref: str, allele: str, sample: str, a_idx: int, count: int):
    offset = site1 - 1
    left = offset - 35
    right = offset + len(ref) + 35
    seq = ref_seq[left:offset] + allele + ref_seq[offset + len(ref):right]
    shared = min(len(ref), len(allele))
    gap = abs(len(ref) - len(allele))
    if gap:
        op = "I" if len(allele) > len(ref) else "D"
        cigar = f"{35 + shared}M{gap}{op}35M"
    else:
        cigar = f"{len(seq)}M"
    out = []
    for i in range(count):
        rev = i % 2 == 1
        mate_start = left - 95 if rev else left + 95
        mate = ref_seq[mate_start:mate_start + 61]
        span = max(right, mate_start + len(mate)) - min(left, mate_start)
        f1, f2 = (83, 163) if rev else (99, 147)
        tlen = -span if rev else span
        qname = f"{sample}_{chrom}_{site1}_{a_idx}_{i}"
        out.append((qname, f1, chrom, left + 1, 60, cigar, "=", mate_start + 1, tlen, seq, "I" * len(seq), f"RG:Z:{sample}"))
        out.append((qname, f2, chrom, mate_start + 1, 60, f"{len(mate)}M", "=", left + 1, -tlen, mate, "I" * len(mate), f"RG:Z:{sample}"))
    return out


def main():
    import pysam

    rng = random.Random(42)
    refs = make_reference(rng, 40000)
    roster = make_samples(5, 3)  # 15 samples across 5 groups
    samples = [s for s, _ in roster]

    with tempfile.TemporaryDirectory(prefix="clonalbg_demo_") as tmp:
        d = Path(tmp)
        fa = d / "ref.fa"
        with fa.open("w", encoding="ascii", newline="\n") as f:
            for c, seq in refs.items():
                f.write(f">{c}\n{seq}\n")
        pysam.faidx(str(fa))

        roster_tsv = d / "sample_groups.tsv"
        with roster_tsv.open("w", encoding="utf-8", newline="\n") as f:
            f.write("sample_id\tgroup_id\n")
            for s, g in roster:
                f.write(f"{s}\t{g}\n")

        # Build consensus SNP markers across chrDemo1 & chrDemo2 + somatic mutations
        records = []  # (chrom, pos1, ref, alt, per_sample_gt_ad_pl)
        def alt_base(b):
            return {"A": "C", "C": "G", "G": "T", "T": "A"}[b]

        # 30 consensus 0/0 and 30 consensus 0/1 markers per chromosome (spaced >= 600 bp)
        for chrom in ("chrDemo1", "chrDemo2"):
            seq = refs[chrom]
            for k in range(60):
                pos1 = 300 + k * 620
                ref = seq[pos1 - 1]
                alt = alt_base(ref)
                is_het = (k % 2 == 1)
                calls = []
                for _s in samples:
                    if is_het:
                        calls.append(("0/1", (12, 12), (240, 0, 240)))
                    else:
                        calls.append(("0/0", (24, 0), (0, 72, 720)))
                records.append((chrom, pos1, ref, alt, calls))

        # Add somatic test variants in S_G1_1:
        # 1) Novel SNP (M1/B11 -> High-confidence) at chrDemo1:150
        r_b = refs["chrDemo1"][149]
        a_b = alt_base(r_b)
        calls1 = [("0/1", (12, 10), (200, 0, 240)) if s == "S_G1_1" else ("0/0", (24, 0), (0, 72, 720)) for s in samples]
        records.append(("chrDemo1", 150, r_b, a_b, calls1))

        # 2) Short 2-bp deletion (M3/B21 -> High-confidence) at chrDemo2:150
        r_del = refs["chrDemo2"][149:152]
        a_del = r_del[0]
        calls2 = [("0/1", (14, 8), (180, 0, 280)) if s == "S_G1_1" else ("0/0", (24, 0), (0, 72, 720)) for s in samples]
        records.append(("chrDemo2", 150, r_del, a_del, calls2))

        # Clade-shared SNP in G02 (S_G2_1, S_G2_2, S_G2_3) -> stays out of background (only 1 group < 3)
        r_c = refs["chrDemo1"][39050]
        a_c = alt_base(r_c)
        calls3 = [("0/1", (12, 10), (200, 0, 240)) if s.startswith("S_G2_") else ("0/0", (24, 0), (0, 72, 720)) for s in samples]
        records.append(("chrDemo1", 39051, r_c, a_c, calls3))

        # Sort records by (chrom, pos1)
        chrom_order = {"chrDemo1": 0, "chrDemo2": 1}
        records.sort(key=lambda r: (chrom_order[r[0]], r[1]))

        vcf_gz = d / "cohort.vcf.gz"
        with gzip.open(vcf_gz, "wt", encoding="ascii", newline="\n") as vf:
            vf.write("##fileformat=VCFv4.2\n")
            for c, seq in refs.items():
                vf.write(f"##contig=<ID={c},length={len(seq)}>\n")
            vf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            vf.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">\n')
            vf.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic Depths">\n')
            vf.write('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred Likelihoods">\n')
            vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
            for chrom, pos1, ref, alt, calls in records:
                fmt_cells = []
                for gt, ad, pl in calls:
                    dp = sum(ad)
                    fmt_cells.append(f"{gt}:{dp}:{ad[0]},{ad[1]}:{pl[0]},{pl[1]},{pl[2]}")
                vf.write(f"{chrom}\t{pos1}\t.\t{ref}\t{alt}\t60\tPASS\t.\tGT:DP:AD:PL\t" + "\t".join(fmt_cells) + "\n")

        # Synthesize BAMs for all 15 samples
        reads_by_sample = {s: [] for s in samples}
        for chrom, pos1, ref, alt, calls in records:
            alleles = [ref, alt]
            for s, (_gt, ad, _pl) in zip(samples, calls):
                for a_idx, cnt in enumerate(ad):
                    if cnt > 0:
                        reads_by_sample[s].extend(template_reads(refs[chrom], chrom, pos1, ref, alleles[a_idx], s, a_idx, cnt))

        bams_tsv = d / "bams.tsv"
        with bams_tsv.open("w", encoding="utf-8", newline="\n") as bf:
            bf.write("sample\tbam\n")
            for s in samples:
                sam = d / f"{s}.sam"
                bam = d / f"{s}.bam"
                with sam.open("w", encoding="ascii", newline="\n") as sf:
                    sf.write("@HD\tVN:1.6\tSO:coordinate\n")
                    for c, seq in refs.items():
                        sf.write(f"@SQ\tSN:{c}\tLN:{len(seq)}\n")
                    sf.write(f"@RG\tID:{s}\tSM:{s}\n")
                    for row in sorted(reads_by_sample[s], key=lambda r: (chrom_order[r[2]], r[3], r[0])):
                        sf.write("\t".join(map(str, row)) + "\n")
                with pysam.AlignmentFile(str(sam), "r") as inp, pysam.AlignmentFile(str(bam), "wb", template=inp) as out:
                    for aln in inp:
                        out.write(aln)
                pysam.index(str(bam))
                sam.unlink()
                bf.write(f"{s}\t{bam.name}\n")

        out_dir = d / "clonalbg_out"
        cli.main([
            "run-all",
            "--vcf", str(vcf_gz),
            "--samples", str(roster_tsv),
            "--bams", str(bams_tsv),
            "--reference", str(fa),
            "--out-dir", str(out_dir),
            "--target-bins", "60",
        ])

        bm_dir = d / "benchmark_out"
        benchmark.run_benchmark(
            vcf_gz, roster_tsv, bm_dir,
            background_path=out_dir / "background.tsv.gz",
            grades_path=out_dir / "grades.tsv.gz",
        )

        # Verify S_G1_1 recovered both M1 SNP and M3 indel as STRICT
        with gzip.open(out_dir / "grades.tsv.gz", "rt", encoding="utf-8") as f:
            graded = list(csv.DictReader(f, delimiter="\t"))
        strict_g1 = {(r["chrom"], int(r["pos"]), r["family"], r["tier"]) for r in graded if r["sample"] == "S_G1_1" and r["tier"] == "STRICT"}
        assert ("chrDemo1", 150, "M1", "STRICT") in strict_g1, strict_g1
        assert ("chrDemo2", 150, "M3", "STRICT") in strict_g1, strict_g1
        g2_kept = [r for r in graded if r["sample"].startswith("S_G2_") and r["chrom"] == "chrDemo1" and int(r["pos"]) == 39051]
        assert len(g2_kept) == 3 and all(r["tier"] == "STRICT" for r in g2_kept), g2_kept
        assert (bm_dir / "three_way_summary.tsv").is_file()
        print(f"Demo finished: {len(samples)} samples, 5 clonal groups, 2 contigs, {len(graded)} graded rows (S_G1_1 STRICT={len(strict_g1)}, G02 clade-shared={len(g2_kept)}).")


if __name__ == "__main__":
    main()
