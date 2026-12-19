"""Make indexed BAMs for the artificial genotypes in cohort.vcf."""
import argparse
import csv
from pathlib import Path
import shutil

EXAMPLE = Path(__file__).resolve().parent


def templates(reference, site, ref, allele, sample, allele_index, number):
    """One mate crosses the variant; the other maps beside the event."""
    offset = site - 1
    left = offset - 30
    right = offset + len(ref) + 30
    sequence = reference[left:offset] + allele + reference[offset + len(ref):right]
    shared = min(len(ref), len(allele))
    gap_size = abs(len(ref) - len(allele))
    if gap_size:
        assert ref[:shared] == allele[:shared]
        gap = "I" if len(allele) > len(ref) else "D"
        cigar = f"{30 + shared}M{gap_size}{gap}30M"
    else:
        cigar = f"{len(sequence)}M"
    for i in range(number):
        reverse = i % 2 == 1
        mate_start = left - 95 if reverse else left + 95
        mate = reference[mate_start:mate_start + 61]
        span = max(right, mate_start + len(mate)) - min(left, mate_start)
        r1_flag, r2_flag = (83, 163) if reverse else (99, 147)
        tlen = -span if reverse else span
        name = f"{sample}_{site}_{allele_index}_{i}"
        # Only the alternate observations at this SNP fail the stringent MAPQ threshold.
        mapq = 25 if sample == "D01" and site == 501 and allele_index == 2 else 60
        yield (name, r1_flag, "chrDemo", left + 1, mapq, cigar, "=", mate_start + 1,
               tlen, sequence, "I" * len(sequence), "RG:Z:" + sample)
        yield (name, r2_flag, "chrDemo", mate_start + 1, 60, f"{len(mate)}M", "=", left + 1,
               -tlen, mate, "I" * len(mate), "RG:Z:" + sample)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new directory for the reference, alignments and BAM manifest")
    parser.add_argument("--sam-only", action="store_true", help="write coordinate-sorted SAM instead of indexed BAM")
    args = parser.parse_args()
    if not args.sam_only:
        try:
            import pysam
        except ImportError:
            parser.exit(1, "Install pysam to build indexed BAMs, or use --sam-only.\n")
    args.directory.mkdir(parents=True, exist_ok=False)
    fasta = args.directory / "reference.fa"
    shutil.copyfile(EXAMPLE / "reference.fa", fasta)
    reference = "".join(fasta.read_text().splitlines()[1:])
    with (EXAMPLE / "samples.tsv").open() as inp:
        reads = {r["sample"]: [] for r in csv.DictReader(inp, delimiter="\t") if r["role"] == "derived"}
    with (EXAMPLE / "cohort.vcf").open() as inp:
        for line in inp:
            if line.startswith("##"):
                continue
            fields = line.rstrip().split("\t")
            if fields[0] == "#CHROM":
                order = fields[9:]
                continue
            site = int(fields[1])
            ref = fields[3]
            alleles = [ref, *fields[4].split(",")]
            assert reference[site - 1:site - 1 + len(ref)] == ref
            ad_column = fields[8].split(":").index("AD")
            for sample, call in zip(order, fields[9:]):
                if sample in reads:
                    for idx, n in enumerate(call.split(":")[ad_column].split(",")):
                        reads[sample].extend(templates(reference, site, ref, alleles[idx], sample, idx, int(n)))
    if not args.sam_only:
        pysam.faidx(str(fasta))
    for sample, records in reads.items():
        sam = args.directory / f"{sample}.sam"
        with sam.open("w", encoding="ascii", newline="\n") as out:
            out.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrDemo\tLN:{len(reference)}\n")
            out.write(f"@RG\tID:{sample}\tSM:{sample}\n")
            for row in sorted(records, key=lambda r: (r[3], r[0])):
                out.write("\t".join(map(str, row)) + "\n")
        if not args.sam_only:
            bam = sam.with_suffix(".bam")
            with pysam.AlignmentFile(str(sam), "r") as inp, pysam.AlignmentFile(str(bam), "wb", template=inp) as out:
                for read in inp:
                    out.write(read)
            pysam.index(str(bam))
            sam.unlink()
    if not args.sam_only:
        (args.directory / "bams.tsv").write_text("sample\tbam\n" +
                                                  "".join(f"{s}\t{s}.bam\n" for s in reads),
                                                  encoding="utf-8")


if __name__ == "__main__":
    main()
