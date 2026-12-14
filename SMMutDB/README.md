# SMMutDB variant grading

This repository contains the variant-grading code for the ‘Shine Muscat’ grapevine mutant database (SMMutDB). It starts with a diploid, multisample joint VCF. For each record, it estimates the working background across derived vines, identifies candidate genotypes and assigns each candidate to one of seven model families. Indexed first-collection BAMs provide the fragment counts used to grade nominated targets.

The output is a table of plant–record–target observations. **Strict**, **Lenient Priority** and **Pending** describe the available evidence for a target in the first leaf collection. Establishing its origin or confirming the full diploid genotype requires separate evidence.

## Run the example

From this directory, with Python 3.10+ and a C++17 compiler on your path:

```sh
mkdir -p run
python pipeline/intake.py --vcf examples/cohort.vcf --samples examples/samples.tsv \
  --include-nonpass --background run/background.tsv --output run/intake.tsv
python pipeline/grade.py --intake run/intake.tsv --evidence examples/fragments.tsv \
  --sample-qc examples/qc.tsv --output run/grades.tsv > run/counts.tsv
python examples/check_example.py --grades run/grades.tsv --counts run/counts.tsv
```

The example has 13 artificial derived vines and one control. Across 11 candidate genotypes it produces six Strict targets, one Lenient Priority target and five Pending targets. One genotype fails its VCF screen. Two genotypes each nominate two targets, which is why genotype and target counts differ. The example uses saved fragment counts and illustrative sample QC states. The [running instructions](RUNNING.md) show how to regenerate the fragment counts from reads and calculate sample QC for a study-sized cohort.

## Model families

| Family | Genotype or target under review |
| --- | --- |
| M1 | New base at a pure SNP record with one homozygous background genotype |
| M2 | New base at a pure SNP record with a heterozygous background genotype or several background genotypes |
| M3 | Biallelic 1–15 bp insertion or deletion with exclusively homozygous background genotypes |
| M4 | Expanded explicit indels, including 1–15 bp events against heterozygous backgrounds and 16–50 bp events |
| M5 | Complex representations with an allele absent from the background, including mixed records and spanning deletions |
| M6 | A new pairing of two known alleles, represented by a pair at a pure SNP (B31) or two component targets at other records (C03) |
| M7 | Apparent loss of a background partner allele, leaving a homozygous call for a known allele (C01 or C02) |

## Source

| Entry point | Input → output |
| --- | --- |
| [pipeline/intake.py](pipeline/intake.py) and [src/](src/) | Joint VCF and sample roster → per-record background and candidate targets |
| [evidence/count.py](evidence/count.py) | Candidate targets and indexed BAMs → focal broad/stringent fragment counts and sharing across other mother groups |
| [evidence/partner_review.py](evidence/partner_review.py) | C01/C02 follow-up assay tables → reviewed exclusions for apparent allele loss |
| [pipeline/qc_markers.py](pipeline/qc_markers.py) | Working background and reference → consensus marker panel; marker panel and BAMs → per-plant base counts |
| [pipeline/sample_qc.py](pipeline/sample_qc.py) | Panel, counts and roster → sample QC states |
| [pipeline/grade.py](pipeline/grade.py) | Candidates, fragment evidence and sample QC → target tiers and counts by family |
| [examples/](examples/) | Artificial VCF, reference, roster, read generator and expected results |

For input formats, commands and the interpretation of the output columns, see [RUNNING.md](RUNNING.md). For the definitions of a fragment, an informative observation and a sharing group, see [evidence/README.md](evidence/README.md).

The study reads are deposited in the NCBI Sequence Read Archive under study SRP765429 (BioProject PRJNA1577603; runs SRR42314830–SRR42315355). For questions about the study inputs, contact Chao Ma, School of Agriculture and Biology, Shanghai Jiao Tong University, at chaoma2015@sjtu.edu.cn.
