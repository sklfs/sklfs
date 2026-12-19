# ClonalBG

ClonalBG estimates a locus-specific cohort working background directly from a multisample joint VCF of clonally propagated genomes, then routes and grades background-incompatible variant calls using paired-end BAM fragment counts and sample-level QC. It supports arbitrary contig counts, cohort sizes, and clonal group structures without requiring an unmutated donor control.

## Installation

Clone the repository, compile the C++17 VCF intake engine from `src/intake.cpp` into `clonalbg/bin/`, and install the Python package:

```bash
git clone https://github.com/sklfs/sklfs.git
cd sklfs/ClonalBG

conda env create -f environment.yml
conda activate clonalbg

python scripts/build_engine.py
pip install -e .
```

Manual installation requires Python 3.10+, a C++17 compiler (`g++` or `clang++`), `numpy`, and `pysam`. Build the intake binary (`python scripts/build_engine.py`) before running `pip install -e .` so `clonalbg/bin/` is populated.

## Inputs

Prepare a coordinate-sorted multisample joint VCF (for example from GATK `HaplotypeCaller` and `GenotypeGVCFs`) carrying `FORMAT` fields `GT`, `DP`, `AD`, and `PL`, together with three plain-text metadata files:

| File | Required columns | Notes |
| --- | --- | --- |
| `sample_groups.tsv` | `sample_id`, `group_id` | Maps each VCF sample ID to its clonal group or bud lineage (3-column `sample`/`mother_group`/`role` tables are also accepted). |
| `bams.tsv` | `sample`, `bam` | Paths to coordinate-sorted, indexed BAM files (relative paths resolve against the TSV directory). |
| `reference.fa` | FASTA + `.fai` | Indexed reference matching the VCF and BAM contig names. |

## Usage

Run the full workflow (`intake`, `count`, `qc-select`, `qc-count`, `sample-qc`, `grade`):

```bash
clonalbg run-all \
  --vcf cohort.vcf.gz \
  --samples sample_groups.tsv \
  --bams bams.tsv \
  --reference reference.fa \
  --out-dir results/
```

Individual stages can also be called separately:

```bash
clonalbg intake --vcf cohort.vcf.gz --samples sample_groups.tsv \
  --max-missing 0.50 --p-bg 0.99 --min-samples 5 --min-groups 3 \
  --background results/background.tsv.gz --output results/intake.tsv.gz

clonalbg count --intake results/intake.tsv.gz --samples sample_groups.tsv \
  --bams bams.tsv --reference reference.fa --output results/fragments.tsv.gz

clonalbg qc-select --background results/background.tsv.gz --samples sample_groups.tsv \
  --reference reference.fa --output results/markers.tsv

clonalbg qc-count --markers results/markers.tsv --samples sample_groups.tsv \
  --bams bams.tsv --reference reference.fa --output results/marker_counts.tsv.gz

clonalbg sample-qc --samples sample_groups.tsv --markers results/markers.tsv \
  --counts results/marker_counts.tsv.gz --output results/sample_qc.tsv

clonalbg grade --intake results/intake.tsv.gz --evidence results/fragments.tsv.gz \
  --sample-qc results/sample_qc.tsv --samples sample_groups.tsv \
  --output results/grades.tsv.gz

clonalbg benchmark --vcf cohort.vcf.gz --samples sample_groups.tsv \
  --background results/background.tsv.gz --grades results/grades.tsv.gz \
  --out-dir results/benchmark/
```

`benchmark` compares cross-group single-control subtraction, within-group single-control subtraction, and cohort working-background filtering. Use `--seed` to control the focal sample draw (default `42`).

## Method overview

- Working background: computes normalized genotype probabilities from `FORMAT/PL` and retains every genotype supported at `P >= 0.99` in at least `--min-samples` samples (default 5) across at least `--min-groups` clonal groups (default 3). Multiple genotypes may enter the background at a single locus.
- Seven-class routing (`M1`–`M7`): classifies background-incompatible calls into novel SNPs on homozygous (`M1`) or heterozygous/multi-genotype (`M2`) backgrounds, 1–15 bp indels on homozygous backgrounds (`M3`), heterozygous or 16–50 bp indels (`M4`), complex/mixed/>50 bp variants (`M5`), novel pairs of known alleles (`M6`), and apparent allele loss (`M7`).
- Fragment evidence and tiering: deduplicates paired reads by `(RG, QNAME)`, counts broad and stringent fragments, checks outgroup sharing across non-focal clonal groups, and assigns `STRICT` (High-confidence), `LENIENT_PRIORITY` (Candidate), `PENDING` (Provisional), or `NOT_QUALIFIED` (Excluded).

### Code-to-manuscript mapping

| Internal code | Manuscript display name |
| --- | --- |
| `STRICT` / `LENIENT_PRIORITY` / `PENDING` / `NOT_QUALIFIED` | High-confidence / Candidate / Provisional / Excluded |
| `M1`–`M7` | Classes 1–7 (`B11`, `B21`, `B31`, `C01–C16` sub-branches in Table S5) |

### Small-cohort scaling

When `--samples` (or `--total-groups`) is supplied, outgroup and QC parameters scale with the number of clonal groups `G`:

- Minimum evaluable outgroup groups: `min(10, max(2, ceil(0.60 * (G - 1))))`
- Maximum credible / weak sharing groups: `min(3, max(1, floor(0.25 * (G - 1))))` and `min(5, max(1, floor(0.40 * (G - 1))))` (for `G >= 20`, sharing fraction `< 0.25` applies to both weak and credible counts; for `G < 20`, `<= max_share_frac` applies to credible sharing alongside `weak <= max_weak`)
- Sample QC cross-validation and tail estimation: uses 5-fold group-stratified CV for `G >= 15` and leave-one-group-out CV for `G < 15`, clamping held-out depth to the training-fold range. Tail probabilities use discrete group-maxima ranks when `2 / (n_outgroups + 1) <= tail_cutoff` (`G >= 40` at `0.05`) and one-sided normal upper tails on Huber MAD-standardized residuals for smaller group counts.

## Demo and regression test

Run the synthetic 15-sample, 5-group demo:

```bash
python examples/tiny_demo/run_demo.py
```

`tests/test_smmutdb_regression.py` checks exact agreement against an external SMMutDB pure-515 fixture directory (83 slots, 86 targets). Supply the fixture path via `--fixture-dir` or the `CLONALBG_FIXTURE_DIR` environment variable; otherwise the test is skipped:

```bash
CLONALBG_FIXTURE_DIR=/path/to/smmutdb_fixture pytest tests/test_smmutdb_regression.py
python tests/test_smmutdb_regression.py --fixture-dir /path/to/smmutdb_fixture
```

## Benchmark data

`paper_supplement/data/` holds the summary tables for the 87-accession diploid sweet orange (*Citrus sinensis*) benchmark reported in Table S11a/b and Figure S5 of the manuscript.

## License

MIT License. See [LICENSE](LICENSE).
