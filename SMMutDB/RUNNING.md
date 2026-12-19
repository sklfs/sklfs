# Running the SMMutDB analysis

Run the commands below from the directory containing `pipeline/`. The shell examples use Linux or macOS. Use an empty output directory for each analysis.

## Environment

The VCF intake and tier assignment need Python 3.10 or later and a C++17 compiler. The BAM/FASTA steps use pysam, and the sample QC model uses NumPy. Install the latter two for a full analysis:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p bin run
c++ -std=c++17 -O3 src/intake.cpp -o bin/smmutdb-intake
```

The Python launcher uses the executable in `bin/`. Without it, the launcher compiles a temporary binary using `CXX`, `c++`, `g++` or `clang++`. To use another build, pass `--engine /path/to/smmutdb-intake` to `pipeline/intake.py`. The example with saved counts in the [README](README.md#run-the-example) uses only the Python standard library and the compiled program. See the [pysam installation notes](https://pysam.readthedocs.io/en/stable/installation.html) for HTSlib build requirements when a binary wheel is unavailable.

On Windows, the full shell workflow can run in a Linux environment such as WSL. For native Windows VCF intake, place a Windows build at `bin/smmutdb-intake.exe` or pass its path with `--engine`.

## Regenerate the example read evidence

First run the example in the README to produce the intake and grades. To repeat the analysis from the reads, run:

```sh
python examples/make_inputs.py run/reads
python evidence/count.py --intake run/intake.tsv --samples examples/samples.tsv \
  --bams run/reads/bams.tsv --reference run/reads/reference.fa --output run/fragments.tsv
python pipeline/grade.py --intake run/intake.tsv --evidence run/fragments.tsv \
  --sample-qc examples/qc.tsv --output run/grades.from_reads.tsv > run/counts.from_reads.tsv
python examples/check_example.py --grades run/grades.from_reads.tsv \
  --counts run/counts.from_reads.tsv --fragments run/fragments.tsv
```

The generator creates an indexed FASTA and 13 coordinate-sorted, indexed BAMs from artificial paired reads. At position 501 on `chrDemo`, alternate-supporting reads have mapping quality 25. This produces 12 broad target fragments and zero stringent target fragments. The target is Lenient Priority. At position 2901 the same vine has two distinct Strict targets. At position 2601 the genotype has DP 4 and yields a non-indexed row.

The supplied `qc.tsv` assigns illustrative passing QC states. The 13-vine example is too small to select the study's QC panel or train its regression.

## Prepare study inputs

For the SMMutDB cohort, Supplementary Table S2 maps all 515 first-collection and 11 new-leaf samples, 358 bud lineages, and QC states to sequencing runs in the NCBI Sequence Read Archive under study SRP765429 (BioProject PRJNA1577603; runs SRR42314830–SRR42315355). The first-collection joint callset comprises exclusively 515 M1V5 derived vines across 358 independently irradiated bud lineages; no M1V4 donor plants or unirradiated controls were sequenced in the study. The 11 new-leaf runs belong to independent validation and are excluded from the first-collection roster. The archive accession identifies the sequencing reads. These commands begin downstream of alignment and joint variant calling.

| Input | Required content |
| --- | --- |
| `cohort.vcf.gz` | Coordinate-sorted joint VCF, one header, all derived vines (and optional controls if a dataset includes them; the 515-vine study callset includes derived vines only). Keep the original REF, ordered ALT alleles and complete multiallelic records. Genotypes use diploid GT, DP, allele depths (AD) and diploid PL in VCF order. The intake reads sample-level FT when present. |
| `samples.tsv` | Plain, tab-separated file with columns `sample`, `mother_group`, `role`. Names must match the VCF exactly, once each. Use `derived` for derived vines (all 515 samples in the study roster; `control` is an optional role used in the synthetic `examples/` dataset). Give every derived plant its registered bud lineage ID (stored in the `mother_group` column). Optional controls can use `.` for the group. |
| `reference.fa` | The FASTA used for alignment and variant calling, with its `.fai` index. The study used SMT2T hap1. |
| `bams.tsv` | Tab-separated `sample` and `bam` columns, one row per derived plant. Use the first-collection, coordinate-sorted, indexed BAMs. Relative paths resolve against the manifest's directory. BAM read-group SM fields identify the corresponding sample. |
| `chromosomes.txt` | One analysis chromosome name per line, matching the FASTA. Supply the 19 study chromosomes for QC marker selection. If omitted, marker selection uses every FASTA contig. |

The example [roster](examples/samples.tsv) and [VCF](examples/cohort.vcf) show the expected formatting. A BAM manifest begins as follows (fields are tab-separated):

```tsv
sample	bam
D01	bams/D01.bam
D02	bams/D02.bam
```

### 1. Estimate the working background and nominate targets

```sh
python pipeline/intake.py --vcf cohort.vcf.gz --samples samples.tsv \
  --background run/background.tsv.gz --output run/intake.tsv.gz
```

For each genotype, normalize its likelihood over the complete diploid PL vector. A genotype enters the record's working background when at least five derived vines in at least three independent bud lineages each support it with normalized likelihood of at least 0.99. Controls are excluded from this estimate. The candidate screen requires at least half the derived plants to have complete GT and positive DP, and at least one qualifying background genotype. Incomplete and background-compatible calls leave the screen before family assignment.

The background file gives observed, eligible and strongly supported sample counts. Each entry in `SUPPORT_COUNTS` is `genotype:plants:mother_groups`. The intake gives one row per nominated target, retaining the original record key, the joint genotype (in canonical allele order), the model family, the branch and the target. Add `--include-nonpass` to record routed slots that failed a threshold or could not be evaluated. This option can make the output much larger.

Plain VCF and gzip/BGZF VCF are accepted. The intake reads sequentially. For a large cohort, runs can be divided at chromosome boundaries with the same complete sample roster. Keep whole chromosomes together so that spanning-deletion calls retain their upstream context. For a compressed background output, allow temporary space for its plain TSV. If the analysis is split, join background tables in reference order with a single header before selecting the cohort-wide QC panel.

### 2. Count focal reads and sharing in other bud lineages

```sh
python evidence/count.py --intake run/intake.tsv.gz --samples samples.tsv \
  --bams bams.tsv --reference reference.fa --output run/fragments.tsv.gz
```

This step reads the nominated SNPs (B11), explicit indels (B21) and SNP allele pairs (B31). Broad and stringent counts use their respective quality, strand and fragment definitions. A target supported by both protocols advances to comparison with other groups. All members of the focal plant's bud lineage are excluded from that comparison. A completed comparison can return zero evaluable groups; a blank count means the comparison did not run. Each batch reads the evidence for a subset of intake rows. `--batch-size` sets the number of targets held together. See [BAM evidence](evidence/README.md) for the definitions and output columns.

### 3. Calculate sample QC

```sh
python pipeline/qc_markers.py select --background run/background.tsv.gz \
  --reference reference.fa --chromosomes chromosomes.txt --output run/markers.tsv
python pipeline/qc_markers.py count --markers run/markers.tsv --samples samples.tsv \
  --bams bams.tsv --reference reference.fa --output run/marker_counts.tsv.gz
python pipeline/sample_qc.py --markers run/markers.tsv --counts run/marker_counts.tsv.gz \
  --samples samples.tsv --output run/sample_qc.tsv
```

The study panel contained 6,193 biallelic SNPs across 19 chromosomes. Selection requires at least 464 supporting plants, at least 120 bud lineages and agreement among at least 98% of strongly supported calls. These absolute thresholds reflect the 515-vine study cohort. The regression holds out entire bud lineages and scores unexpected alleles and deviations from heterozygous allele balance. `joint_tail` at or below 0.05 yields `FAIL_THRESHOLD`. A plant with no assessable component receives `UNABLE_TO_EVAL`. If the same cohort has already been scored, supply its `sample` and `qc_state` table directly to the next step.

### 4. Assign tiers

```sh
python pipeline/grade.py --intake run/intake.tsv.gz --evidence run/fragments.tsv.gz \
  --sample-qc run/sample_qc.tsv --output run/grades.tsv.gz > run/counts.tsv
```

Keep the intake order when supplying fragment evidence. The join uses `sample, chrom, pos, ref, alt, target`, with ALT in its original order. The `target` may itself equal REF if that allele is absent from the inferred background. B31 represents the two known alleles as one paired target. C03 emits the two component targets separately.

| Output tier | First-collection interpretation |
| --- | --- |
| `STRICT` | Eligible SNP or 1–15 bp indel passes both focal protocols, the outgroup coverage and sharing thresholds, and sample QC. |
| `LENIENT_PRIORITY` | M1/M2 SNP or M3 classical indel with broad support alone, insufficient outgroup coverage after focal support, or flagged/explicitly unscored sample QC after the focal and outgroup gates pass. |
| `PENDING` | A nomination awaiting further assessment, with unresolved or shared evidence, or from a channel outside the priority tiers. See `decision_reason` for the specific case. |
| `NOT_QUALIFIED` | A routed genotype failed its VCF screen, was unevaluable there, or has reviewed direct counterevidence. It contributes zero indexed targets. |

For outgroup passage, at least ten outside groups must be evaluable. At most five may show weak sharing and at most three may show credible sharing. Each count must also be less than one quarter of the evaluable groups. A missing sample QC row is recorded as `NOT_RUN` when the decision reaches that gate.

For a VCF-only review, omit `--evidence` and `--sample-qc`. Nominations then remain Pending.

The output has one row per target, or one row with `target=.` for a VCF nonpass when requested. `indexed=1` marks a retained target. `counts.tsv` reports both genotype slots and indexed targets. A slot is one plant at one original VCF record and is counted once at its strongest target tier. Use the target counts when comparing with a target index.

### Optional C01/C02 review

A C01/C02 nomination proposes loss of a background partner allele. Where a follow-up assay redetects that partner, the original loss claim is excluded. To review first-collection assay results and apply the exclusions:

```sh
python evidence/partner_review.py --snp snp_assays.tsv --indel indel_assays.tsv.gz \
  --mixed mixed_assays.tsv --output run/reviewed.tsv
python pipeline/grade.py --intake run/intake.tsv.gz --evidence run/fragments.tsv.gz \
  --sample-qc run/sample_qc.tsv --counterevidence run/reviewed.tsv \
  --output run/grades.reviewed.tsv.gz > run/counts.reviewed.tsv
```

Pass the assay tables available for your cohort. SNP and explicit-indel assays supply the broad and stringent per-allele counts. Mixed records require the same partner in both the local assay and the two-anchor window. The [assay formats](evidence/README.md#partner-allele-review) describe the fields. An existing reviewed table can be passed directly to the grader with columns `slot_key`, `model` and `reason`. Use `sample|chrom|pos|ref|ordered_alt` for the slot key and `background_partner_detected_in_both_protocols` for the reason.

In the 515-vine study release, 619 of 669 candidate rows in the historical partner-review table matched an active intake slot by full key, model, VCF gate and background partner (606 C01 and 13 C02), yielding 277,041,689 excluded genotype slots (277,041,070 VCF non-passes plus 619 reviewed exclusions) and 8,991,177 retained slots (8,997,449 indexed targets: 1,397 STRICT, 244,383 LENIENT_PRIORITY and 8,751,669 PENDING). Reproducing its exact totals requires the original 515-vine cohort, its first-collection evidence and those matched follow-up assays. Historical identifiers, portal annotations and independent validation outcomes are separate from the grading output.
