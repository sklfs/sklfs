# BAM evidence

`count.py` measures first-collection reads for the B11 novel-base SNPs (M1/M2), B21 explicit indels (M3/M4) and B31 allele pairs (the pure-SNP branch of M6). Supply the same joint-VCF coordinates, reference FASTA and sample roster used to produce the intake table.

```sh
python evidence/count.py --intake intake.tsv.gz --samples samples.tsv \
  --bams bams.tsv --reference reference.fa --output fragments.tsv.gz
```

Run from the repository root with Python and `pysam` installed. Index the coordinate-sorted BAMs and the FASTA before running. The FASTA sequence names and lengths must match each BAM header. Each BAM’s read groups must identify the sample in its manifest row. All TSV input and output paths can end in `.gz`.

**Inputs.** The sample roster uses the columns `sample`, `mother_group` and `role`. The BAM manifest uses `sample` and `bam` and must list every `derived` sample exactly once. BAM paths are relative to the manifest or absolute. Exclude the controls from the BAM manifest. Controls belong to the separate compatibility analysis. The intake can contain all families and non-passing slots: this stage reads passing B11, B21 and B31 targets only. B31 keeps the two target alleles together.

**Output.** The first six columns (`sample chrom pos ref alt target`) preserve the intake key, including ALT order. `broad_target` and `stringent_target` give total/forward/reverse fragments for the specified allele; a B31 target has two comma-separated triples in target order. `broad_n` and `stringent_n` are their respective denominators. `raw_fragments` is the pre-filter depth used by the focal gate. When the expanded-indel counter stops upon observing 201 distinct fragments, it reports only `raw_lower_bound`. `focal_status` is BOTH, BROAD_ONLY, FAIL_THRESHOLD or UNABLE_TO_EVAL, with the specific decision in `focal_reason`. The TSV can be used directly as the evidence input to the grading step.

- For SNPs, overlapping mates collapse by read group and query name. The stringent count uses the aligned end distance and the selected read’s direction; the broad count uses the physical read ends and paired-fragment orientation where defined. Both protocols exclude unknown mapping quality (255).
- Classical indels require an exact event and both five-base anchors in one read. Expanded indels require a read spanning the entire equivalent-placement interval and both anchors. Their focal broad denominator includes distinguishable unmodeled haplotypes; outgroup eligibility uses only fragments assigned to listed alleles.
- Only focal BOTH rows enter the outgroup calculation. The focal plant’s entire registered mother group is excluded. A group is evaluable if at least one of its plants has ten broad informative fragments. A plant contributes weak sharing at 2–3 target fragments and credible sharing at three or more with bidirectional support and a fraction of at least 10%. For B31 the two alleles must be present in the same plant; weak sharing uses the smaller count. Both flags can apply to a group. Blank outgroup counts indicate that the focal gate did not advance. A completed comparison with no evaluable groups reports zero.

The BAM stage establishes target support. Full diploid genotype confirmation, sample-level QC, the C01–C16 historical evidence and the independent control/new-leaf assays have separate inputs and endpoints.

## Partner allele review

`partner_review.py` reads separate C01/C02 follow-up assay tables for apparent loss. Each row identifies `sample`, `chrom`, `pos`, `ref`, `ordered_ALT` (or `alt`), `category` and `slot_key`. Positions are one-based and ALT order is retained. Use the first-collection observations for the loci actually reviewed.

| Assay | Fields and decision |
| --- | --- |
| SNP or explicit indel | Use `record_type` of `PURE_SNP` or `INDEL_REPRESENTATION` and `bam_eval_tier` of `PARTNER_DETECTED` for a redetection. Supply `partner_alleles` and `credible_partners` as JSON lists. The `wide_allele_counts` and `strict_allele_counts` JSON objects map each allele to [total, forward, reverse], with denominators in `wide_den` and `strict_den`. Each credible partner needs ≥3 broad and ≥4 stringent fragments, bidirectional support and a fraction ≥10% in both protocols. |
| Mixed record | Report `local_window_comparison`, `local_evidence_status`, `window_evidence_status`, `local_reported_alleles` and `window_reported_partners`. A redetection requires the recorded statuses `REPRODUCED_ALL`, `LOCAL_PARTNER_SUPPORTED`, `DUAL_ANCHOR_PARTNER_SUPPORTED` and the same allele in both JSON lists. |

The resulting table goes directly into `pipeline/grade.py --counterevidence`. A worked command is in the [running instructions](../RUNNING.md#optional-c01c02-review).
