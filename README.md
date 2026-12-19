# SMMutDB and ClonalBG

Source code and benchmark summaries accompanying the manuscript:

> **SMMutDB: A cohort-background somatic variant framework and living grapevine mutant resource generalizable across clonal crops**

## Repository contents

- [`SMMutDB/`](SMMutDB/) — Cohort working-background estimation, seven-class routing, fragment counting, sample QC, and evidence tiering pipeline for the 515 'Shine Muscat' grapevine M₁V₅ cohort (NCBI SRA `PRJNA1577603` / `SRP765429`).
- [`ClonalBG/`](ClonalBG/) — Species-agnostic command-line toolkit generalizing cohort working-background filtering and tiering to heterozygous clonal crops, together with sweet orange (*Citrus sinensis*) benchmark summaries.

## Code-to-manuscript mapping

| Internal code | Manuscript display name |
| --- | --- |
| `STRICT` / `LENIENT_PRIORITY` / `PENDING` / `NOT_QUALIFIED` | High-confidence / Candidate / Provisional / Excluded |
| `M1`–`M7` | Classes 1–7 (`B11`, `B21`, `B31`, `C01–C16` sub-branches in Table S5) |

## License

MIT License. See [LICENSE](LICENSE).
