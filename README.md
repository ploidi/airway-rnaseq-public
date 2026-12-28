# Airway RNA-seq analysis

[![Validate analysis](https://github.com/ploidi/airway-rnaseq-public/actions/workflows/validate.yml/badge.svg)](https://github.com/ploidi/airway-rnaseq-public/actions/workflows/validate.yml)

Public portfolio snapshot; the original development history remains private.

A reproducible, count-based differential gene expression portfolio project for human airway smooth muscle cells exposed to dexamethasone.

## Scientific question

How does dexamethasone change gene expression when differences between donor-derived cell lines are accounted for?

The analysis uses the public Bioconductor `airway` experiment package, derived from Himes et al. (2014), GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778). It contains eight samples from four cell lines, each measured with and without dexamethasone.

**Scope:** starts from published gene-level raw counts, not FASTQ. Read-level QC, alignment, quantification and clinical inference are not performed. This study is exploratory and does not establish patient-level treatment efficacy.

## Workflow

1. Load counts and sample metadata from Bioconductor.
2. Confirm integer, nonnegative counts and a balanced paired design.
3. Record library size and detected genes; remove low-count genes (at least 10 reads in at least four samples).
4. Fit DESeq2's negative-binomial model with design `~ cell + dex`. Contrast treated vs untreated; positive log2 fold change means higher expression after treatment.
5. Adjust p-values by Benjamini-Hochberg. Mark genes with FDR < 0.05 and absolute log2 fold change >= 1 as hits under a descriptive effect-size filter (not a formal threshold-based hypothesis test).
6. Export result tables, size factors, variance-stabilized PCA coordinates, PCA/MA/volcano/heatmap plots and R package/session metadata.
7. Validate output consistency and export a machine-readable summary for a future laboratory management application.

## Run

Install R and matching Bioconductor packages. For example, R 4.5 and Bioconductor 3.22 are the target environment. From the repository root:

```r
install.packages("BiocManager")
BiocManager::install(c("airway", "DESeq2", "SummarizedExperiment"), ask = FALSE)
```

```bash
Rscript scripts/run_airway.R results/airway
python scripts/validate_results.py results/airway
python -m unittest discover -s tests -v
```

The Dockerfile targets Bioconductor 3.22 (image/package download required), with Python installed for the validation step.

```bash
docker build -t airway-rnaseq .
docker run --rm -v "$PWD/results:/app/results" airway-rnaseq
```

PowerShell: use `-v "${PWD}/results:/app/results"` in place of the Unix mount expression.

## Outputs

| File | Meaning |
| --- | --- |
| sample_qc.csv | Sample, cell line, treatment, library size, detected genes and size factor |
| differential_expression.csv | Full DESeq2 results; unavailable tests remain NA |
| pca_coordinates.csv | PC1/PC2 and sample annotations |
| analysis_summary.csv | Sample/filter/test/hit counts and threshold metadata |
| pca.png, ma.png, volcano.png, heatmap.png | Diagnostic and exploratory visualizations |
| session_info.txt | R version and package provenance |
| summary.json | Validated, portable summary for downstream software |
| manifest.json | SHA-256 digests and byte sizes of exported results |

## Verified analysis result

Original development CI run 51968009221 completed successfully on 26 December 2026. Both the contract tests and the real DESeq2 run passed. The generated result summary was validated against the exported tables before artifact upload.

| Metric | Value |
| --- | ---: |
| Samples | 8 |
| Input genes | 63,677 |
| Genes retained | 16,139 |
| Genes with adjusted p-values | 15,826 |
| Upregulated hits | 490 |
| Downregulated hits | 461 |
| Total hits | 951 |

Hits use FDR < 0.05 and a descriptive absolute log2 fold-change filter >= 1, with treated vs untreated as the contrast. These are count-level, exploratory study results, not clinical findings.

The [verified summary](examples/verified_summary.json) is transcribed from the workflow's validated JSON stdout. The public [validation workflow](https://github.com/ploidi/airway-rnaseq-public/actions/workflows/validate.yml) regenerates CSV tables, figures and environment provenance as downloadable artifacts after a successful real-data run (subject to GitHub retention). Python contract tests use synthetic fixtures, not biological measurements.

## Quality checks

The output contract checks sample pairing, QC bounds, numerical DESeq2 fields, p-value consistency, hit counts and PNG chunk integrity. A SHA-256 manifest records result files for later integrity verification. Changes to the analysis scripts on main trigger the full real-data workflow and compare the summary against the previously verified run. The container targets Bioconductor 3.22 but is not fully digest/lockfile pinned; the recorded package versions and baseline check reveal rather than prevent dependency drift. No gene-level effect is asserted to exceed a formal hypothesis-test threshold; the fold-change cutoff is descriptive.

## References

- Himes BE et al. (2014). *RNA-seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells.* PLoS ONE 9(6):e99625. https://doi.org/10.1371/journal.pone.0099625
- [Bioconductor airway package](https://bioconductor.org/packages/airway)
- [DESeq2 analysis vignette](https://bioconductor.org/packages/DESeq2)

Portfolio project by Yiğit Bozbay, developed with AI-assisted coding support. Results are research/educational outputs, not medical advice.
