# Technical walkthrough and interview preparation

## Experimental design
- GSE52778 includes multiple drug conditions. The Bioconductor airway object is a subset: four cell lines, each untreated and dexamethasone-treated.
- The paired model is `~ cell + dex`: cell is a blocking factor, dex is the treatment coefficient.
- The contrast `trt_vs_untrt` means a positive log2 fold change represents higher expression in the treated sample group.
- Four biological pairs are a small study; not a clinical trial or drug-response prediction model.

## Statistical steps
- Use raw integer gene counts rather than TPM/FPKM because DESeq2 estimates sampling variation from counts.
- Filter low-abundance features to reduce noise and computational burden.
- DESeq2 estimates library size factors and gene-specific dispersion; it fits a negative-binomial GLM and derives Wald-test p-values.
- The Benjamini-Hochberg adjusted p-value addresses multiple comparisons. FDR < 0.05 is the primary decision threshold; adding |log2FC| >= 1 is a descriptive effect-size filter, not a formal LFC-threshold test.
- Some genes have NA adjusted p-values because of independent filtering or unavailable tests. They are not automatically significant.
- VST transforms counts for sample-level exploration (PCA/heatmap), not for inference in the DESeq2 model.

## Diagnostics
- Library size and detected genes reveal sample-level count differences; size factors are normalization estimates, not direct sequencing depth.
- PCA shows the major axes of sample variation, not proof of a biological effect. Inspect whether cell line and treatment explain grouping and whether samples are unusual.
- MA plot visualizes mean expression versus log2 fold change; volcano plot combines adjusted significance and effect direction.
- Heatmap uses top tested genes and row-wise standardization; it is a selected exploratory plot and not independent validation.
- Record the environment and thresholds. Check `summary.json` against `differential_expression.csv`.

## Scope boundaries
A full raw-read workflow would first perform FastQC and MultiQC, then alignment/quantification, followed by count generation and the analysis here. That upstream workflow is not included or claimed. The project does not draw clinical conclusions.

## Practice explaining
1. Why do we use a paired design instead of comparing all treated samples against all controls without a block?
2. What does log2FC = +1 mean? What does -1 mean?
3. Why is an adjusted p-value needed when testing thousands of genes?
4. Why are VST values used for PCA but not fed into the negative-binomial model?
5. Which parts of the workflow were actually executed? What do the Python tests verify, and what remains to run?
6. How would you extend the pipeline to FASTQ data, pathway enrichment, independent validation and LIMS integration?

