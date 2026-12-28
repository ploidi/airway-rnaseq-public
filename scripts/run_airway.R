#!/usr/bin/env Rscript
# Count-level RNA-seq analysis of GSE52778: paired cell-line design.
suppressPackageStartupMessages({
  library(airway)
  library(DESeq2)
  library(SummarizedExperiment)
})
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) > 0) args[[1]] else "results/airway"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
f <- function(x) file.path(out, x)

data("airway", package = "airway")
raw_counts <- assay(airway)
meta <- as.data.frame(colData(airway))
stopifnot(ncol(raw_counts) == 8L, nrow(meta) == 8L,
          identical(colnames(raw_counts), rownames(meta)),
          !anyDuplicated(rownames(raw_counts)),
          all(is.finite(raw_counts)), all(raw_counts >= 0),
          all(raw_counts == floor(raw_counts)))
meta$cell <- factor(meta$cell)
meta$dex <- relevel(factor(meta$dex), ref = "untrt")
pair_table <- table(meta$cell, meta$dex)
stopifnot(nrow(pair_table) == 4L, ncol(pair_table) == 2L,
          all(pair_table == 1L), identical(levels(meta$dex), c("untrt", "trt")))

keep <- rowSums(raw_counts >= 10L) >= 4L
stopifnot(sum(keep) > 0L)
dds <- DESeqDataSetFromMatrix(countData = raw_counts[keep, , drop=FALSE],
                              colData = meta, design = ~ cell + dex)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
tab <- as.data.frame(res)
tab$gene_id <- rownames(tab)
tab$hit <- !is.na(tab$padj) & !is.na(tab$log2FoldChange) &
           tab$padj < 0.05 & abs(tab$log2FoldChange) >= 1
tab <- tab[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "hit")]
tab <- tab[order(tab$padj, na.last = TRUE), ]
write.csv(tab, f("differential_expression.csv"), row.names = FALSE, na = "NA")

qc <- data.frame(sample_id = colnames(raw_counts), cell = meta$cell, condition = meta$dex,
                 library_size = colSums(raw_counts), detected_genes = colSums(raw_counts > 0),
                 size_factor = sizeFactors(dds))
write.csv(qc, f("sample_qc.csv"), row.names = FALSE)

vst <- varianceStabilizingTransformation(dds, blind = FALSE)
v <- assay(vst)
vars <- apply(v, 1, var)
top <- head(order(vars, decreasing = TRUE), min(500L, nrow(v)))
pca <- prcomp(t(v[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_out <- data.frame(sample_id = rownames(pca$x), cell = meta$cell, condition = meta$dex,
                      PC1 = pca$x[, 1], PC2 = pca$x[, 2])
write.csv(pca_out, f("pca_coordinates.csv"), row.names = FALSE)

draw <- function(name, code) {
  png(f(name), width=1500, height=1100, res=150)
  on.exit(dev.off())
  force(code)
}
cols <- c(untrt = "#497DB0", trt = "#D36D45")
draw("pca.png", {
  plot(pca_out$PC1, pca_out$PC2, pch=19, cex=1.6, col=cols[as.character(meta$dex)],
       xlab=sprintf("PC1 (%.1f%%)", pct[1]), ylab=sprintf("PC2 (%.1f%%)", pct[2]),
       main="Airway smooth muscle: variance-stabilized PCA")
  text(pca_out$PC1, pca_out$PC2, labels=meta$cell, pos=3, cex=.8)
  legend("topright", legend=c("Untreated", "Dexamethasone"), col=cols, pch=19, bty="n")
})
draw("ma.png", plotMA(res, alpha=.05, main="DESeq2 MA: treated vs untreated"))
draw("volcano.png", {
  valid <- is.finite(tab$log2FoldChange) & !is.na(tab$padj)
  x <- tab$log2FoldChange[valid]
  y <- -log10(pmax(tab$padj[valid], .Machine$double.xmin))
  plot(x, y, pch=16, cex=.55, col=ifelse(tab$hit[valid], "#C45440", "#A9B3BD"),
       xlab="log2 fold change (treated / untreated)", ylab="-log10 adjusted p-value",
       main="Differential expression: dexamethasone")
  abline(v=c(-1,1), h=-log10(.05), lty=2, col="#60758A")
})
draw("heatmap.png", {
  genes <- head(tab$gene_id[!is.na(tab$padj)], 30L)
  stopifnot(length(genes) >= 2L)
  mat <- v[genes, , drop=FALSE]
  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0
  heatmap(z, Rowv=NA, Colv=NA, scale="none", col=colorRampPalette(c("#386B9C","white","#B84D39"))(101),
          labCol=paste(meta$cell, meta$dex, sep="\n"), cexRow=.65, cexCol=.8,
          margins=c(8,10), main="Top tested genes: row-standardized VST")
})
tested <- sum(!is.na(tab$padj))
summary <- data.frame(dataset="GSE52778", samples=ncol(raw_counts),
                      genes_input=nrow(raw_counts), genes_retained=nrow(tab),
                      genes_adjusted=tested, hits_up=sum(tab$hit & tab$log2FoldChange > 0, na.rm=TRUE),
                      hits_down=sum(tab$hit & tab$log2FoldChange < 0, na.rm=TRUE),
                      fdr_threshold=.05, abs_lfc_threshold=1,
                      design="~ cell + dex", contrast="trt_vs_untrt")
write.csv(summary, f("analysis_summary.csv"), row.names=FALSE)
writeLines(c(paste("airway version:", packageVersion("airway")),
             paste("DESeq2 version:", packageVersion("DESeq2")),
             capture.output(sessionInfo())), f("session_info.txt"))
cat("Completed count-level DESeq2 analysis. Outputs: ", out, "\n", sep="")

