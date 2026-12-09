#' Differential expression analysis with edgeR
#'
#' Normalizes the counts, fits a quasi-likelihood GLM and tests for
#' differential expression between the groups in the DGEList. Optionally
#' accounts for paired samples from the same individual.
#'
#' @param dge A `DGEList`, as returned by [import_counts()].
#' @param fdr FDR threshold for significance. Default 0.05.
#' @param lfc Minimum absolute log2 fold change. Default 1.
#' @param paired Logical. If `TRUE`, the individual is added to the design
#'   as a blocking factor (paired analysis). Default `TRUE`.
#' @param pair_col Column in `dge$samples` identifying the individual.
#'   Default `"individual"`.
#'
#' @return A data frame of significant DE genes with columns `SYMBOL`,
#'   `logFC`, `logCPM`, `F`, `PValue` and `FDR`, sorted by FDR.
#' @export
#'
#' @examples
#' \dontrun{
#' dge <- import_counts("counts.txt", "samples.txt")
#' degs <- run_de(dge, fdr = 0.05, lfc = 1)
#' }
run_de <- function(dge, fdr = 0.05, lfc = 1, paired = TRUE,
                   pair_col = "individual") {
  dge <- edgeR::calcNormFactors(dge)
  group <- dge$samples$group

  if (paired) {
    pair <- factor(dge$samples[[pair_col]])
    design <- stats::model.matrix(~ pair + group)
  } else {
    design <- stats::model.matrix(~ group)
  }

  dge <- edgeR::estimateDisp(dge, design)
  fit <- edgeR::glmQLFit(dge, design)
  res <- edgeR::glmQLFTest(fit, coef = ncol(design))  # last column = group effect

  tab <- edgeR::topTags(res, n = Inf)$table
  tab <- data.frame(SYMBOL = rownames(tab), tab, row.names = NULL)

  degs <- tab[tab$FDR < fdr & abs(tab$logFC) > lfc, ]
  message(nrow(degs), " DE genes (FDR < ", fdr, ", |log2FC| > ", lfc, "): ",
          sum(degs$logFC > 0), " up, ", sum(degs$logFC < 0), " down in ",
          levels(group)[2])
  degs
}
