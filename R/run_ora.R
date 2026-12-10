#' Perform an ORA
#'
#' Performs both a Gene Ontology and KEGG analysis on a set of DEGs
#' from a specified organism.
#'
#' @param degs A data frame of DEGs, as returned by [run_de()]
#' @param orgdb An organism database containing genome annotations,
#'  default is the human database.
#' @param organism The organism code that is used in the KEGG analysis function.
#'  default is '"hsa"', for human
#' @param pvalue The p-value cutoff used by the enrich functions. Default 0.05.
#'
#' @returns A list containing both the GO and KEGG analysis results
#' @export
#'
#' @examples
#' \dontrun{
#' degs <- run_de(dge, fdr = 0.05, lfc = 1)
#' ORA_results <- run_ORA(degs)
#' }
run_ora <- function(degs, orgdb = org.Hs.eg.db::org.Hs.eg.db,
                    organism = "hsa", pvalue = 0.05) {
  genes <- degs$SYMBOL
  entrez_genes <- clusterProfiler::bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb, drop = TRUE)
  entrez_genes <- unique(entrez_genes$ENTREZID)

  results_go <- clusterProfiler::enrichGO(gene = entrez_genes,
                                         OrgDb = orgdb,
                                         keyType = "ENTREZID",
                                         ont = "ALL",
                                         pvalueCutoff = pvalue,
                                         pAdjustMethod = "BH")

  results_kegg <- clusterProfiler::enrichKEGG(gene = entrez_genes,
                                             organism = organism,
                                             pvalueCutoff = pvalue,
                                             pAdjustMethod = "BH")

  list(go = results_go, kegg = results_kegg) # each list item = one ORA result
}
