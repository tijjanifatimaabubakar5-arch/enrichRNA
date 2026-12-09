#' Create three relevant graphs based on ORA data
#'
#' Uses either gene ontology or kegg ORA data to create an excel sheet
#' containing a cnetplot, a dotplot and a tree plot based on the data.
#'
#' @param ora_results The results from the ORA, can use either genome
#'  ontology or KEGG data.
#' @param filename The name of the excel sheet that is to be created with
#'  with this function.
#'
#' @returns none
#' @export
#'
#' @examples
#' \dontrun{
#' DEGgraphs(ora_results$go)
#' }
deg_graphs <- function(ora_results, filename = "workbook_1.xlsx") {
  file <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(file, "data")

  cnet_plot <- enrichplot::cnetplot(ora_results, showCategory = 5)
  print(cnet_plot)
  openxlsx::insertPlot(file,
                       "data",
                       width = 6,
                       height = 4,
                       startRow = 1,
                       startCol = 1)

  dot_plot <- enrichplot::dotplot(ora_results, showCategory = 5)
  print(dot_plot)
  openxlsx::insertPlot(file,
                       "data",
                       width = 6,
                       height = 4,
                       startRow = 1,
                       startCol = 10)

  termsim <- enrichplot::pairwise_termsim(ora_results)
  tree_plot <- enrichplot::treeplot(termsim, showCategory = 10)
  print(tree_plot)
  openxlsx::insertPlot(file,
                       "data",
                       width = 6,
                       height = 4,
                       startRow = 1,
                       startCol = 20)

  openxlsx::saveWorkbook(file, file = filename, overwrite = TRUE)
}
