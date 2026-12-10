#' Create three relevant graphs based on ORA data
#'
#' Uses either gene ontology or kegg ORA data to create an excel sheet
#' containing a cnet plot, a dotplot and a treeplot based on the data.
#'
#' @param ora_results ORA, can use either genome ontology or KEGG data,
#'  e.g. one item from the list created by run_ora.
#' @param filename The name of the excel sheet that is to be created with
#'  with this function.
#' @param width Width of the graphs. Default 6.
#' @param height Height of the graphs. Default 4.
#' @param categories Number of enriched categories shown in the graphs.
#'  Default 5.
#'
#' @returns none
#' @export
#'
#' @examples
#' \dontrun{
#' DEGgraphs(ora_results$go)
#' }
deg_graphs <- function(ora_results, filename = "ora_graphs.xlsx", width = 6, height = 4, categories = 5) {
  file <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(file, "graphs")

  # cnet plot
  cnet_plot <- enrichplot::cnetplot(ora_results, showCategory = categories)
  print(cnet_plot)
  openxlsx::insertPlot(file,
                       "graphs",
                       width = width,
                       height = height,
                       startRow = 1,
                       startCol = 1)

  # dotplot
  dot_plot <- enrichplot::dotplot(ora_results, showCategory = categories)
  print(dot_plot)
  openxlsx::insertPlot(file,
                       "graphs",
                       width = width,
                       height = height,
                       startRow = 1,
                       startCol = 10)

  # treeplot
  termsim <- enrichplot::pairwise_termsim(ora_results)
  tree_plot <- enrichplot::treeplot(termsim, showCategory = categories)
  print(tree_plot)
  openxlsx::insertPlot(file,
                       "graphs",
                       width = width,
                       height = height,
                       startRow = 1,
                       startCol = 20)

  openxlsx::saveWorkbook(file, file = filename, overwrite = TRUE) # saves workbook in wd
}
