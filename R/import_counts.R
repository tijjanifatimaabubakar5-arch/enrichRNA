#' Import RNA-seq counts and filter low-expressed genes
#'
#' Reads a tab-separated counts file and a sample table, matches samples
#' between them, and removes genes whose mean log2 CPM is below a cutoff.
#'
#' @param counts_file Path to a tab-separated counts file. The first column
#'   must contain gene symbols; the remaining columns are samples.
#' @param sample_file Path to a tab-separated sample table with one row per
#'   sample and a column named `sample` matching the counts column names.
#' @param cutoff Minimum mean log2 CPM for a gene to be kept. Default 1.
#' @param group_col Column in the sample table defining the groups to
#'   compare. Default `"disease"`.
#' @param ref_level Reference (control) level of `group_col`. Default `"normal"`.
#'
#' @return A filtered `DGEList` object (edgeR) with the sample information
#'   stored in its `samples` slot.
#' @export
#'
#' @examples
#' \dontrun{
#' dge <- import_counts("E-MTAB-2523.counts.txt",
#'                      "E-MTAB-2523_sample_table.txt", cutoff = 1)
#' }
import_counts <- function(counts_file, sample_file, cutoff = 1,
                          group_col = "disease", ref_level = "normal") {
  counts  <- utils::read.delim(counts_file, row.names = 1, check.names = FALSE)
  samples <- utils::read.delim(sample_file)

  # Put the sample table in the same order as the counts columns
  idx <- match(colnames(counts), samples$sample)
  if (anyNA(idx)) {
    stop("Some samples in the counts file are missing from the sample table.")
  }
  samples <- samples[idx, ]

  group <- stats::relevel(factor(samples[[group_col]]), ref = ref_level)
  dge <- edgeR::DGEList(counts = counts, samples = samples, group = group)

  # Filter on mean log2 CPM
  keep <- rowMeans(edgeR::cpm(dge, log = TRUE)) > cutoff
  dge <- dge[keep, , keep.lib.sizes = FALSE]

  message(sum(keep), " of ", length(keep), " genes kept (cutoff = ", cutoff, ")")
  dge
}
