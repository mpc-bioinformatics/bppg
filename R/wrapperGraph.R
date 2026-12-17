# Functions in this file:
# generateGraphsFromFASTA
# generateGraphsFromQuantData

#' Generate graphs from a FASTA file
#'
#' @param fasta                   \strong{list of vector of chars} \cr
#'                                A fasta file, already read into R by
#'                                [Biostrings::readAAStringSet()].
#' @param collProtNodes           \strong{logical} \cr
#'                                If \code{TRUE}, the protein nodes will
#'                                be collapsed.
#' @param collPeptNodes           \strong{logical} \cr
#'                                If \code{TRUE}, the peptide nodes will
#'                                be collapsed.
#' @param outpath                 \strong{character} \cr
#'                                The path where intermediate results are
#'                                saved. If \code{NULL}, results are not saved.
#' @param suffix                  \strong{character} \cr
#'                                The suffix for saving results.
#'                                will also be saved.
#' @param protOrigin             \strong{list or data.frame} \cr
#'                                A list with the protein orgin corresponding to
#'                               [fasta], proteins are used as rownames/index.
#' @param verbose     \strong{logical} \cr
#'                    If \code{TRUE}, additional information on each iteration
#'                    of the optimization is printed
#' @param ...         Additional arguments to bppg::digestFASTA()
#'
#' @return Subgraphs (i.e. connected components) from the graph generated from
#'         the FASTA file.
#' @export
#'
#' @examples
#' library(Biostrings)
#' file <- system.file("extdata", "uniprot_proteome_Scerevisiae_filtered.fasta",
#'      package = "bppg")
#' fasta <- Biostrings::readAAStringSet(file)
#' graphs <- bppg::generateGraphsFromFASTA(fasta)
#'
#' @importFrom checkmate assertPathForOutput
#' @importFrom utils write.table
generateGraphsFromFASTA <- function(fasta,
    collProtNodes = TRUE,
    collPeptNodes = TRUE,
    outpath = NULL,
    suffix = NULL,
    protOrigin = NULL,
    verbose = FALSE,
    ...) {
    if (verbose) message("Digesting FASTA file ...")
    edgelist <- digestFASTA(fasta, protOrigin = protOrigin,
        verbose = verbose, ...)
    if (!is.null(outpath)) {
        if (verbose) message("Saving edgelist ...")
        checkmate::assertPathForOutput(outpath, overwrite = TRUE)
        utils::write.table(edgelist, sep = "\t", row.names = FALSE,
            file = file.path(outpath, paste0("edgelist_", suffix, ".txt")))
    }

    graphs <- generateGraphsFromEdgelist(edgelist, collProtNodes, collPeptNodes)

    if (collProtNodes && collPeptNodes) suffix2 <- "collprotpept_"
    if (collPeptNodes && !collProtNodes) suffix2 <- "collpept_"
    if (collProtNodes && !collPeptNodes) suffix2 <- "collprot_"
    if (!collProtNodes && !collPeptNodes) suffix2 <- NULL

    if (!is.null(outpath)) {
        saveRDS(graphs, file = file.path(outpath, paste0("subgraphs_",
                    suffix2, suffix, ".rds")))
    }
    return(graphs)
}


#' Generate graphs from quantitative peptide-level data
#'
#' @param D                   \strong{SummarizedExperiment} \cr
#'                            SummarizedExperiment dataset containing peptide
#'                            intensities, e.g. created with
#'                            [bppg::readMqPeptideTable()].
#' @param fasta               \strong{list of vector of characters} \cr
#'                            A fasta file used for identification of
#'                            peptides in already read into R by
#'                            [Biostrings::readAAStringSet()].
#' @param group               \strong{character factor} \cr
#'                            The groups per sample for aggregation, if not already
#'                            in SummarizedExperiment::colData(D)$group.
#' @param outpath             \strong{character} \cr
#'                            The output path for the results.
#' @param missed_cleavages    \strong{integer} \cr
#'                            The number of allowed missed cleavages
#'                            in a peptide.
#' @param min_aa              \strong{integer} \cr
#'                            The minimum number of amino acids
#'                            in a peptide.
#' @param max_aa              \strong{integer} \cr
#'                            The maximum number of amino acids
#'                            in a peptide.
#' @param seq_column          \strong{character} \cr
#'                            The column name of the column of D with the
#'                            peptide sequences.
#' @param norm_method         \strong{character} \cr
#'            The method of normalization. Options are "nonorm"
#'            (no normalization), "median", "loess",  "quantile" or "lts"
#'             normalization. Default is "loess"
#' @param collProtNodes       \strong{logical} \cr
#'                            If \code{TRUE}, the protein nodes
#'                            will be collapsed.
#' @param collPeptNodes       \strong{logical} \cr
#'                            If \code{TRUE}, the peptide nodes
#'                            will be collapsed.
#' @param suffix              \strong{character} \cr
#'                            The suffix for output files.
#' @param protOrigin          \strong{list or data.frame} \cr
#'                            A list with the protein orgin corresponding to
#'                            [fasta], proteins are used as rownames/index.
#' @param verbose     \strong{logical} \cr
#'                    If \code{TRUE}, additional information on each iteration
#'                    of the optimization is printed
#' @param ...                      Additional arguments for [.digest2()].
#'
#' @return A list of list of graphs. The outer list is for the different
#'         possible comparisons, the inner layer is for the independet graphs in
#'         that comparison.
#' @export
#'
#' @seealso [bppg::readMqPeptideTable()], [Biostrings::readAAStringSet()],
#'          [generateQuantGraphs()], [bppg::generateGraphsFromFASTA()]
#'
#' @examples
#' library(Biostrings)
#' file <- system.file("extdata", "uniprot_proteome_Scerevisiae_filtered.fasta",
#'     package = "bppg")
#' fasta <- Biostrings::readAAStringSet(file)
#'
#' file <- system.file("extdata", "peptides_filtered.txt", package = "bppg")
#' group <- factor(rep(1:9, each = 3))
#' D <- readMqPeptideTable(path = file, group = group, LFQ = TRUE,
#'     remove_contaminants = FALSE)
#'
#' graphs <- bppg::generateGraphsFromQuantData(D, fasta)
#'
#' @importFrom checkmate assertPathForOutput
#' @importFrom openxlsx write.xlsx
#' 
# TODO include imputation options to work with other functions ins this branch!
generateGraphsFromQuantData <- function(D,
    fasta,
    group = NULL,
    outpath = NULL,
    missed_cleavages = 2,
    min_aa = 6,
    max_aa = 50,
    seq_column = "Sequence",
    norm_method = "loess",
    collProtNodes = TRUE,
    collPeptNodes = FALSE,
    suffix = "",
    protOrigin = NULL, 
    imp_method = NULL,
    verbose = FALSE,
    ...) {
    checkmate::assertClass(D, "SummarizedExperiment")
    checkmate::assertMatrix(SummarizedExperiment::assays(D)$intensities,
        all.missing=FALSE)
    checkmate::assert(checkmate::check_class(fasta, "AAStringSet"),
        checkmate::checkList(fasta))

    if (verbose) message("Digesting FASTA file...")
    edgelist <- digestFASTA(fasta, missed_cleavages = missed_cleavages,
        min_aa = min_aa, max_aa = max_aa, protOrigin = protOrigin,
        verbose = verbose, ...)

    if (!is.null(outpath)) {
        checkmate::assertPathForOutput(outpath, overwrite = TRUE)
        openxlsx::write.xlsx(edgelist, file = file.path(outpath, paste0(
                "edgelist_fasta_", suffix, ".xlsx")),
            overwrite = TRUE, keepNA = TRUE)
    }

    ## add normalization
    D_norm <- normalizePeptideIntensities(D, method = norm_method)

    if (!is.null(outpath)) {
        openxlsx::write.xlsx(
            SummarizedExperiment::assays(D_norm)$intensities_norm,
            file = file.path(outpath, paste0("peptides_", norm_method, "_", suffix,
                ".xlsx")), overwrite = TRUE, keepNA = TRUE)
    }

    ## aggregate replicates by calculating the mean
    if (is.null(group)) {
        group <- factor(SummarizedExperiment::colData(D)$group)
    }
    D_aggr <- aggregateReplicates(D_norm, method = "mean", missing.limit = 0.4,
        group = group, seq_col = seq_column, imp_method = imp_method)

    if (!is.null(outpath)) {
        openxlsx::write.xlsx(SummarizedExperiment::assays(D_aggr)$intensities,
            file = file.path(outpath, paste0("aggr_peptides_", suffix, ".xlsx")),
            overwrite = TRUE, keepNA = TRUE)
    }

    ## calculate the peptide ratio table
    groups  <- levels(group)
    peptide_ratios <- calculatePeptideRatios(D = D_aggr,
        group_levels = groups)
    if (!is.null(outpath)) {
        openxlsx::write.xlsx(
            SummarizedExperiment::assays(peptide_ratios)$logRatios,
            file = file.path(outpath,paste0("peptide_ratios_", suffix, ".xlsx")),
            overwrite = TRUE, keepNA = TRUE)
    }
    ## wieso macht er hier was anderes als beim testen????
    ## Generierung der Graphen (man braucht peptide_ratios und fasta_edgelist!)
    graphs <- generateQuantGraphs(exp_peptide_ratios = peptide_ratios,
        fasta_edgelist = edgelist,
        outpath = outpath, seq_column = seq_column,
        collProtNodes = collProtNodes,
        collPeptNodes = collPeptNodes,
        suffix = suffix)
    return(graphs)
}
