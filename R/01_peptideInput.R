# Functions in this file:
# .extractIntensities
# readFpPeptideTable
# readMqPeptideTable


#' Helper function for read functions.
#' 
#' .extractIntensities extracts the intensity columns and columns of interest
#' from a given dataframe.
#'
#' @param D                         \strong{data.frame} \cr
#'                                  Data frame of peptides.txt from MaxQuant
#' @param col_pattern               \strong{character} \cr
#'                                  Pattern to recognize intensity columns by.
#'                                  Should be "Intensity." or "LFQ.intensity."
#' @param rename_columns            \strong{logical} \cr
#'                                  If \code{TRUE}, "Intensity." or
#'                                  "LFQ.intensity." are removed
#' @return returns intensity dataframe
#' @keywords internal
#'
#' @importFrom stringr str_replace
#'
.extractIntensities <- function(D, col_pattern, rename_columns){
    intensities <- D[, grep(col_pattern, colnames(D))]
    if (ncol(intensities) == 0) {
        message("No intensity column extracted, make sure you are using the",
            " correct read function")
    }
    if (rename_columns) {
        colnames(intensities) <- stringr::str_replace(colnames(intensities),
            col_pattern, "")
    }
    return(intensities)
}


#' Import of FragPipe's combined_peptide.tsv-table.
#'
#' @param path                      \strong{character} \cr
#'                                  The path to the peptides.txt table.
#' @param group                     \strong{factor} \cr
#'                                  Factor of group names corresponding
#'                                  to the order of samples.
#' @param rename_columns            \strong{logical} \cr
#'                                  If \code{TRUE}, "Intensity." or
#'                                  "LFQ.intensity." are removed
#' @param zeroToNA                  \strong{logical} \cr
#'                                  If \code{TRUE}, zeros are converted to NAs.
#' @param remove_empty_rows         \strong{logical} \cr
#'                                  If \code{TRUE}, rows with only NAs are
#'                                  removed.
#' @param further_columns_to_keep   \strong{character or integer} \cr
#'                                  Names of additional columns to keep,
#'                                  except peptide sequence and intensities. 
#'                                  Indices can also be used but are not 
#'                                  recommended.
#' 
#' @return A SummarizedExperiment with intensities, sequences, and optional data
#'         for the rowData dataframe.
#' @export
#'
#' @examples
#' file <- system.file("extdata", "peptides_FP_filtered.tsv", package = "bppg")
#' D1 <- bppg::readFpPeptideTable(file)
#' 
#' @importFrom checkmate assert assertFileExists assertFactor assertFlag 
#' @importFrom checkmate checkNames checkSubset
#' @importFrom utils read.table
#' @importFrom SummarizedExperiment SummarizedExperiment

readFpPeptideTable <- function(path, group = NULL,
    rename_columns = TRUE, zeroToNA = TRUE,
    remove_empty_rows = TRUE,
    further_columns_to_keep = NULL) {
    checkmate::assertFileExists(path, access = "", extension = NULL)
    checkmate::assertFactor(group, null.ok = TRUE)
    checkmate::assertFlag(rename_columns)
    checkmate::assertFlag(zeroToNA)
    checkmate::assertFlag(remove_empty_rows)

    D <- utils::read.table(path, sep = "\t", header = TRUE)
    rownames(D) <- D$Peptide.Sequence

    intensities <- .extractIntensities(D, ".Intensity", rename_columns)

    if (zeroToNA) {
        intensities[intensities == 0] <- NA
        if (remove_empty_rows) {
            validvalues <- rowSums(!is.na(intensities))
            D <- D[validvalues >= 1, ]
            intensities <- intensities[validvalues >= 1, ]
        }
    }

    if(is.null(group)){
        colDF <- data.frame(sample = colnames(intensities))
    } else {
        colDF <- data.frame(sample = colnames(intensities), group = group)
    }

    if (is.null(further_columns_to_keep)) {
        rowDF <- data.frame(Sequence = D$Peptide.Sequence)
    } else {
        checkmate::assert(checkmate::checkNames(further_columns_to_keep, 
            subset.of = colnames(D)), checkmate::checkSubset(
                further_columns_to_keep, seq_along(colnames(D))))
        further_columns <- D[, further_columns_to_keep, drop = FALSE]
        colnames(further_columns) <- further_columns_to_keep
        rowDF <- data.frame(Sequence = D$Peptide.Sequence, further_columns)
    }
    return(SummarizedExperiment::SummarizedExperiment(
        assays = list(intensities= as.matrix(intensities)), 
        colData = colDF, rowData = rowDF))
}




#' Import of MaxQuant's peptide.txt-table.
#'
#' @param path                      \strong{character} \cr
#'                                  The path to the peptides.txt table.
#' @param group                     \strong{factor} \cr
#'                                  Factor of group names corresponding
#'                                  to the order of samples.
#' @param LFQ                       \strong{logical} \cr
#'                                  If \code{TRUE}, LFQ intensities are used,
#'                                  if FALSE, raw (unnormalized) intensities
#' @param remove_contaminants       \strong{logical} \cr
#'                                  If \code{TRUE}, peptide sequences from
#'                                  potential contaminants are removed
#' @param rename_columns            \strong{logical} \cr
#'                                  If \code{TRUE}, "Intensity." or
#'                                  "LFQ.intensity." are removed
#' @param zeroToNA                  \strong{logical} \cr
#'                                  If \code{TRUE}, zeros are converted to NAs.
#' @param remove_empty_rows         \strong{logical} \cr
#'                                  If \code{TRUE}, rows with only NAs are
#'                                  removed.
#' @param further_columns_to_keep   \strong{character or integer} \cr
#'                                  Names of additional columns to keep,
#'                                  except peptide sequence and intensities. 
#'                                  Indices can also be used but are not 
#'                                  recommended.
#' @param verbose                   \strong{logical} \cr
#'                                  If \code{TRUE}, additional information on
#'                                  the data extraction is
#'                                  printed
#' @return A SummarizedExperiment with intensities, sequences, and optional data
#'         for the rowData dataframe.
#' @export
#'
#' @examples
#' file <- system.file("extdata", "peptides_filtered.txt", package = "bppg")
#' D <- readMqPeptideTable(path = file, LFQ = TRUE, remove_contaminants = FALSE)
#'
#' @importFrom checkmate assert assertFileExists assertFactor assertFlag 
#' @importFrom checkmate checkNames checkSubset
#' @importFrom utils read.table
#' @importFrom SummarizedExperiment SummarizedExperiment

readMqPeptideTable <- function(path, group = NULL, LFQ = FALSE,
    remove_contaminants = FALSE,
    rename_columns = TRUE, zeroToNA = TRUE,
    remove_empty_rows = TRUE,
    further_columns_to_keep = NULL,
    verbose = FALSE) {
    checkmate::assertFileExists(path, access = "", extension = NULL)
    checkmate::assertFactor(group, null.ok = TRUE)
    checkmate::assertFlag(LFQ)
    checkmate::assertFlag(remove_contaminants)
    checkmate::assertFlag(rename_columns)
    checkmate::assertFlag(zeroToNA)
    checkmate::assertFlag(remove_empty_rows)
    checkmate::assertFlag(verbose)

    D <- utils::read.table(path, sep = "\t", header = TRUE)
    rownames(D) <- D$Sequence

    ## remove decoy entries:
    ind_decoy <- NULL
    if (!all(is.na(D$Reverse))) {
        ind_decoy <- (D$Reverse == "+")
        D <- D[!ind_decoy, ]
    }
    if (verbose) message("Removed ", sum(ind_decoy), " decoy sequences.")

    if (remove_contaminants) {
        if (!all(is.na(D$Potential.contaminant))) {
            ind_cont <- D$Potential.contaminant == "+"
            D <- D[!ind_cont, ]
            if (verbose) message("Removed ", sum(ind_cont),
                " contaminant sequences.")
        }
    }

    if (LFQ) {
        intensities <- .extractIntensities(D, "LFQ.intensity.", rename_columns)
    } else {
        intensities <- .extractIntensities(D, "Intensity.", rename_columns)
    }

    if (zeroToNA) {
        intensities[intensities == 0] <- NA
        if (remove_empty_rows) {
            validvalues <- rowSums(!is.na(intensities))
            D <- D[validvalues >= 1, ]
            intensities <- intensities[validvalues >= 1, ]
        }
    }

    if(is.null(group)){
        colDF <- data.frame(sample = colnames(intensities))
    } else {
        colDF <- data.frame(sample = colnames(intensities), group = group)
    }

    if (is.null(further_columns_to_keep)) {
        rowDF <- data.frame(Sequence = D$Sequence)
    } else {
        checkmate::assert(checkmate::checkNames(further_columns_to_keep, 
            subset.of = colnames(D)), checkmate::checkSubset(
                further_columns_to_keep, seq_along(colnames(D))))   
        further_columns <- D[, further_columns_to_keep, drop = FALSE]
        colnames(further_columns) <- further_columns_to_keep
        rowDF <- data.frame(Sequence = D$Sequence, further_columns)
    }
    return(SummarizedExperiment::SummarizedExperiment(
        assays = list(intensities=as.matrix(intensities)),
        colData = colDF, rowData = rowDF))
}

