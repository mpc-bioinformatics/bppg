# Functions in this file:
# .cleave()
# .digest2()
# digestFASTA()

### modified version of OrgMassSpecR::Digest (.cleave() and .digest2())
### - deleted functionality to calculate peptide masses &
###   enzymes other than trypsin
### - interpret "missed" argument as maximum number of allowed missed cleavages
###   and only warn if nr or missed cleavages is not possible

#' Cleavage of a single protein sequence.
#'
#' @inheritParams .digest2
#' @param start              \strong{integer vector} \cr
#'                           Index of where peptides start
#' @param stop               \strong{integer vector} \cr
#'                           Index of where peptides stop
#' @param miss               \strong{integer} \cr
#'                           which order of missed cleavages,
#'                           e.g. 0 = no missed cleavage
#'
#' @return A dataframe with information (inkl. peptide sequence and start value)
#'         of the peptides.
#' @keywords internal
#'
#' @seealso [.digest2()], [digestFASTA()]
#'
.cleave <- function(sequence, start, stop, miss) {
    peptide <- substring(sequence, start, stop)
    mc <- rep(miss, times = length(peptide))
    return(data.frame(sequence = peptide, start, stop, mc,
        stringsAsFactors = FALSE))
}

#' Digestion of a single protein sequence. 
#' 
#' A function which digests single protein sequences. This was adapted from 
#' OrgMassSpecR::Digest() by Nathan Dodder. 
#'
#' @param sequence           \strong{character} \cr
#'                           The protein sequence.
#' @param enzyme             \strong{character} \cr
#'                           The enzyme used in digestion e.g. "trypsin" (does
#'                           not cut before proline).
#' @param missed             \strong{character} \cr
#'                           The maximal number of missed cleavages.
#' @param warn               \strong{logical} \cr
#'                           If \code{TRUE}, warnings will be printed e.g. if a
#'                           protein has no cleavage site.
#' @param remove_initial_M   \strong{logical} \cr
#'                           If \code{TRUE}, the initial methionine will be
#'                           removed from the peptides.
#'
#' @return A vector of peptides.
#' @keywords internal
#'
#' @seealso [digestFASTA()]
#'
#' @examples
#' library(Biostrings)
#' file <- system.file("extdata", "uniprot_proteome_Scerevisiae_filtered.fasta",
#'     package = "bppg")
#' fasta <- Biostrings::readAAStringSet(file)
#'
#' # digest first protein sequence in the fasta file:
#' digested_proteins <- bppg:::.digest2(as.character(fasta[[1]]))

.digest2 <- function(sequence,
    enzyme = "trypsin",
    missed = 0,
    warn = TRUE,
    remove_initial_M = TRUE) {
    seq_vector <- strsplit(sequence, split = "")[[1]]
    end_position <- length(seq_vector)

    #cleaving rule
    if (enzyme == "trypsin") {
        if (seq_vector[end_position] == "K" | seq_vector[end_position] == "R") {
            seq_vector[end_position] <- "!"
            seq_string <- paste(seq_vector, collapse = "")
        } else {
            seq_string <- sequence
        }
        seq_string <- gsub("KP", "!P", seq_string)
        seq_string <- gsub("RP", "!P", seq_string)
        seq_vector <- strsplit(seq_string, split = "")[[1]]
        stop <- grep("K|R", seq_vector)
        start <- stop + 1
    }

    if (enzyme != "trypsin") {
        stop("undefined enzyme, only 'trypsin' is currently supported")
    }
    if (length(stop) == 0) {
        if (warn) warning("sequence does not contain cleavage sites")
        return(data.frame(sequence = sequence, start = 1,
                stop = nchar(sequence), mc = 0))
    }
    if (missed > length(stop)) {
        if (warn){
            warning("number of specified missed cleavages is greater ",
                "than the possible maximum")
        }
    }

    stop_ <- stop
    start <- c(1, start)
    stop <- c(stop, end_position)
    results <- .cleave(sequence, start, stop, 0)
    if (missed > 0) {
        for (i in seq_len(min(missed, length(stop_)))) { # limited by missed
            start_tmp <- start[seq_len(length(start) - i)]
            stop_tmp <- stop[seq(1 + i, length(stop))]
            peptide <- .cleave(sequence, start_tmp, stop_tmp, i)
            results <- rbind(results, peptide)
        }
    }
    if (remove_initial_M) {
        y2 <- results[results$start == 1, ] ## there should be at least 1
        y2 <- y2[substr(y2$sequence, 1, 1) == "M", ]

        if (nrow(y2) > 0) {
            y2$sequence <- substr(y2$sequence, 2, nchar(y2$sequence))
            y2$start <- 2
            results <- rbind(results, y2)
        }
    }
    return(results$sequence)
}


# originally licensed under: BSD_2_clause + file LICENSE
# Copyright (c) 2011-2026, Nathan Dodder
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are
# met:
#
#   Redistributions of source code must retain the above copyright
# notice, this list of conditions and the following disclaimer.
#
#   Redistributions in binary form must reproduce the above copyright
# notice, this list of conditions and the following disclaimer in
# the documentation and/or other materials provided with the
# distribution.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
# LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
# A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
# HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
# SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
# LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
# DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
# THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.








#' In silico tryptic digestion of whole FASTA file.
#'
#' @param fasta              \strong{AAStringSet} or \strong{list of character sequence} \cr
#'                           A fasta file, already read into R by
#'                           [Biostrings::readAAStringSet()] or [seqinr::read.fasta()]. If several protein origins
#'                           are used they should be combined into one flatten
#'                           list and a list with the corresponding origins
#'                           should be provided for \strong{protOrigin}.
#' @param missed_cleavages   \strong{integer} \cr
#'                           The maximal number of missed cleavages.
#' @param min_aa             \strong{integer} \cr
#'                           The minimal number of amino acids
#'                           (set to 0 for no filtering).
#' @param max_aa             \strong{integer} \cr
#'                           The maximal number of amino acids
#'                           (set to Inf for no filtering).
#' @param protOrigin         \strong{list} \cr
#'                           A list with the protein origin corresponding to
#'                           [fasta], proteins are used as index.
#' @param verbose            \strong{logical} \cr
#'                           If \code{TRUE}, additional information on
#'                           each iteration of the digestion is
#'                           printed.
#' @param ...                Additional arguments for [.digest2()].
#' @inheritDotParams .digest2
#'
#' @return data.frame with proteins and their peptide sequences, filtered
#'         for minimal and maximal number of amino acids.
#' @export
#'
#'
#' @seealso [.digest2()]
#'
#' @examples
#' library(Biostrings)
#' file <- system.file("extdata", "uniprot_proteome_Scerevisiae_filtered.fasta",
#'     package = "bppg")
#' fasta <- Biostrings::readAAStringSet(file)   
#' res <- digestFASTA(fasta)
#'
#' @importFrom checkmate assertFlag assertInt assertList checkClass checkList
#' @importFrom pbapply pblapply pboptions
#'
digestFASTA <- function(fasta,
    missed_cleavages = 2,
    min_aa = 6,
    max_aa = 50,
    protOrigin = NULL,
    verbose = FALSE,
    ...)  {
    checkmate::assert(checkmate::checkClass(fasta, "AAStringSet"),
        checkmate::checkList(fasta))
    checkmate::assertInt(missed_cleavages, lower = 0)
    checkmate::assertInt(min_aa, lower = 0, upper = max_aa - 1)
    checkmate::assertInt(max_aa, lower = min_aa + 1)
    checkmate::assertList(protOrigin, len = length(fasta), null.ok = TRUE)
    checkmate::assertFlag(verbose)

    if (!is.null(protOrigin)) {
        names(protOrigin) <- names(fasta)
    }
    if (!verbose) {
        pbo <- pbapply::pboptions(type = "none")
        on.exit(pbapply::pboptions(pbo), add = TRUE)
    }
    digested_proteins <- do.call("rbind",
        pbapply::pblapply(names(fasta), FUN = function(x) {

            sequ <- as.character(fasta[[x]])
            y <- .digest2(sequ, missed = missed_cleavages, warn = FALSE, ...)
            ind <- nchar(as.character(y)) >= min_aa &
                nchar(as.character(y)) <= max_aa
            if (sum(ind) > 0){
                if (!is.null(protOrigin)) {
                    data.frame(protein = x, peptide = as.character(y[ind]),
                    protOrigin = protOrigin[[x]])
                } else {
                    data.frame(protein = x, peptide = as.character(y[ind]))
            }
            }
        }))
    return(digested_proteins)
}
