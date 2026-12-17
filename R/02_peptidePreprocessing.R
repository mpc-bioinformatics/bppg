# Functions in this file:
# .foldChange
# aggregateReplicates
# calculatePeptideRatios
# normalizePeptideIntensities


#' Calculate peptide ratios for pairwise comparisons of groups (Y/X).
#'
#' @param D       \strong{data.frame} \cr
#'                The data set.
#' @param X       \strong{character} \cr
#'                The column name of group1.
#' @param Y       \strong{character} \cr
#'                The column name of group2.
#' @param useNA   \strong{logical} \cr
#'                If \code{TRUE}, results 0 and Inf are possible, otherwise
#'                ratio is NA, if value for X or Y is NA
#'
#' @return The fold changes (Y/X).
#' @keywords internal
#'
#' @examples
#' D <- data.frame(s1 = c(1,4), s2 = c(2,5), s3 = c(3,6))
#' X <- "s1"
#' Y <- "s2"
#' bppg:::.foldChange(D,X,Y)

.foldChange <- function(D, X, Y, useNA = FALSE) {
    FC <- D[, Y] / D[, X]

    if (useNA) {
        FC[is.na(D[, Y]) & !is.na(D[, X])] <- 0
        FC[is.na(D[, X]) & !is.na(D[, Y])] <- Inf
    }

    return(FC)
}


#' Aggregate replicates of the same experimental group.
#' 
#' Since this function is part of a bigger workflow where the next step includes
#' the calculations of peptide ratios between groups, this function expects at 
#' least 2 experimental groups.
#'
#' @param D              \strong{SummarizedExperiment} \cr
#'                       SummarizedExperiment Dataset containing peptide
#'                       intensities, e.g. the result of
#'                       [normalizePeptideIntensities].
#' @param group          \strong{character factor} \cr
#'                       The groups per sample for aggregation, if not already
#'                       in SummarizedExperiment::colData(D)$group.
#' @param missing.limit  \strong{numeric} \cr
#'                       The proportion of missing values that is allowed
#'                       (e.g. 0 means no missings allowed).
#' @param method         \strong{character} \cr
#'                       The method of aggregation. Options are
#'                       "mean", "sum" or "median"
#' @param seq_col        \strong{character} \cr
#'                       The column name containaining the peptide sequences
#'                       in the rowData of the SummarizedExperiment.
#'                       Default is "Sequence"
#' @param imp_method     \strong{character} \cr
#'                       Chosen imputation optional approach, current method: 
#'                       "min_2_impute", "colMeanImputation", "missForest", 
#'                       "QRILC", "BPCA"
#'
#' @return \strong{SummarizedExperiment} \cr
#'          A SummarizedExperiment with aggregated intensities ($intensities).
#' @export
#'
#' @examples
#' file <- system.file("extdata", "peptides_filtered.txt", package = "bppg")
#' group <- factor(rep(1:9, each = 3))
#' D <- readMqPeptideTable(path = file, group = group, LFQ = TRUE,
#'     remove_contaminants = FALSE)
#' D_norm <- bppg::normalizePeptideIntensities(D)
#' group <- factor(rep(1:9, each = 3))
#' aggregateReplicates(D_norm, group = group)
#'
#' @importFrom checkmate assertCharacter assertClass assertMatrix assertNames
#' @importFrom checkmate assertFactor assertNumber checkFactor
#' @importFrom SummarizedExperiment assays colData rowData SummarizedExperiment
#' @importFrom robustbase rowMedians

aggregateReplicates <- function(D, 
    group = NULL,
    missing.limit = 0,
    method = "mean",
    seq_col = "Sequence", 
    imp_method = NULL,
    ...) {
    checkmate::assertClass(D, "SummarizedExperiment")
    checkmate::assertNames(names(SummarizedExperiment::assays(D)), 
        must.include = "intensities_norm")
    checkmate::assertMatrix(SummarizedExperiment::assays(D)$intensities_norm,
        all.missing=FALSE)
    checkmate::assert(checkmate::checkFactor(
        SummarizedExperiment::colData(D)$group, min.levels = 2), 
        checkmate::checkFactor(group, min.levels = 2))
    checkmate::assertNumber(missing.limit, lower = 0, upper = 1)
    checkmate::assertCharacter(method, pattern = "mean|sum|median")
    checkmate::assertCharacter(seq_col)
    checkmate::assertCharacter(imp_method, pattern = "min2impute|colMeanImputation|missForest|QRILC|BPCA",
        null.ok = TRUE)

    id <- SummarizedExperiment::rowData(D)[, seq_col]
    intensities <- SummarizedExperiment::assays(D)$intensities_norm

    if (is.null(group)) {
        group <- SummarizedExperiment::colData(D)$group
    }

    # Track missingness and later imputed values
    mask_impute <- vapply(seq_along(levels(group)), function(i) {
        X_tmp <- intensities[, group == levels(group)[i]]
        X_tmp <- as.matrix(X_tmp)

        missingx <- rowMeans(is.na(X_tmp))
        mask_tmp <- c(missingx > missing.limit | missingx == 1)
        return(mask_tmp)
    }, FUN.VALUE = logical(length(id)))

    group_imp <- c("min2impute")
    global_imp <- c("missForest", "QRILC", "BPCA", "colMeanImputation")

    if (!is.null(imp_method) && imp_method %in% global_imp) {
        FUN_imp <- switch(imp_method,
            "colMeanImputation" = .colMeanImputation,
            "missForest" = .missForest,
            "QRILC "= .QRILC,
            "BPCA" = .BPCA
        )

        intensities <- FUN_imp(intensities, ...)
    }

    FUN <- switch(method,
        mean  = rowMeans,
        sum = rowSums,
        median = robustbase::rowMedians)

    res <- vapply(seq_along(levels(group)), function(i, mask_impute) {
        X_tmp <- intensities[, group == levels(group)[i]]
        X_tmp <- as.matrix(X_tmp)

        res_tmp <- FUN(X_tmp, na.rm = TRUE)
        if(is.null(imp_method)){
            res_tmp[mask_impute[, i]] <- NA
        }
        if (!is.null(imp_method) && imp_method %in% group_imp) {
            FUN_imp <- switch(imp_method,
                "min2impute" = .min2impute
            )

            vals_imp <- FUN_imp(X_tmp, intensities, ...) # "aggregated" values
            res_tmp[mask_impute[, i]] <- vals_imp[mask_impute[, i]]
        }

        return(res_tmp)
    }, FUN.VALUE = numeric(length(id)), mask_impute)

    colnames(res) <- levels(group)
    rownames(res) <- id

    if (!is.null(imp_method)) {
        mask_impute <- as.data.frame(mask_impute)
        colnames(mask_impute) <- levels(group)
        rownames(mask_impute) <- id
        all_imputed <- apply(mask_impute, 1, all)
        res <- SummarizedExperiment::SummarizedExperiment(
            assays = list(intensities = as.matrix(res), maskImputation = as.matrix(mask_impute)),
            colData = data.frame(group = colnames(res)),
            rowData = SummarizedExperiment::rowData(D),
            metadata = list(imputed = TRUE))
        res <- res[!all_imputed, ]

    } 
    else {
        res <- SummarizedExperiment::SummarizedExperiment(
            assays = list(intensities = res),
            colData = data.frame(group = colnames(res)),
            rowData = SummarizedExperiment::rowData(D),
            metadata = list(imputed = FALSE))
    }
    return(res)
}

#' Calculation of peptide ratios from aggregated intensities.
#'
#' @param D                  \strong{SummarizedExperiment} \cr
#'                           The result from function [aggregateReplicates()].
#' @param group_levels       \strong{character factor} \cr
#'                           The group information in the sample order. They are
#'                           extracted from D by default
#'
#' @return A SummarizedExperiment with log2 peptide ratios (logRatios).
#' @export
#'
#' @examples
#' file <- system.file("extdata", "peptides_filtered.txt", package = "bppg")
#' group <- factor(rep(1:9, each = 3))
#' D <- readMqPeptideTable(path = file, group = group, LFQ = TRUE,
#'     remove_contaminants = FALSE)
#' D_norm <- bppg::normalizePeptideIntensities(D)
#' dAgg <- aggregateReplicates(D_norm)
#' calculatePeptideRatios(dAgg)
#'
#' @importFrom checkmate assertClass assertMatrix assertVector
#' @importFrom SummarizedExperiment assays colData rowData SummarizedExperiment
#' @importFrom utils combn

calculatePeptideRatios <- function(D, group_levels = NULL) {
    checkmate::assertClass(D, "SummarizedExperiment")
    checkmate::assertMatrix(SummarizedExperiment::assays(
        D)$intensities, all.missing=FALSE)
    checkmate::assert_logical(S4Vectors::metadata(D)$imputed)
    checkmate::assertVector(group_levels, unique = TRUE, 
        min.len = 2, null.ok = TRUE)
    
    aggr_intensities <- SummarizedExperiment::assays(D)$intensities
    # aber nur falls das nicht null ist 

    if (is.null(group_levels)) {
        checkmate::assertVector(SummarizedExperiment::colData(D)$group, min.len = 2)
        group_levels <- SummarizedExperiment::colData(D)$group
    }

    # create pairwise groups for ratio calculation
    groupCombinations <- utils::combn(group_levels, 2)
    peptide_log_ratios <- vapply(seq_len(ncol(groupCombinations)), function(i) {
        log2(.foldChange(D = aggr_intensities, X = groupCombinations[1, i],
             Y = groupCombinations[2, i]))
    }, numeric(nrow(aggr_intensities)))

    # peptide_log_ratios <- data.frame(peptide_log_ratios)
    colnames(peptide_log_ratios) <- paste0("logRatio_", groupCombinations[1, ],
        "_", groupCombinations[2, ])
    rownames(peptide_log_ratios) <- rownames(aggr_intensities)

    if (S4Vectors::metadata(D)$imputed) {
        mask_impute <- SummarizedExperiment::assays(D)$maskImputation

        fakeFCMask <- vapply(seq_len(ncol(groupCombinations)), function(i) {
            mask_impute[, groupCombinations[1, i]] & 
                mask_impute[, groupCombinations[2, i]] 
        }, logical(nrow(aggr_intensities)))
        peptide_log_ratios[fakeFCMask] <- NA # remove ratio of imputed values
        imputedFCs <- vapply(seq_len(ncol(groupCombinations)), function(i) {
            mask_impute[, groupCombinations[1, i]] | 
                mask_impute[, groupCombinations[2, i]] 
        }, logical(nrow(aggr_intensities)))

        res <- SummarizedExperiment::SummarizedExperiment(
            assays = list(logRatios = peptide_log_ratios,
                maskImputation = imputedFCs), 
            colData = data.frame(comparison = colnames(peptide_log_ratios)),
            rowData = SummarizedExperiment::rowData(D),
            metadata = list(imputed = TRUE))
    } else {
        res <- SummarizedExperiment::SummarizedExperiment(
            assays = list(logRatios = peptide_log_ratios), 
            colData = data.frame(comparison = colnames(peptide_log_ratios)),
            rowData = SummarizedExperiment::rowData(D),
            metadata = list(imputed = FALSE))
    }
    return(res)
}





#' Normalization of peptide intensities
#'
#' @inheritParams aggregateReplicates
#' @param method \strong{character} \cr
#'          The method of normalization. Options are "nonorm"
#'          (no normalization), "median", "loess",  "quantile" or "lts"
#'          normalization. Default is "loess"
#' @param lts.quantile \strong{numeric} \cr
#'          The quantile for the lts normalization. Default is 0.8.
#' @param log_base \strong{numeric} \cr
#'          The base for log-transformation. Default is 2.
#' @returns \strong{SummarizedExperiment} \cr
#'          Dataset containing normalized peptide intensities.
#' @export
#'
#' @examples
#' file <- system.file("extdata", "peptides_filtered.txt", package = "bppg")
#' D <- readMqPeptideTable(path = file, LFQ = TRUE, remove_contaminants = FALSE)
#' D_norm <- normalizePeptideIntensities(D, method = "loess")
#'
#' @importFrom SummarizedExperiment assay assays colData rowData 
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom limma normalizeBetweenArrays
#' @importFrom vsn vsn2
#' @importFrom checkmate assertClass assertCharacter assertNumber

normalizePeptideIntensities <- function(D, method = "loess", lts.quantile = 0.8,
    log_base = 2) {
    checkmate::assertClass(D, "SummarizedExperiment")
    checkmate::assertCharacter(method, 
        pattern = "nonorm|median|loess|quantile|lts")
    checkmate::assertNumber(lts.quantile, lower = 0, upper = 1)
    checkmate::assertNumber(log_base, lower = 0)

    DATA <- SummarizedExperiment::assays(D)$intensities
    if (method %in% c("loess", "quantile", "median")) {

        log_DATA <- log(DATA, base = log_base)
        #### choose normalization function
        fun <- limma::normalizeBetweenArrays
        args <- switch(method,
            "loess" = list(object = log_DATA, method = "cyclicloess",
                adaptive.span = TRUE),
            "quantile" = list(object = log_DATA, method = "quantile"),
            "median" = list(object = log_DATA, method = "scale"))

        DATA_norm <- do.call(fun, args)
        DATA_norm <- log_base^DATA_norm # re-transform
    }

    if (method == "lts") {
        # Does not need log-transformation, as it does a glog trans
        # (similar to log2)
        DATA_norm <- vsn::vsn2(as.matrix(DATA), lts.quantile = lts.quantile,
            verbose = FALSE)
        DATA_norm <- DATA_norm@hx
        DATA_norm <- log_base^DATA_norm # re-transform
    }

    if (method == "nonorm") {
        DATA_norm <- DATA
    }
    SummarizedExperiment::assay(D, "intensities_norm") <- DATA_norm
    return(D)
}

