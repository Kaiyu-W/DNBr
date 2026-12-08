#' Process function of each group data
#' 
#' @description the parameters come from inner DNBcompute
#'
#' @param data same to DNBcompute
#' @param assay_name group (one of meta_levels)
#' @param diffgenes same to DNBcompute
#' @param allgenes same to DNBcompute
#' @param high_method same to DNBcompute
#' @param high_cutoff same to DNBcompute
#' @param cutree_method same to DNBcompute
#' @param cutree_cutoff same to DNBcompute
#' @param minModule same to DNBcompute
#' @param maxModule same to DNBcompute
#' @param quiet same to DNBcompute
#' @param fastMode same to DNBcompute
#' @param cluster_fun same to DNBcompute
#' @param cluster_args same to DNBcompute
#' @param size_effect same to DNBcompute
#' @param n_cores inner number of cores used for parallel computation
#' @param avoid_multicore same to DNBcompute
#' @param precomputed_cor use pre-computed full correlation matrix to accelerate multi-process computation
#'   Note: In myprocess, the correlation matrix is always computed for clustering. This parameter determines whether to flatten it into a vector for downstream parallel score computation.
#'    - On Linux/macOS (multicore) or serial mode (n_cores=1): This is effectively always TRUE to leverage shared memory or avoid redundant calculation.
#'    - On Windows/multisession: It respects the user's input to avoid serialization bottlenecks.
#'   Use with caution if memory is limited or input large gene size when using serialization with future::multisession.
#' @param store_cor_mat same to DNBcompute
#'
#'
myprocess <- function(
    data,
    assay_name,
    diffgenes,
    allgenes,
    high_method,
    high_cutoff,
    cutree_method,
    cutree_cutoff,
    minModule,
    maxModule,
    quiet,
    fastMode,
    cluster_fun,
    cluster_args,
    size_effect,
    n_cores = 1,
    avoid_multicore = FALSE,
    precomputed_cor = FALSE,
    store_cor_mat = TRUE
) {
    mycat("\tProcess ...\n", quiet = quiet)
    data0 <- data
    data <- t(data0)

    sd_all <- colSds(data) # apply(data, 2, sd)
    mean_all <- colMeans(data) # apply(data, 2, mean)
    cv_all <- sd_all / mean_all

    # select genes
    if (high_cutoff == -1) {
        hig_gene <- allgenes
    } else {
        if (high_method == 'top_gene') {
            hig_gene <- allgenes[1:high_cutoff]
        } else if (high_method == 'high_cv') {
            hig_num <- ceiling(length(cv_all) * high_cutoff) #cv cutoff
            cv_rank <- sort(cv_all, decreasing = TRUE, na.last = TRUE)[1:hig_num]
            hig_gene <- names(cv_rank)
        }
    }
    if (length(hig_gene) <= 1)
        stop("ERROR number of high gene! Only find one high gene or less!")
    sle_tab <- data[, hig_gene, drop = FALSE]

    # calculate distance (pcc)
    mycat("\tCalculating correlation matrix...\n", quiet = quiet)
    cor_sle <- mycor(sle_tab, method = "pearson")
    # diag(cor_sle) <- 0 # useless
    dist <- as.dist(1 - abs(cor_sle))

    flat_cor_vec <- NULL
    gene_to_idx <- NULL
    if (
        precomputed_cor || (n_cores==1) || !(is_windows_os() || avoid_multicore)
    ) {
        flat_cor_vec <- as.numeric(1 - dist)
        gene_to_idx <- seq(hig_gene)
        names(gene_to_idx) <- hig_gene
        sle_tab <- NULL # free memory for compute_score_eachgroup
    }
    rm(data)
    
    dist[is.na(dist)] <- max(dist, na.rm = TRUE) * 1.01
    
    # clustering
    mycat("\tCluster...\n", quiet = quiet)
    if (is.null(cluster_fun)) {
        mycat("\tCluster method be stats::hclust and cutree\n", quiet = quiet)
        mycat("\tCutree method be ", cutree_method, " with cutoff value ", cutree_cutoff, "\n", sep = "", quiet = quiet)
        clu_sle <- stats::hclust(d = dist)
        if (cutree_method == 'h')
            cut_sle <- stats::cutree(clu_sle, h = cutree_cutoff) # cutoff
        else if (cutree_method == 'k')
            tryCatch(
                cut_sle <- stats::cutree(clu_sle, k = cutree_cutoff),
                error = function(x) stop("Not proper value of k!")
            )
    } else if (is.function(cluster_fun)) {
        mycat("\tCluster method be user's customized function\n", quiet = quiet)
        tryCatch(
            cut_sle <- do.call(what = cluster_fun, args = append(list(d = dist), cluster_args)),
            error = function(x) 
                stop("Unknown error! Please check the cluster_fun with name of first arg that be 'd', or cluster_args format!")
        )
    } else {
        stop("ERROR cluster_fun input!")
    }
    
    # calcute score
    size_up2_1 <- sapply(
        min(cut_sle):max(cut_sle),
        function(x) sum(cut_sle == x)
    ) > 1
    cut_sle_up2_1 <- (min(cut_sle):max(cut_sle))[size_up2_1]
    len_size_up2_1 <- length(cut_sle_up2_1)
    mycat("\tFind total of ", len_size_up2_1, " scores! \n", sep = "", quiet = quiet)

    # if no module fit, return null object
    if (len_size_up2_1 == 0) {
        res_obj <- mynew.DNB_obj(
            data = data0,
            used_gene = hig_gene,
            ntop = 0
        )
        return(res_obj)
    }

    score_mtx <- matrix(
        0, ncol = len_size_up2_1, nrow = 7,
        dimnames = list(
            c("mean_mean", "sd_mean", "cv_mean", "pcc_in", "pcc_out", "score", "bestMODULE"),
            cut_sle_up2_1
        )
    )

    param_list <- list(
        group_all = hig_gene, data = sle_tab, 
        cv_all = cv_all, sd_all = sd_all, mean_all = mean_all, size_effect = size_effect,
        diffgenes = diffgenes, minModule = minModule, maxModule = maxModule,
        flat_cor_vec = flat_cor_vec, gene_to_idx = gene_to_idx, precomputed_cor = precomputed_cor
    )

    mycat("\tCompute all modules' score ...\n", quiet = quiet)
    if (fastMode && n_cores>1) {
        optimal_plan <- if (is_windows_os() || avoid_multicore) {
            if (requireNamespace("future.mirai", quietly = TRUE)) {
                future.mirai::mirai_multisession
            } else {
                # warning("Note: 'future.mirai' is not installed. It is highly recommended for Windows/multisession users to avoid serialization errors with large objects.\nFalling back to future::multisession.")
                future::multisession
            }
        } else {
            future::multicore
        }
        old_plan_inner <- future::plan(optimal_plan, workers = n_cores)
        # on.exit(future::plan(old_plan_inner), add = TRUE)

        score_list <- tryCatch({
            future.apply::future_lapply(
                cut_sle_up2_1, 
                function(i, params) {
                    do.call(
                        compute_score_eachgroup, 
                        c(list(group_in = names(which(cut_sle == i))), params)
                    )
                },
                params = param_list,
                future.packages = c("Matrix", "methods", "DNBr")
            )
        }, error = function(e) {
            stop("Parallel computation failed with error: ", conditionMessage(e), call. = FALSE)
        }, finally = {
            future::plan(old_plan_inner)
        })

        score_mtx_tmp <- do.call(cbind, score_list)
        colnames(score_mtx_tmp) <- colnames(score_mtx)
        rownames(score_mtx_tmp) <- rownames(score_mtx)
        score_mtx <- score_mtx_tmp
    } else {
        param_list$precomputed_cor <- TRUE

        for (count in seq(cut_sle_up2_1)) {
            i <- cut_sle_up2_1[count]
            if (i %% 50 == 0)
                mycat("\t\tNow run ", i, "\n", sep = "", quiet = quiet)

            score_mtx[, count] <- do.call(
                compute_score_eachgroup, 
                c(list(group_in = names(which(cut_sle == i))), param_list)
            )
        }
    }

    # Pre-Filter, to check all the modules
    if (!quiet) {
        mycat("\tFilter Modules by intersected diffgenes ... \n", quiet = quiet)
        fit_n <- 1
        if (len_size_up2_1 > 0) {
            for (mm in seq(cut_sle_up2_1)) {
                MODULE_names <- names(which(cut_sle == cut_sle_up2_1[mm]))
                intersectDiff <- intersect(diffgenes, MODULE_names)
                if (length(intersectDiff) > 0) {
                    mycat("\t\tFind Module_", fit_n, ": ", sep = "", quiet = quiet)
                    mycat("CI->", score_mtx[6, mm], "; ", sep = "", quiet = quiet)
                    mycat("number of gene->", length(MODULE_names), "; ", sep = "", quiet = quiet)
                    mycat("intersested genes->", paste0(intersectDiff, collapse = ","), "\n", sep = "", quiet = quiet)
                    fit_n <- fit_n + 1
                }
            }
        } else {
            mycat("\t\tFind no module!\n", quiet = quiet)
        }
    }

    # generate output
    Module_list <- lapply(
        cut_sle_up2_1,
        function(x)
            names(which(cut_sle == x))
    )

    # rank_tmp <- score_mtx[7, ]
    # rank_order1 <- -rank(score_mtx[6, ]) + length(score_mtx[6, ]) + 1
    # rank_order2 <- max(rank_order1) - rank_order1 + 1
    # rank_order3 <- rank_order2 * rank_tmp
    # rank_order <- -rank(rank_order3) + length(rank_order3) + 1
    rank_order <- rank(-1 * score_mtx[7, ] * score_mtx[6, ], ties.method = 'average')

    # Module_resource <- rep(assay_name, length(rank_order))
    Module_resource <- paste(assay_name, names(rank_order), sep = "_")
    names(Module_list) <- Module_resource

    res_obj <- mynew.DNB_obj(
        data = data0,
        used_gene = hig_gene,
        cor_mat = if (store_cor_mat) cor_sle else NULL,
        MEAN = score_mtx[1, ],
        SD = score_mtx[2, ],
        CV = score_mtx[3, ],
        PCC_IN = score_mtx[4, ],
        PCC_OUT = score_mtx[5, ],
        SCORE = score_mtx[6, ],
        rank = rank_order,
        rank_all = rep(0, length(rank_order)),
        resource = Module_resource,
        MODULEs = mynew_module(
            MODULE = Module_list,
            bestMODULE = as.logical(score_mtx[7, ])
        )
    )
    return(res_obj)
}

#' process function after modules have been defined
#'
#' @description the parameters come from inner DNBcompute
#'
#' @param group_in used gene group
#' @param group_all all gene group
#' @param data selected table
#' @param cv_all all cv values
#' @param sd_all all sd values
#' @param mean_all all mean values
#' @param size_effect same to DNBcompute
#' @param diffgenes same to DNBcompute
#' @param minModule same to DNBcompute
#' @param maxModule same to DNBcompute
#' @param flat_cor_vec pre-computed flattened correlation vector (upper triangle, no diagonal)
#' @param gene_to_idx named integer vector mapping gene names to their indices
#' @param precomputed_cor use pre-compute full correlation matrix for speed (may cost much space and/or time)
#' @param cor_vec named vector of correlation coefficient, when data has only one sample (row)
#'
compute_score_eachgroup <- function(
    group_in,
    group_all,
    data,
    cv_all,
    sd_all,
    mean_all,
    size_effect,
    diffgenes = NULL,
    minModule = NULL,
    maxModule = NULL,
    flat_cor_vec = NULL,
    gene_to_idx = NULL,
    precomputed_cor = FALSE,
    cor_vec = NULL
) {
    group_out <- setdiff(group_all, group_in)
    LenHig <- length(group_all)
    LenMODULE <- length(group_in)

    bestModule <- TRUE
    if (!is.null(diffgenes)) {
        Lendiff <- length(intersect(diffgenes, group_in))
        bestModule <- Lendiff > 0 && LenMODULE > minModule && LenMODULE < maxModule
    }

    n_sample <- if (is.null(data)) -1 else nrow(data)

    if (n_sample %in% 1:2) {
        if (is.null(cor_vec))
            stop("cor_vec is required when data has only one/two sample(s)!")
        if (length(cor_vec) != length(group_all))
            stop("cor_vec should be the same length of group_all!")

        data_tmp <- data[1, , drop = TRUE]
        tab_in <- data_tmp[group_in]
        tab_out <- data_tmp[group_out]
        Mean <- mean(tab_in)
        Sd <- sd(tab_in)
        cv <- if (Mean == 0) NA else Sd / Mean
        pcc_in <- mean(abs(cor_vec[group_in]), na.rm = TRUE)
        pcc_out <- mean(abs(cor_vec[group_out]), na.rm = TRUE)
    } else {
        # calculate pcc
        if (precomputed_cor) {
            if (is.null(flat_cor_vec))
                stop("flat_cor_vec is required when precomputed_cor=TRUE!")
            if (is.null(gene_to_idx))
                stop("gene_to_idx is required when precomputed_cor=TRUE!")

            idx_in <- gene_to_idx[group_in]
            idx_out <- gene_to_idx[group_out]

            if (LenMODULE > 1) {
                pairs_in <- combn(idx_in, 2)
                k_in <- idx2flat(pairs_in[1, ], pairs_in[2, ], LenHig)
                pcc_in <- mean(flat_cor_vec[k_in], na.rm = TRUE)
            } else {
                pcc_in <- 0
            }

            if (length(idx_out) > 0) {
                grid_out <- expand.grid(idx_in, idx_out)
                k_out <- idx2flat(grid_out[, 1], grid_out[, 2], LenHig)
                pcc_out <- mean(flat_cor_vec[k_out], na.rm = TRUE)
            } else {
                pcc_out <- 0
            }
        } else {
            tab_in <- data[, group_in, drop = FALSE]
            tab_out <- data[, group_out, drop = FALSE]

            pcc_in <- mean(abs(as.dist(mycor(tab_in, method = "pearson"))), na.rm = TRUE)
            pcc_out <- mean(abs(mycor(tab_in, tab_out, method = "pearson")), na.rm = TRUE)
        }

        # calculate other parameters
        cv <- mean(cv_all[group_in], na.rm = TRUE)
        Sd <- mean(sd_all[group_in])
        Mean <- mean(mean_all[group_in])
        score <- CI(
            n = ifelse(size_effect, LenMODULE, 1), 
            Sd = Sd, pcc_in = pcc_in, pcc_out = pcc_out
        )
    }
    
    res <- c(Mean, Sd, cv, pcc_in, pcc_out, score, bestModule)
    return(res)
}

#' DNBcomputeSingle for DNB_obj
#'
#' @param object S4:DNB_obj
#' @param module_list a list of module genes
#' @param force_allgene whether to force to use all genes from data, default FALSE (use DNB_obj@used_gene)
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param n_cores number of cores for parallel computation, default 1 (serial)
#' @param avoid_multicore do not use future::multicore
#' @param precomputed_cor Passed to singleDNB to control on-demand correlation computation when cache is missed. 
#'   See singleDNB for details on platform-specific behavior.
#' @param update_cor_mat whether to update the @cor_mat slot with the newly computed correlation matrix 
#'   when the cache is missed, default TRUE. When FALSE, the existing @cor_mat is left unchanged (not cleared).
#'
#' @return DNB_obj
#'
DNBcomputeSingle_DNB_obj <- function(
    object, 
    module_list, 
    force_allgene = FALSE, 
    size_effect = TRUE,
    n_cores = 1,
    avoid_multicore = FALSE,
    precomputed_cor = FALSE,
    update_cor_mat = TRUE
) {
    data <- object@data
    used_gene <- object@used_gene
    cor_mat <- object@cor_mat
    module_geneslist <- module_list$module
    bestMODULE <- module_list$bestMODULE
    Rank <- module_list$rank
    resource <- module_list$resource

    res_list <- singleDNB(
        data = if (force_allgene) data else data[used_gene, , drop = FALSE], 
        module_list = module_geneslist,
        cor_mat = cor_mat,
        size_effect = size_effect,
        n_cores = n_cores,
        avoid_multicore = avoid_multicore,
        precomputed_cor = precomputed_cor
    )
    if (update_cor_mat) {
        new_cor_mat <- res_list$new_cor_mat
        if (!is.null(new_cor_mat)) object@cor_mat <- new_cor_mat
    }

    score_mtx <- res_list$score_mtx
    Rank_all <- rank(-1 * score_mtx[6, ])
    result <- mynew.DNB_res(
        MEAN = score_mtx[1, ],
        SD = score_mtx[2, ],
        CV = score_mtx[3, ],
        PCC_IN = score_mtx[4, ],
        PCC_OUT = score_mtx[5, ],
        SCORE = score_mtx[6, ],
        rank = Rank,
        rank_all = Rank_all,
        resource = resource,
        MODULEs = mynew_module(
            MODULE = as.list(module_geneslist),
            bestMODULE = bestMODULE
        )
    )
    object@result <- result

    return(object)
}

#' Compute data for the modules list, and return score matrix
#'
#' @param data data
#' @param module_list modules list
#' @param cor_mat pre-computed correlation matrix (gene x gene), default NULL
#' @param cor_vec named vector of correlation coefficient, when data has only one sample (col)
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param n_cores number of cores for parallel computation, default 1 (serial)
#' @param avoid_multicore do not use future::multicore
#' @param precomputed_cor compute full correlation matrix if cache is invalid
#'   Note: This function implements the smart parallel strategy:
#'   1. If a valid cor_mat cache exists and matches the gene set, it is used directly.
#'   2. If cache is missing/invalid:
#'      - On Linux/macOS (multicore): It defaults to computing the matrix to accelerate via shared memory.
#'      - On Windows/multisession: It only computes if precomputed_cor is TRUE.
#'
#' @return A list containing:
#'   - score_mtx: the score matrix
#'   - new_cor_mat: the newly computed correlation matrix if updated when precomputed_cor=TRUE, otherwise NULL
#'
singleDNB <- function(
    data, # gene x cell
    module_list, # module_list is a list
    cor_mat = NULL,
    cor_vec = NULL,
    size_effect = TRUE,
    n_cores = 1,
    avoid_multicore = FALSE,
    precomputed_cor = FALSE
) {
    # prepare data
    n_sample <- ncol(data)
    n_gene <- nrow(data)
    all_genes <- rownames(data)
    all_module_genes <- unlist(module_list)
    if (!all(all_module_genes %in% all_genes)) {
        drop_module_genes <- setdiff(all_module_genes, all_genes)
        warning(
            "Cannot find genes: ", 
            paste0(drop_module_genes, collapse = ','), 
            "! Set force_allgene to use all genes, or make sure consistency between genes from modules and data!"
        )
        module_list <- lapply(
            module_list,
            function(x) setdiff(x, drop_module_genes)
        )
    }

    new_cor_mat <- NULL # Initialize return value for updated matrix
    has_valid_cache <- !is.null(cor_mat) && all(all_genes %in% colnames(cor_mat)) # NULL works
    
    if (n_sample > 2) {
        data_tmp <- t(data) # cell x gene
        sd_all <- colSds(data_tmp) # apply(data_tmp, 2, sd)
        mean_all <- colMeans(data_tmp) # apply(data_tmp, 2, mean)
        cv_all <- sd_all / mean_all
        flat_cor_vec <- NULL
        gene_to_idx <- NULL

        cor_full <- NULL
        if (has_valid_cache) {
            cor_full <- cor_mat[all_genes, all_genes]
        } else if (
            !(is_windows_os() || avoid_multicore) || precomputed_cor
        ) {
            new_cor_mat <- cor_full <- mycor(data_tmp, method = "pearson")
        }
        if (!is.null(cor_full)) {
            flat_cor_vec <- abs(as.numeric(as.dist(cor_full)))
            gene_to_idx <- seq(n_gene)
            names(gene_to_idx) <- all_genes

            data_tmp <- NULL # free memory
            rm(cor_full)
        }
    } else {
        if (is.null(cor_vec))
            stop("cor_vec is required when data has only one/two sample(s)!")
        if (length(cor_vec) != n_gene)
            stop("cor_vec should be the same length of singleDNB!")

        data_tmp <- data[, 1, drop = TRUE]
        sd_all <- NULL
        cv_all <- NULL
        mean_all <- NULL
        flat_cor_vec <- NULL
        gene_to_idx <- NULL
    }

    work_func <- function(module_genes, params) {
        do.call(
            compute_score_eachgroup, 
            c(list(group_in = module_genes), params)
        )[1:6]
    }
    param_list <- list(
        group_all = all_genes,
        data = data_tmp,
        cv_all = cv_all,
        sd_all = sd_all,
        mean_all = mean_all,
        diffgenes = NULL,
        minModule = NULL,
        maxModule = NULL,
        size_effect = size_effect,
        flat_cor_vec = flat_cor_vec,
        gene_to_idx = gene_to_idx,
        precomputed_cor = !is.null(flat_cor_vec),
        cor_vec = cor_vec
    )

    if (n_cores > 1 && length(module_list) > 1) {
        optimal_plan <- if (is_windows_os() || avoid_multicore) {
            if (requireNamespace("future.mirai", quietly = TRUE)) {
                future.mirai::mirai_multisession
            } else {
                # warning("Note: 'future.mirai' is not installed. It is highly recommended for Windows/multisession users to avoid serialization errors with large objects.\nFalling back to future::multisession.")
                future::multisession
            }
        } else {
            future::multicore
        }
        old_plan_inner <- future::plan(optimal_plan, workers = n_cores)
        # on.exit(future::plan(old_plan_inner), add = TRUE)

        score_list <- tryCatch({
            future.apply::future_lapply(
                module_list, 
                work_func, 
                params=param_list, 
                future.packages = c("Matrix", "methods", "DNBr")
            )
        }, error = function(e) {
            stop("Parallel computation failed with error: ", conditionMessage(e), call. = FALSE)
        }, finally = {
            future::plan(old_plan_inner)
        })
    } else {
        score_list <- lapply(module_list, work_func, params=param_list)
    }
    
    score_mtx <- do.call(cbind, score_list)
    rownames(score_mtx) <- c("Mean", "Sd", "cv", "pcc_in", "pcc_out", "score")
    colnames(score_mtx) <- names(module_list)

    # Return both results
    return(list(
        score_mtx = score_mtx, 
        new_cor_mat = new_cor_mat
    ))
}

#' Get the max Ranking of exactly group in S3:DNB_output after function DNBfilter
#'
#' @param object S3:DNB_output
#' @param group which sub-group of S3-DNB_output to extract
#' @param ... not use
#'
#' @return numeric value
#' @method getMaxRanking DNB_output
#' @export
#'
getMaxRanking.DNB_output <- function(
    object,
    group,
    ...
) {
    all_group <- names(object)
    if (is.null(group)) {
        stop("group must has value!")
    } else {
        if (!group %in% all_group)
            if (group != "USER_CUSTOMIZED")
                stop("ERROR group input! Should be one of meta_levels or USER_CUSTOMIZED!")
    }

    sum(grepl(paste0("^", group, "_"), object[[1]]@result@resource))
}

#' Get the gene list of exactly module in S3:DNB_output
#'
#' @param object S3:DNB_output
#' @param resource that is, the actual module name
#' @param ... not use
#'
#' @return vector of genes or character()
#' @method getModuleGenes DNB_output
#' @export
#'
getModuleGenes.DNB_output <- function(
    object,
    resource,
    ...
) {
    meta_levels <- names(object)
    for (i in meta_levels) {
        data <- object[[i]]
        genelist <- getModuleGenes(data, resource)

        if (is.null(genelist))
            next
        else
            return(genelist)
    }

    # otherwise
    cat("Cannot find Module in either @result or @pre_result\n", sep = "")
    return(character())
}

#' Get the gene list of exactly module in S4:DNB_obj
#'
#' @param object S4:DNB_obj
#' @param resource that is, the actual module name
#' @param ... not use
#'
#' @return vector of genes or NULL
#' @method getModuleGenes DNB_obj
#' @export
#'
getModuleGenes.DNB_obj <- function(
    object,
    resource,
    ...
) {
    for (xslot in c("result", "pre_result")) {
        data <- slot(object, xslot)
        index <- which(data@resource == resource)
        if (length(index) == 0) {
            next
        } else {
            cat("Find Module in @", xslot, "\n", sep = "")
            genelist <- data@MODULEs@MODULE[[index]]

            return(genelist)
        }
    }

    # otherwise
    NULL
}

#' Get the whole result of slot pre_result or result from S4-DNB_obj and transfer that into a data.frame (matrix)
#'
#' @param object the S3-DNB_output
#' @param group which sub-group of S3-DNB_output to extract
#' @param slot which S4-DNB_obj to extract, pre_result or result
#' @param mess whether to message if slot is pre_result, default TRUE
#' @param ... not use
#'
#' @return data.frame
#' @method resultAllExtract DNB_output
#' @export
#'
resultAllExtract.DNB_output <- function(
    object,
    group,
    slot,
    mess = TRUE,
    ...
) {
    slot <- match.arg(arg = slot, choices = c("pre_result", "result"), several.ok = FALSE)
    if (slot == "pre_result" & mess)
        message("Modules from pre_result may be of a large amount, please use it carefully when printing directly!")

    result <- methods::slot(object[[group]], slot)

    MEAN <- result@MEAN
    SD <- result@SD
    CV <- result@CV
    PCC_IN <- result@PCC_IN
    PCC_OUT <- result@PCC_OUT
    SCORE <- result@SCORE
    rank <- result@rank
    rank_all <- result@rank_all
    resource <- result@resource
    bestMODULE <- result@MODULEs@bestMODULE
    genes <- sapply(result@MODULEs@MODULE, function(x) paste0(x, collapse = ","))

    data.frame(
        rank = rank,
        rank_all = rank_all,
        bestMODULE = bestMODULE,
        SCORE = SCORE,
        genes = genes,
        MEAN = MEAN,
        SD = SD,
        CV = CV,
        PCC_IN = PCC_IN,
        PCC_OUT = PCC_OUT,
        resource = resource
    )
}

#' Extract the score information of @result from object (S3:DNB_output)
#'
#' @param object S3:DNB_output
#' @param ranking the ranking of exactly module, default 1 if NULL
#' @param group which group to select module, default random selected if NULL
#' @param resource the actual module name, ranking & group will be ignored if use
#' @param quiet do not message 
#' @param ... not use
#'
#' @return score data.frame
#' @method ScoreExtract DNB_output
#' @export
#'
ScoreExtract.DNB_output <- function(
    object,
    ranking = NULL,
    group = NULL,
    resource = NULL,
    quiet = FALSE,
    ...
) {
    all_group <- names(object)

    data <- object[[1]]@result
    if (length(data@rank) == 0)
        stop("No module found! Please check or run DNBfilter() !")

    if (is.null(resource)) {
        if (is.null(group)) {
            message("Randomly select group...")
            group <- sample(all_group, 1)
        } else {
            if (!group %in% all_group)
                if (group != "USER_CUSTOMIZED")
                    stop("ERROR group input! Should be one of meta_levels or USER_CUSTOMIZED!")
        }

        max_lenModule <- getMaxRanking(object, group = group)
        if (is.null(ranking)) {
            ranking <- 1
        } else {
            if (ranking < 1 | ranking > max_lenModule)
                stop("ERROR ranking input! Should be between 1 and ", max_lenModule, "!")
        }

        mycat("Use group=", group, " and ranking=", ranking, "\n", sep = "", quiet = quiet)

        index_group <- which(grepl(paste0("^", group, "_"), data@resource))
        index_rank <- which(data@rank == ranking)
        index <- intersect(index_group, index_rank)
        if (length(index) == 0) {
            rank_tmp <- object[[1]]@result@rank
            rank_tmp[data@resource != group] <- NA
            rank_tmp <- rank(-1 * rank_tmp, ties.method = "random")
            index <- which(rank_tmp == ranking)
            if (length(index) == 0)
                stop("Unknown ERROR!")
        }

        resource <- data@resource[index]
        mycat("Find resource=", resource, "\n", sep = "", quiet = quiet)
    } else {
        index <- which(data@resource == resource)
        if (length(index) == 0)
            stop("ERROR resource input! ", resource, " cannot be found in object!")
    }
    
    df_score <- data.frame(
        Names = factor(all_group, levels = all_group),
        SCORE = 0,
        PCC_IN = 0,
        PCC_OUT = 0,
        SD = 0
    )

    for (i in seq(object)) {
        index_tmp <- which(df_score$Names == names(object)[i])
        df_score$SCORE[index_tmp] <- object[[i]]@result@SCORE[index]
        df_score$PCC_IN[index_tmp] <- object[[i]]@result@PCC_IN[index]
        df_score$PCC_OUT[index_tmp] <- object[[i]]@result@PCC_OUT[index]
        df_score$SD[index_tmp] <- object[[i]]@result@SD[index]
    }

    return(df_score)
}

#' Compute the Dynamic Network Biomarkers(DNB) model with customized Modules
#'
#' @param data the gene expression matrix,
#'      which can be a single-cell RNA-seq GEM with at least three group/clusters
#'      or a matrix merging bulk GEMs from at least three different sample
#' @param module_list a customized list of module gene
#' @param meta a data.frame with rownames as cell-id as well as one column of group infomation
#' @param meta_levels the order of meta group, default ordered by decreasing if NULL
#' @param force_allgene not use
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param quiet do not message
#' @param cor_mat_list a named list of pre-computed correlation matrices
#' @param combine_result not use
#' @param ... other params for DNBfilter()
#'
#' @return S3:DNB_output
#' @method DNBcompute_custom default
#' @export
#'
DNBcompute_custom.default <- function(
    data, 
    module_list, 
    meta, 
    meta_levels = NULL,
    force_allgene = NULL,
    size_effect = TRUE,
    quiet = FALSE,
    cor_mat_list = NULL,
    combine_result = NULL,
    ...
) {
    if (!is(data, "Matrix") && !is.matrix(data) && !is.data.frame(data))
        stop("ERROR data input! Should be matrix or data.frame!")
    if (!is.data.frame(meta))
        meta <- as.data.frame(meta) # if meta is a vector with names
    if (!all(colnames(data) %in% rownames(meta)))
        stop("ERROR meta! Please check the rownames of meta df (or names of meta vector) or the colnames of data input!")
    if (ncol(meta) != 1)
        stop("ERROR meta! Meta df only has one column!")

    if (is.null(meta_levels)) {
        meta <- meta[order(meta[, 1], decreasing = TRUE), , drop = FALSE]
        meta_levels <- unique(meta[, 1])
    } else {
        if (!all(meta_levels %in% meta[, 1]))
            stop("ERROR meta_levels! Should be equal to meta!")
        meta_tmp <- meta[1, , drop = FALSE]
        rownames(meta_tmp) <- 'NA'
        for (i in meta_levels) {
            sub <- meta[meta[, 1] == i, , drop = FALSE]
            sub <- sub[order(rownames(sub), decreasing = TRUE), , drop = FALSE]
            meta_tmp <- rbind(meta_tmp, sub)
        }
        meta <- meta_tmp[-1, , drop = FALSE]
    }

    group_vec <- meta[, 1]
    data_list <- lapply(
        meta_levels, 
        function(g) {
            cols <- rownames(meta)[group_vec == g]
            data[, cols, drop = FALSE]
        }
    )
    names(data_list) <- meta_levels

    DNBcompute_custom(
        data = data_list,
        module_list = module_list,
        meta = meta, # unuse
        meta_levels = meta_levels,
        size_effect = size_effect,
        quiet = quiet,
        cor_mat_list = cor_mat_list,
        ...
    )
}

#' Compute the Dynamic Network Biomarkers(DNB) model with customized Modules
#'
#' @param data a named list of gene expression matrices, names equal to meta_levels.
#'      Each element can be a matrix, data.frame, or S4:Matrix (e.g. dgCMatrix).
#' @param module_list a customized list of module gene
#' @param meta not use
#' @param meta_levels the order of meta group, default is names(data)
#' @param force_allgene not use
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param quiet do not message
#' @param cor_mat_list a named list of pre-computed correlation matrices
#' @param combine_result not use
#' @param ... other options for function DNBfilter()
#'
#' @return S3:DNB_output
#' @method DNBcompute_custom list
#' @export
#'
DNBcompute_custom.list <- function(
    data,
    module_list,
    meta = NULL,
    meta_levels = names(data),
    force_allgene = TRUE,
    size_effect = TRUE,
    quiet = FALSE,
    cor_mat_list = NULL,
    combine_result = NULL,
    ...
) {
    if (!is.list(data))
        stop("ERROR data input! Should be a named list of matrices!")
    if (is.null(names(data)))
        stop("ERROR data input! List must be named by meta_levels!")
    if (!all(meta_levels %in% names(data)))
        stop("ERROR meta_levels! Should be a subset of names(data)!")
    if (!is.list(module_list))
        stop("ERROR module_list! Please input a list!")
    all_genes <- unique(unlist(lapply(data, rownames)))
    if (!all(unique(unlist(module_list)) %in% all_genes))
        stop("ERROR module_list! Some genes not found in data rownames!")

    if (is.null(cor_mat_list)) {
        cor_mat_list <- vector("list", length(meta_levels))
        names(cor_mat_list) <- meta_levels
    } else {
        if (!is.list(cor_mat_list))
            stop("ERROR cor_mat_list! Should be a list!")
        if (!all(meta_levels %in% names(cor_mat_list)))
            stop("ERROR cor_mat_list! Names should cover meta_levels!")
    }

    module_len <- length(module_list)
    if (module_len == 0)
        stop("ERROR module_list! No elements!")

    if (is.null(names(module_list))) {
        module_resource <- paste('USER_CUSTOMIZED', seq(module_len), sep = "_")
        message("The resource is named with prefix 'USER_CUSTOMIZED', so use group = 'USER_CUSTOMIZED' when DNBplot")
    } else {
        module_resource <- names(module_list)
    }

    DNB_output <- list()
    for (i in meta_levels) {
        data_tmp <- data[[i]]
        if (is.null(data_tmp) || ncol(data_tmp) == 0) {
            warning("Group ", i, " has no samples, skipped.")
            next
        }
        # data_tmp <- data.frame(data_tmp, check.names = FALSE)

        DNB_output[[i]] <- mynew_dnb(
            data = data_tmp,
            used_gene = rownames(data_tmp), # all genes
            cor_mat = cor_mat_list[[i]],
            pre_result = mynew.DNB_res(ntop = module_len),
            result = mynew.DNB_res(ntop = module_len)
        )
        DNB_output[[i]]@pre_result@resource <- module_resource
        DNB_output[[i]]@pre_result@rank <- seq(module_list)
        DNB_output[[i]]@pre_result@MODULEs@MODULE <- module_list
        DNB_output[[i]]@pre_result@MODULEs@bestMODULE <- rep(TRUE, module_len)
    }
    DNB_output <- mynew.DNB_output(group = names(DNB_output), list_obj = DNB_output)
    DNB_output <- DNBfilter(DNB_output, ntop = module_len, size_effect = size_effect, quiet = quiet, ...)
    
    return(DNB_output)
}

#' Compute the Dynamic Network Biomarkers(DNB) model with customized Modules
#'
#' @param data existing S3:DNB_output object
#' @param module_list a customized list of module gene
#' @param meta not use
#' @param meta_levels not use
#' @param force_allgene whether to force to use all genes from data, default TRUE
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param quiet do not message
#' @param cor_mat_list not use (automatically extracted from input DNB_output)
#' @param combine_result combine the new result with existed @result, default TRUE
#' @param ... other params
#'
#' @return S3:DNB_output
#' @method DNBcompute_custom DNB_output
#' @export
#'
DNBcompute_custom.DNB_output <- function(
    data,
    module_list,
    meta = NULL,
    meta_levels = NULL,
    force_allgene = TRUE,
    size_effect = TRUE,
    quiet = FALSE,
    cor_mat_list = NULL,
    combine_result = TRUE,
    ...
) {
    object <- data

    # get meta levels
    meta_levels <- names(object)

    # get data matrix and meta
    data_list <- if (force_allgene) 
        lapply(object, function(x) x@data)
    else
        lapply(object, function(x) x@data[x@used_gene, , drop = FALSE])

    names(data_list) <- meta_levels

    # get cor_mat
    cor_mat_list <- lapply(object, function(x) x@cor_mat)
    names(cor_mat_list) <- meta_levels

    # compute DNB
    object_new <- DNBcompute_custom(
        data = data_list, 
        module_list = module_list, 
        meta = meta, # unuse
        meta_levels = meta_levels,
        # force_allgene = force_allgene,
        # combine_result = combine_result,
        size_effect = size_effect,
        quiet = quiet,
        cor_mat_list = cor_mat_list,
        ...
    )
    rm(data_list)

    if (combine_result) {
        # combine the new object into the old one
        for (group in names(object_new)) {
            object_new[[group]]@result <- combine_slot(
                x = object[[group]]@result, 
                y = object_new[[group]]@result
            )
        }
    }
    
    # return merged DNB_output
    return(object_new)
}

#' @title combine_slot
#'
#' @description Combine different slots together from same data for S4 object
#'
#' @param x slot 1
#' @param y slot 2
#'
#' @return S4:combined_slot
#'
combine_slot <- function(x, y) {
    slot_names <- slotNames(x)
    slot_names2 <- slotNames(y)
    if (!all(slot_names == slot_names2))
        stop("ERROR slot input!")

    for (i in slot_names) {
        slot1 <- slot(x, i)
        slot2 <- slot(y, i)

        slot12 <- if (isS4(slot1))
            combine_slot(slot1, slot2)
        else
            slot12 <- c(slot1, slot2)

        slot(x, i) <- slot12
    }

    return(x)
}

#' Clear the precomputed correlation matrix
#'
#' @param object existing S4:DNB_obj object
#' @return S4:DNB_obj
#' @method ClearCorMat DNB_obj
#' @export
#'
ClearCorMat.DNB_obj <- function(object) {
    object@cor_mat <- NULL

    return(object)
}

#' Clear the precomputed correlation matrix
#'
#' @param object existing S3:DNB_output object
#' @return S3:DNB_output
#' @method ClearCorMat DNB_output
#' @export
#'
ClearCorMat.DNB_output <- function(object) {
    object[] <- lapply(object, ClearCorMat)

    return(object)
}

#' Compute and store the full correlation matrix for caching.
#'
#' @param object existing S4:DNB_obj object
#' @param method "pearson" (default) or "spearman"
#' @param quiet suppress progress messages, default FALSE
#' @param n_cores not use
#' @param avoid_multicore not use
#'
#' @return S4:DNB_obj
#' @method ComputeCorMat DNB_obj
#' @export
#'
ComputeCorMat.DNB_obj <- function(
    object, 
    method = c("pearson", "spearman"),
    quiet = FALSE,
    n_cores = NULL,
    avoid_multicore = NULL
) {
    method <- match.arg(method)
    if (is.null(object@data)) stop("DNB_obj@data has no data!")
    if (!is.null(object@cor_mat)) mycat("DNB_obj@cor_mat already existed! Result will replace it later.\n", quiet = quiet)

    object@cor_mat <- mycor(
        t(object@data), 
        method = method
    )
    
    return(object)
}

#' Compute and store the full correlation matrix for caching.
#'
#' @param object existing S3:DNB_output object
#' @param method "pearson" (default) or "spearman"
#' @param quiet suppress progress messages, default FALSE
#' @param n_cores number of cores for parallel computation, default 1 (serial)
#' @param avoid_multicore do not use future::multicore, default FALSE
#'
#' @return S3:DNB_output
#' @method ComputeCorMat DNB_output
#' @export
#'
ComputeCorMat.DNB_output <- function(
    object,
    method = c("pearson", "spearman"),
    quiet = FALSE,
    n_cores = 1,
    avoid_multicore = FALSE
) {
    method <- match.arg(method)
    group  <- names(object)
    if (!is_integer(n_cores))
        stop("ERROR n_cores! Should be an integer!")
    if (n_cores < 1) {
        n_cores <- max(1, min(parallel::detectCores() - 1, length(object)))
    }

    if (n_cores == 1 || length(object) <= 1) {
        object[] <- lapply(
            seq(object),
            function(i) {
                mycat("Processing group: ", group[i], "\n", sep = "", quiet = quiet)
                ComputeCorMat(object[[i]], method = method, quiet = quiet)
            }
        )
    } else {
        optimal_plan <- if (is_windows_os() || avoid_multicore) {
            if (requireNamespace("future.mirai", quietly = TRUE)) {
                future.mirai::mirai_multisession
            } else {
                future::multisession
            }
        } else {
            future::multicore
        }
        old_plan_inner <- future::plan(optimal_plan, workers = n_cores)

        object[] <- tryCatch({
            future.apply::future_lapply(
                seq(object),
                function(i, object, method, quiet) {
                    ComputeCorMat(object[[i]], method = method, quiet = TRUE)
                },
                object = object,
                method = method,
                quiet = quiet,
                future.packages = c("Matrix", "methods", "DNBr")
            )
        }, error = function(e) {
            stop("Parallel computation failed with error: ", conditionMessage(e), call. = FALSE)
        }, finally = {
            future::plan(old_plan_inner)
        })
    }

    return(object)
}