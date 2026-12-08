#' Support for dgCMatrix sparse matrices
#' @import Matrix
"_PACKAGE"

#' @title DNBcompute
#'
#' @description Compute the Dynamic Network Biomarkers(DNB) model
#'
#' @details return a S3 object includes several S4 objects
#' @details (optional) write score results into DNB_score_matrix.txt
#'
#' @param data the gene expression matrix,
#'   which can be a single-cell RNA-seq GEM with at least three group/clusters
#'   or a matrix merging bulk GEMs from at least three different sample
#' @param meta a data.frame with rownames as cell-id as well as one column of group infomation
#' @param diffgenes which genes we're interested in, or no special ones (all, default)
#' @param allgenes the whole genes that ordered in advance by expression, or the rownames of GEM (default)
#' @param meta_levels the order of meta group, default ordered by decreasing if NULL
#' @param high_method the method to select genes for the first step, by either high_cv (default) or top_gene
#' @param high_cutoff the cutoff value corresponding to the high_method,
#' 
#'   with the range between 0 - 1(all) for high_cv and 1 - #allgenes(all) for top_gene
#'
#'   or not to select highly variable genes but use all genes when -1
#' @param cutree_method the method to select numbers of tree (module) from hclust, 
#' 
#'   by either h (height, default) or k (number K)
#' @param cutree_cutoff the cutoff value corresponding to the cutree_method,
#' 
#'   with the range between 0-1 for h and a number greater than 0 for k
#' @param minModule the min number of genes of the module meeting requirements
#' @param maxModule the max number of genes of the module meeting requirements
#' @param quiet do not print output of process during calculation (against verbose), default FALSE
#' @param fastMode avoid using for-loop, rathan future-apply function, default FALSE; if TRUE, quiet will be set as TRUE
#'   
#'   Note: fastMode is designed to accelerate group-level computation via parallel processing. 
#' 
#'   However, if your system supports multi-threaded BLAS (e.g., OpenBLAS or MKL), 
#' 
#'   you may achieve significant speedup without fastMode by leveraging underlying linear algebra parallelism. 
#' 
#'   In such cases, it is recommended to set n_cores equal to the number of groups (with inner cores = 1) 
#' 
#'   to avoid nested concurrency issues and potential bugs associated with multi-process environments.
#' @param n_cores number of cores used for nested-parallel computation, default 1 (-1 means all available cores minus 1)
#' 
#'   For optimal performance with multi-threaded BLAS, it is recommended to set this equal to the number of groups 
#' 
#'   (effectively disabling nested parallelism) while keeping precomputed_cor = TRUE.
#' @param avoid_multicore use future::multisession but not future::multicore in inner parallel computation, 
#' 
#'   default FALSE (use future::multicore for Unix-like OS). 
#' 
#'   This may works with balances between stability (multisession) and memory&speed (multicore).
#' @param only_inner_parallel use serial computation rather than outer parallel and all cores for inner parallel, default FALSE
#' @param writefile write results of each group into DNB_Module_information_xx.txt with tab delimiter, default FALSE
#' @param cluster_fun customized function that user design for clustering to find module, 
#' 
#'   default NULL (hierarchical by stats::hclust(d, method = "complete", members = NULL))
#' 
#'   This function should do function of clustering (e.g hclust + cutree), 
#' 
#'   with input that first arg "d" = distance matrix and output "named int vector". 
#' 
#'   If assigned, cutree_method and cutree_cutoff would be ignored
#' @param cluster_args a list of extra arguments to the cluster_fun call
#'   The names attribute of args gives the argument names. (same to base::do.call(args))
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param precomputed_cor use pre-compute full correlation matrix for speed (may cost much space when fastMode=TRUE), default TRUE
#' 
#'   Note: This parameter behaves differently across platforms:
#' 
#'   - On Linux/macOS (using multicore): Pre-computation is enabled by default internally 
#' 
#'     because forked processes share memory efficiently. 
#' 
#'     Setting this to TRUE has no additional effect unless you want to explicitly ensure caching. 
#' 
#'     To disable it, set avoid_multicore = TRUE.
#' 
#'   - On Windows (or when avoid_multicore = TRUE): This parameter controls whether to 
#' 
#'     compute and serialize the large correlation matrix. Use with caution on large datasets 
#' 
#'     due to memory overhead or serialization failures (e.g., "long vectors not supported"). 
#' 
#'     We recommend installing future.mirai for better stability if you enable this on Windows.
#'
#' @param store_cor_mat whether to store the correlation matrix into @cor_mat slot, default TRUE
#' 
#'   Note: If TRUE, the correlation matrix for highly variable genes is stored in the @cor_mat slot
#' 
#'   for potential reuse in DNBfilter(). However, if RAM is insufficient when many genes (e.g. 36000+)
#' 
#'   are provided, @cor_mat may consume a large amount of memory (about 9.7 GiB). In this case, it is 
#' 
#'   recommended to set store_cor_mat = FALSE (which sets @cor_mat to NULL instead of storing the computed matrix) 
#' 
#'   and fastMode = FALSE (to run each meta group serially, so only one large matrix exists at a time).
#' 
#'   If fastMode = TRUE, several matrices are computed simultaneously, which multiplies memory usage 
#' 
#'   even when store_cor_mat = FALSE.
#'
#' @return S3:DNB_output
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples a
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
#' @export
#'
DNBcompute <- function(
    data,
    meta,
    diffgenes = NULL,
    allgenes = NULL,
    meta_levels = NULL,
    high_method = c('high_cv', 'top_gene'),
    high_cutoff = 0.6,
    cutree_method = c('h', 'k'),
    cutree_cutoff = 0.98,
    minModule = 7,
    maxModule = 60,
    quiet = FALSE,
    fastMode = FALSE,
    n_cores = 1,
    avoid_multicore = FALSE,
    only_inner_parallel = FALSE,
    writefile = FALSE,
    cluster_fun = NULL,
    cluster_args = NULL,
    size_effect = TRUE,
    precomputed_cor = TRUE,
    store_cor_mat = TRUE
) {
    # step1. parameters config
    high_method <- match.arg(high_method)
    cutree_method <- match.arg(cutree_method)

    if (!is_integer(n_cores))
        stop("ERROR n_cores! Should be an integer!")
    if (!is_integer(minModule, positive=TRUE))
        stop("ERROR minModule! Should be a positive integer!")
    if (!is_integer(maxModule, positive=TRUE))
        stop("ERROR maxModule! Should be a positive integer!")
    if ((n_cores!=1) && !fastMode) {
        warning("Parallel processing (n_cores > 1) requires fastMode = TRUE. Forcing n_cores = 1.")
        n_cores <- 1
    }
    
    if (!is(data, "Matrix") && !is.matrix(data) && !is.data.frame(data))
        stop("ERROR data input! Should be matrix or data.frame!")
    if (is.null(allgenes))
        allgenes <- rownames(data)
    if (is.null(diffgenes)) {
        diffgenes <- allgenes
    } else {
        if (!all(diffgenes %in% allgenes))
            stop("ERROR genes! Please check the allgenes or diffgenes input!")
    }
    if (!is.data.frame(meta))
        meta <- as.data.frame(meta) # if meta is a vector with names
    if (!all(colnames(data) %in% rownames(meta)))
        stop("ERROR meta! Please check the rownames of meta df (or names of meta vector) or the colnames of data input!")
    if (ncol(meta) != 1)
        stop("ERROR meta! Meta df only has one column!")
    if (!is.null(meta_levels)) {
        if (!all(meta_levels %in% meta[, 1]))
            stop("ERROR meta_levels! Should be equal to meta!")
    }

    if (high_cutoff == -1) {
        message("Use all genes when high_cutoff is -1!")
    } else {
        if (high_method == "high_cv") {
            if (high_cutoff > 1 || high_cutoff <= 0)
                stop("ERROR high_cutoff! Should be between 0 and 1 when high_method is high_cv! Support for -1 to use all genes!")
        } else {
            if (high_cutoff < 1 || high_cutoff > length(allgenes))
                stop("ERROR high_cutoff! Should be between less than length of allgenes when high_method is top_gene! Support for -1 to use all genes!")
        }
    }
    
    if (cutree_method == "h") {
        if (cutree_cutoff > 1 || cutree_cutoff <= 0)
            stop("ERROR cutree_cutoff! Should be between 0 and 1 when cutree_method is h!")
    } else {
        message("Select tree by k! Carefully choose a proper value, or error may occur later.")
        if (cutree_cutoff < 1)
            stop("ERROR cutree_cutoff! Should be between greater than 1 when cutree_method is k!")
    }

    # check customized clustering function
    if (is.null(cluster_fun)) {
        message("Modules will be computed by hierarchical clustering!")
    } else {
        if (is.function(cluster_fun)) {
            message("Modules will be computed by user customize function!")
            if (!is.null(cluster_args) && !is.list(cluster_args))
                stop("ERROR cluster_args! Should be a list or NULL!")
        } else {
            stop("ERROR cluster_fun! Should be function object!")
        }
    }

    if (is.null(meta_levels)) {
        meta <- meta[order(meta[, 1], decreasing = T), , drop = F]
        group <- unique(meta[, 1])
    } else {
        meta_tmp <- meta[1, , drop = F]
        rownames(meta_tmp) <- 'NA'
        for (i in meta_levels) {
            meta_tmp_tmp <- meta[meta[, 1] == i, , drop = F]
            meta_tmp_tmp <- meta_tmp_tmp[order(rownames(meta_tmp_tmp), decreasing = T), , drop = F]
            meta_tmp <- rbind(meta_tmp, meta_tmp_tmp)
        }
        meta <- meta_tmp[-1, , drop = F]
        group <- meta_levels
    }
    data <- data[, rownames(meta), drop = F]

    # step2. process computation in order of meta
    # check workers
    if (fastMode) {
        if (n_cores < 1) {
            total_cores <- parallel::detectCores() - 1
            n_cores <- min(total_cores, length(group))
            
            if (n_cores < 1) {
                n_cores <- 1
                inner_workers <- 1
                fastMode <- FALSE
                message("Reverting to serial mode (fastMode = FALSE) because only 1 core detected!")
            } else {
                if (only_inner_parallel) {
                    inner_workers <- total_cores
                    message("Serial computation with each ", inner_workers, " inner workers!")
                } else {
                    inner_workers <- max(1, total_cores %/% length(group))
                    message("Set ", n_cores, " cores for parallel computation with each ", inner_workers, " inner workers!")
                }
            }
        } else {
            total_cores <- as.integer(n_cores)
            n_cores <- min(total_cores, length(group))

            if (only_inner_parallel) {
                inner_workers <- total_cores
                message("Serial computation with each ", inner_workers, " inner workers!")
            } else {
                inner_workers <- max(1, total_cores %/% length(group))
                message("Set ", n_cores, " cores for parallel computation with each ", inner_workers, " inner workers!")
            }
            
        }
    } else {
        n_cores <- 1
        inner_workers <- 1
    }
    if (n_cores == 1) fastMode <- FALSE
    if (fastMode && !quiet) {
        message("quiet will be set as TRUE if fastMode set as TRUE!")
        quiet <- TRUE
    }

    work_func <- function(task, params, quiet_) {
        mycat('Now run ', task$name, '\n', sep = '', quiet = quiet_)
        cse <- do.call(
            myprocess, 
            c(list(data = task$data, assay_name = task$name), params)
        )
        mycat(task$name, ' ends up successfully!\n', sep = '', quiet = quiet_)
        return(cse)
    }
    task_data_list <- lapply(group, function(g) {
        list(
            data = data[, rownames(meta)[meta[, 1] == g], drop = FALSE],
            name = g
        )
    })
    param_list <- list(
        diffgenes = diffgenes, allgenes = allgenes,
        high_method = high_method, high_cutoff = high_cutoff,
        cutree_method = cutree_method, cutree_cutoff = cutree_cutoff,
        minModule = minModule, maxModule = maxModule, 
        avoid_multicore = avoid_multicore, n_cores = inner_workers,
        cluster_fun = cluster_fun, cluster_args = cluster_args, 
        size_effect = size_effect, 
        precomputed_cor = ifelse(is_windows_os() || avoid_multicore, precomputed_cor, TRUE), # precomputed_cor only works on Windows/multisession, while it shoule be always TRUE when forks on Unix-like OS
        store_cor_mat = store_cor_mat,
        quiet = quiet
    )

    if (fastMode && !only_inner_parallel) {
        optimal_plan <- if (is_windows_os() || avoid_multicore) {
            if (requireNamespace("future.mirai", quietly = TRUE)) {
                future.mirai::mirai_multisession
            } else {
                warning("Note: 'future.mirai' is not installed. It is highly recommended for Windows/multisession users to avoid serialization errors with large objects.\nFalling back to future::multisession.")
                future::multisession
            }
        } else {
            future::multicore
        }
        old_plan <- future::plan(optimal_plan, workers = n_cores)
        # on.exit(future::plan(old_plan), add = TRUE)

        DNB_output_list <- tryCatch({
            future.apply::future_lapply(
                task_data_list, 
                work_func,
                params = c(param_list, fastMode = inner_workers>1),
                quiet_ = TRUE,
                future.packages = c("Matrix", "methods", "DNBr")
            )
        }, error = function(e) {
            stop("Parallel computation failed with error: ", conditionMessage(e), call. = FALSE)
        }, finally = {
            future::plan(old_plan)
        })
    } else {
        DNB_output_list <- lapply(
            task_data_list, 
            work_func,
            params = c(param_list, fastMode = fastMode && only_inner_parallel),
            quiet_ = quiet
        )
    }

    DNB_output <- mynew.DNB_output(group = group, list_obj = DNB_output_list)

    # step3. write output into files
    if (writefile)
        lapply(
            names(DNB_output),
            function(x) {
                file_names <- paste0("DNB_Module_information_", x, ".txt")
                DNB_output_mtx <- resultAllExtract(DNB_output, group = x, slot = "pre_result", mess = FALSE)
                mycat("Now write output of ", x, " into ", file_names, "\n", sep = "", quiet=quiet)
                write.table(DNB_output_mtx, file = file_names, quote = F, sep = "\t")
            }
        )

    # step4. return result Object
    mycat("DNB model has been computed over!\n", quiet=quiet)
    return(DNB_output)
}

#' @title DNBfilter
#'
#' @description Filter DNB model by selecting the most N modules from each group with max score,
#' @description and apply these modules to all group to recompute DNB model
#'
#' @param DNB_output S3:DNB_output, from output of DNBcompute
#' @param ntop the numbers of modules to filter
#' @param force_allgene whether to force to use all genes from data, default FALSE (use the gene sets from output of DNBcompute)
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param fastMode avoid using for loop, rather future-apply function, default FALSE
#' 
#'   Note: Since the updated @cor_mat slot enables accelerated correlation retrieval, 
#' 
#'   setting fastMode is no longer strictly necessary for performance gains in many cases,
#' 
#'   especially if cache hits occur.
#' @param n_cores number of cores used for nested-parallel computation, default 1 (-1 means all available cores minus 1)
#' 
#'   For optimal performance with multi-threaded BLAS, it is recommended to set this equal to the number of groups 
#' 
#'   (effectively disabling nested parallelism) while keeping precomputed_cor = TRUE.
#' @param avoid_multicore do not use future::multicore, default FALSE
#' @param only_inner_parallel use serial computation rather than outer parallel and all cores for inner parallel, default FALSE
#' @param precomputed_cor attempt to compute full correlation matrix if cache is missed, default TRUE
#' 
#'   Note: DNBfilter first checks if the input object's @cor_mat matches the required gene set.
#' 
#'   - If cache hits: It uses the cached matrix directly, bypassing this parameter.
#' 
#'   - If cache misses (e.g., force_allgene = TRUE): It follows the platform-specific logic:
#' 
#'     * On Linux/macOS (multicore): Defaults to computing the matrix for speed.
#' 
#'     * On Windows/multisession: Only computes if this parameter is TRUE.
#' 
#'   If a new matrix is computed, whether it is written back to the @cor_mat slot is controlled by update_cor_mat.
#' 
#'   Furthermore, you can manage the cache manually using ComputeCorMat() and ClearCorMat() to optimize memory usage.
#' @param update_cor_mat update the @cor_mat with the newly computed correlation matrix when the cache is missed, default TRUE
#' 
#'   Note: Set to FALSE to keep the existing @cor_mat unchanged (it is not cleared) and reduce memory usage, 
#' 
#'   especially together with `fastMode = FALSE`. This is the counterpart of `store_cor_mat` in `DNBcompute()`.
#' @param quiet do not message
#'
#' @return S3:DNB_output
#' @export
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples b <- DNBfilter(a, ntop = 5)
#' @examples b
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
DNBfilter <- function(
    DNB_output,
    ntop,
    force_allgene = FALSE,
    size_effect = TRUE,
    fastMode = FALSE,
    n_cores = 1,
    avoid_multicore = FALSE,
    only_inner_parallel = FALSE,
    precomputed_cor = TRUE,
    update_cor_mat = TRUE,
    quiet = FALSE
) {
    if (!is(DNB_output, "DNB_output"))
        stop("ERROR input! Should be S3-DNB_output!")
    if (!is.numeric(ntop) || !is.finite(ntop))
        stop("ERROR ntop! Should be a finite number!")
    if (!is_integer(n_cores))
        stop("ERROR n_cores! Should be an integer!")
    if ((n_cores!=1) && !fastMode) {
        warning("Parallel processing (n_cores > 1) requires fastMode = TRUE. Forcing n_cores = 1.")
        n_cores <- 1
    }

    group <- names(DNB_output)
    if (fastMode) {
        if (n_cores < 1) {
            total_cores <- parallel::detectCores() - 1
            n_cores <- min(total_cores, length(group))
            
            if (n_cores < 1) {
                n_cores <- 1
                inner_workers <- 1
                fastMode <- FALSE
                message("Reverting to serial mode (fastMode = FALSE) because only 1 core detected!")
            } else {
                if (only_inner_parallel) {
                    inner_workers <- total_cores
                    message("Serial computation with each ", inner_workers, " inner workers!")
                } else {
                    inner_workers <- max(1, total_cores %/% length(group))
                    message("Set ", n_cores, " cores for parallel computation with each ", inner_workers, " inner workers!")
                }
            }
        } else {
            total_cores <- as.integer(n_cores)
            n_cores <- min(total_cores, length(group))

            if (only_inner_parallel) {
                inner_workers <- total_cores
                message("Serial computation with each ", inner_workers, " inner workers!")
            } else {
                inner_workers <- max(1, total_cores %/% length(group))
                message("Set ", n_cores, " cores for parallel computation with each ", inner_workers, " inner workers!")
            }
            
        }
    } else {
        n_cores <- 1
        inner_workers <- 1
    }
    if (n_cores == 1) fastMode <- FALSE

    module_list_tmp <- lapply(
        DNB_output,
        function(x) {
            data <- x@pre_result
            rank_tmp <- data@rank
            index <- which(rank_tmp <= ntop)
            if (length(index) == 0) {
                NULL
            } else {
                rank_tmp <- rank_tmp[index]
                resource_tmp <- data@resource[index]
                module_tmp <- data@MODULEs@MODULE[index]
                best_tmp <- data@MODULEs@bestMODULE[index]
                names(module_tmp) <- resource_tmp
                list(
                    module = module_tmp,
                    bestMODULE = best_tmp,
                    rank = rank_tmp,
                    resource = resource_tmp
                )
            }
        }
    )

    # check filtered Modules
    tmp_Modules <- unique(unlist(lapply(module_list_tmp, function(x) if(is.null(x)) NULL else x$resource)))
    N_Module <- sum(sapply(tmp_Modules, function(x) !is.null(x)))
    if (N_Module == 0) {
        message("No Module can fit the conditions at all!")
        message("Please re-run the last step 'DNBcompute' after changing the args, such like minModule/maxModule.")
        return(DNB_output)
    } else {
        mycat("Find", N_Module, "Module(s) in total!\n", sep = " ", quiet = quiet)
    }

    # create module_list
    module_list <- list()
    length(module_list) <- 4
    names(module_list) <- c("module", "bestMODULE", "rank", "resource")
    for (i in seq(module_list_tmp)) {
        if (!is.null(module_list_tmp[[i]])) {
            module_list[['module']] <- append(module_list[['module']], module_list_tmp[[i]]$module)
            module_list[['bestMODULE']] <- append(module_list[['bestMODULE']], module_list_tmp[[i]]$bestMODULE)
            module_list[['rank']] <- append(module_list[['rank']], module_list_tmp[[i]]$rank)
            module_list[['resource']] <- append(module_list[['resource']], module_list_tmp[[i]]$resource)
        }
    }

    # de-duplicate module_list, by the unique tag: resource
    unique_index <- !duplicated(module_list[['resource']])
    for (i in seq(module_list))
        module_list[[i]] <- module_list[[i]][unique_index]
    
    # worker
    task_data_list <- lapply(group, function(g) {
        list(
            obj = DNB_output[[g]],
            name = g
        )
    })
    param_list <- list(
        module_list = module_list,
        force_allgene = force_allgene,
        size_effect = size_effect,
        n_cores = inner_workers,
        avoid_multicore = avoid_multicore,
        precomputed_cor = precomputed_cor,
        update_cor_mat = update_cor_mat
    )
    work_func <- function(task, params, quiet_) {
        mycat('Now run ', task$name, '\n', sep = '', quiet = quiet_)
        res <- do.call(
            DNBcomputeSingle, 
            c(list(object = task$obj), params)
        )
        mycat(task$name, ' ends up successfully!\n', sep = '', quiet = quiet_)
        return(res)
    }

    if (fastMode && !only_inner_parallel) {
        optimal_plan <- if (is_windows_os() || avoid_multicore) {
            if (requireNamespace("future.mirai", quietly = TRUE)) {
                future.mirai::mirai_multisession
            } else {
                warning("Note: 'future.mirai' is not installed. It is highly recommended for Windows/multisession users to avoid serialization errors with large objects.\nFalling back to future::multisession.")
                future::multisession
            }
        } else {
            future::multicore
        }
        old_plan <- future::plan(optimal_plan, workers = n_cores)
        # on.exit(future::plan(old_plan), add = TRUE)
        
        DNB_output_new <- tryCatch({
            future.apply::future_lapply(
                task_data_list, 
                work_func,
                params = param_list,
                quiet_ = TRUE,
                future.packages = c("Matrix", "methods", "DNBr")
            )
        }, error = function(e) {
            stop("Parallel computation failed with error: ", conditionMessage(e), call. = FALSE)
        }, finally = {
            future::plan(old_plan)
        })
    } else {
        DNB_output_new <- lapply(
            task_data_list, 
            work_func,
            params = param_list,
            quiet_ = quiet
        )
    }
    
    DNB_output_new <- mynew.DNB_output(
        group = group,
        list_obj = DNB_output_new
    )

    return(DNB_output_new)
}

#' @title ScoreExtract
#'
#' @description Extract the score information from object (S3:DNB_output)
#'
#' @param object S3:DNB_output
#' @param ranking the ranking of exactly module, default 1 if NULL
#' @param group which group to select module, default random selected if NULL
#' @param resource the actual module name, ranking & group will be ignored if use
#' @param quiet do not message
#' @param ... for future use
#'
#' @return data.frame
#' @export
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples b <- DNBfilter(a, ntop = 5)
#' @examples df_score <- ScoreExtract(
#' @examples     object = b,
#' @examples     ranking = NULL,
#' @examples     group = NULL
#' @examples )
#' @examples df_score
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
ScoreExtract <- function(
    object,
    ranking = NULL,
    group = NULL,
    resource = NULL,
    quiet = FALSE,
    ...
) {
    UseMethod("ScoreExtract")
}

#' @title resultAllExtract
#'
#' @description Get the whole result of slot pre_result or result from S4-DNB_obj and transfer that into a data.frame (matrix)
#'
#' @param object the S3-DNB_output
#' @param group which sub-group of S3-DNB_output to extract
#' @param slot which S4-DNB_obj to extract, pre_result or result
#' @param mess whether to message if slot is pre_result, default TRUE
#' @param ... for future use
#'
#' @return data.frame
#' @export
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples b <- DNBfilter(a, ntop = 5)
#' @examples df_score <- resultAllExtract(
#' @examples     object = b,
#' @examples     group = "A",
#' @examples     slot = "pre_result"
#' @examples )
#' @examples df_score
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
resultAllExtract <- function(
    object,
    group, 
    slot,
    mess = TRUE,
    ...
) {
    UseMethod("resultAllExtract")
}

#' @title getMaxRanking
#'
#' @description Get the max Ranking of exactly group in S3:DNB_output after function DNBfilter
#'
#' @param object S3:DNB_output
#' @param group which sub-group of S3-DNB_output to extract
#' @param ... for future use
#'
#' @return numeric value of max Ranking for your group
#' @export
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples b <- DNBfilter(a, ntop = 5)
#' @examples maxRank <- getMaxRanking(b, group = "C") # get 4 instead of 5
#' @examples DNBplot(b, ranking = maxRank, group = "C", show = TRUE, save_pdf = FALSE)
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
getMaxRanking <- function(
    object,
    group,
    ...
) {
    UseMethod("getMaxRanking")
}

#' @title getModuleGenes
#'
#' @description Get the gene list of exactly module in S3:DNB_output
#'
#' @param object S3:DNB_output
#' @param resource that is, the actual module name
#' @param ... for future use
#'
#' @return vector of genes
#' @export
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples b <- DNBfilter(a, ntop = 5)
#' @examples A_11_genelist <- getModuleGenes(b, resource = "A_11")
#' @examples print(A_11_genelist)
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
getModuleGenes <- function(
    object,
    resource,
    ...
) {
    UseMethod("getModuleGenes")
}

#' @title DNBplot
#'
#' @description Visualize the DNB score information
#'
#' @param object S3:DNB_output or df_score (output of ScoreExtract)
#' @param ranking for DNB_output, default 1 if NULL
#' @param group for DNB_output, default random selected if NULL
#' @param resource the actual module name, ranking & group will be ignored if use 
#' @param show whether to show, default TRUE
#' @param save_pdf whether to save pdf file, default FALSE
#' @param file_prefix the file prefix if save_pdf, default NULL
#' @param meta_levels the order of meta-group in the plots, default levels(df_score$Names) if NULL
#' @param ... for future use
#'
#' @return plot or pdf
#' @export
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples a <- DNBcompute(data.example, meta.example)
#' @examples b <- DNBfilter(a, ntop = 5)
#' @examples DNBplot(b, show = TRUE, save_pdf = FALSE)
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
DNBplot <- function(
    object, 
    ranking = NULL, 
    group = NULL, 
    resource = NULL,
    show = TRUE, 
    save_pdf = FALSE, 
    file_prefix = NULL,
    meta_levels = NULL,
    ...
) {
    UseMethod("DNBplot")
}

#' @title DNBcompute_custom
#'
#' @description Compute the Dynamic Network Biomarkers(DNB) model with customized Modules
#'
#' @details input data from existing DNB_output object, or new data and meta
#' @details input customized modules from a list of gene set(s)
#' @details return a S3 object includes several S4 objects
#'
#' @param data input data, S3:DNB_output or gene expression matrix
#' @param module_list a customized list of module gene
#' @param meta a data.frame with rownames as cell-id as well as one column of group infomation, 
#' 
#'   use if data is gene expression matrix
#' @param meta_levels the order of meta group, default ordered by decreasing if NULL, 
#' 
#'   use if data is gene expression matrix
#' @param force_allgene whether to force to use all genes from data, default TRUE
#' 
#'   It only works when data is S3:DNB_output.
#' @param size_effect whether to consider the effect of sample size when compute CI of DNB, default TRUE
#' @param quiet do not message
#' @param cor_mat_list a named list of pre-computed correlation matrices (gene x gene) corresponding to each group in meta_levels
#' 
#'   If provided, these matrices will be used to accelerate computation. 
#' 
#'   Names of the list must match meta_levels. Default is NULL.
#' @param combine_result combine the new result with existed @result, default TRUE
#' 
#'   It only works when data is S3:DNB_output.
#' @param ... other options for function DNBfilter()
#' 
#' @return S3:DNB_output
#'
#' @examples data(data.example)
#' @examples data(meta.example)
#' @examples data(module_list.example)
#' @examples b <- DNBcompute_custom(data.example, module_list.example, meta.example)
#' @examples b
#' @examples DNBplot(b, group = "USER_CUSTOMIZED", ranking = 1, show = TRUE, save_pdf = FALSE)
#' @examples DNBplot(b, group = "USER_CUSTOMIZED", ranking = 1, show = TRUE, save_pdf = FALSE)
#'
#' @author Kaiyu Wang, in ChenLab of CAS, Shanghai, China
#'
#' @export
#'
DNBcompute_custom <- function(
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
    UseMethod("DNBcompute_custom")
}

#' @title ClearCorMat
#'
#' @description Clear the precomputed correlation matrix (to save memory or reset)
#'
#' @param object S3:DNB_output or S4:DNB_obj
#' 
#' @return The same object with DNB_obj@cor_mat set to NULL
#'
#' @author Kaiyu Wang, in ChenLab of JClab, Chengdu, China
#'
#' @export
#'
ClearCorMat <- function(object) {
    UseMethod("ClearCorMat")
}


#' @title ComputeCorMat
#'
#' @description Compute and store the full correlation matrix for caching.
#'
#' @param object S3:DNB_output or S4:DNB_obj
#' @param method "pearson" (default) or "spearman"
#' @param quiet suppress progress messages, default FALSE
#' @param n_cores number of cores for parallel computation, default 1 (serial)
#' 
#'   It only works when data is S3:DNB_output.
#' @param avoid_multicore do not use future::multicore, default FALSE
#' 
#'   It only works when data is S3:DNB_output.
#' 
#' @return The same object with DNB_obj@cor_mat updated with the computed matrix from DNB_obj@data.
#'
#' @author Kaiyu Wang, in ChenLab of JClab, Chengdu, China
#'
#' @export
#'
ComputeCorMat <- function(
    object, 
    method = c("pearson", "spearman"), 
    quiet = FALSE,
    n_cores = 1,
    avoid_multicore = FALSE
) {
    UseMethod("ComputeCorMat")
}
