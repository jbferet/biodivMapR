#' initialize PCoA for beta diversity mapping based on samples extracted from images
#'
#' @param rast_sample data frame containing samples to use
#' @param output_dir character. Path for output directory
#' @param Kmeans_info list. obtained from prepare_init_kmeans
#' @param selected_bands numeric. bands selected from input_rast
#' @param pcelim numeric. minimum proportion of pixels to consider spectral species
#' @param dimPCoA numeric.
#' @param nbCPU numeric. Number of CPUs available
#' @param beta_metrics character. name of beta dissimilarity metrics
#' Available options are "bray", "brayturn", "jaccard", "jaccardturn",
#' "sorensen", "simpson_diss"
#' @param Beta_info_save character. path where to save Beta_info
#' @param verbose boolean. set true for messages
#'
#' @return list including spectral species distribution & BC diss matrix per plot, BetaPCO model
#' @import cli
#' @importFrom future plan multisession sequential
#' @importFrom future.apply future_lapply
#' @importFrom progressr progressor handlers with_progress
#' @importFrom dplyr group_split
#' @importFrom stats as.dist
#' @importFrom parallel makeCluster stopCluster
#' @export

init_PCoA_samples <- function(rast_sample, output_dir, Kmeans_info,
                              selected_bands = NULL, pcelim = 0.02, dimPCoA = 3,
                              nbCPU = 1, beta_metrics = 'bray',
                              Beta_info_save = NULL, verbose = TRUE){

  rast_sample <- clean_NAsInf(rast_sample)
  ID <- NULL
  # list per plot
  rast_sample <- rast_sample %>% group_split(ID, .keep = FALSE)
  if (verbose ==TRUE)
    message('compute spectral species from beta plots')
  # compute spectral species for each plot
  # if ('functional_beta' %in% beta_metrics){
  #   # normalize spectral trait data
  #   if (is.null(selected_bands))
  #     selected_bands <- seq_len(dim(rast_sample)[2])
  #   # apply center reduction of raw raster data
  #   inputdata_cr <- center_reduce(x = rast_sample[,selected_bands],
  #                                 m = Kmeans_info$MinVal,
  #                                 sig = Kmeans_info$Range)
  #
  #   # compute intersection of convex hull
  #   sel <- list()
  #   init <- 0
  #   for (i in seq_len(length(rast_sample))){
  #     sel[[i]] <- rast_sample[[i]]
  #     rownames(sel[[i]]) <- paste0('sp_', init+seq_len(nrow(rast_sample[[i]])))
  #     init <- init+nrow(rast_sample[[i]])
  #   }
  #   sel2 <- do.call('rbind', sel)
  #   sp_com <- matrix(data = 0, ncol = nrow(sel2), nrow = length(rast_sample))
  #   rownames(sp_com) <- paste0('', seq_len(length(rast_sample)))
  #   colnames(sp_com) <- rownames(sel2)
  #   for (i in seq_len(length(rast_sample)))
  #     sp_com[i, rownames(sel[[i]])] <- 1
  #   betafun <- fundiversity::fd_fric_intersect(traits = sel2, sp_com)
  #   cell <- (as.numeric(betafun$first_site)-1)*length(rast_sample)+as.numeric(betafun$second_site)
  #   dissmat <- matrix(0, nrow = length(rast_sample), ncol = length(rast_sample))
  #   dissmat[cell] <- betafun$FRic_intersect
  #   dissmat <- stats::as.dist(dissmat, diag = FALSE, upper = FALSE)
  #
  #
  #   sel1 <- rast_sample[[1]]
  #   sel2 <- rast_sample[[2]]
  #   rownames(sel1) <- paste0('sp_', seq_len(nrow(rast_sample[[1]])))
  #   rownames(sel2) <- paste0('sp_', nrow(rast_sample[[1]])+seq_len(nrow(rast_sample[[2]])))
  #   sel <- rbind(sel1, sel2)
  #   sp_com <- matrix(ncol = nrow(sel), nrow = 2)
  #   rownames(sp_com) <- c('s1', 's2')
  #   colnames(sp_com) <- rownames(sel)
  #   sp_com[1, rownames(sel1)] <- 1
  #   sp_com[1, rownames(sel2)] <- 0
  #   sp_com[2, rownames(sel2)] <- 1
  #   sp_com[2, rownames(sel1)] <- 0
  #
  #   tictoc::tic()
  #   fundiversity::fd_fric_intersect(traits = sel, sp_com)
  #   tictoc::toc()
  #
  # }


  ResDist <- lapply(X = rast_sample, FUN = apply_kmeans,
                    Kmeans_info = Kmeans_info,
                    select_bands = selected_bands)

  # spectral species distribution
  SSdist <- list()
  for (iter in names(ResDist[[1]]))
    SSdist[[iter]] <- lapply(ResDist, '[[',iter)
  # get nb_iter and nb_clusters
  nb_iter <- length(Kmeans_info$Centroids)
  nb_clusters <- dim(Kmeans_info$Centroids[[1]])[1]
  # compute spectral species distribution for each cluster & BC dissimilarity
  if (verbose ==TRUE)
    message('compute dissimilarity among plots')
  # plan(multisession, workers = nbCPU)
  if (nbCPU>1){
    cl <- parallel::makeCluster(nbCPU)
    parallel::clusterEvalQ(cl, {library(biodivMapR)})
    with(future::plan("cluster", workers = cl), local = TRUE)
    # progressr::handlers(global = TRUE)
    suppressWarnings(progressr::handlers("cli"))
    # progressr::handlers("debug")
    suppressWarnings(with_progress({
      p <- progressr::progressor(steps = nb_iter)
      # Beta_info <- future.apply::future_lapply(SSdist,
      #                                          FUN = get_bc_diss_from_ssd,
      #                                          nb_clusters = nb_clusters,
      #                                          pcelim = pcelim, p = p,
      #                                          future.seed = TRUE)
      Beta_info <- future.apply::future_lapply(SSdist,
                                               FUN = get_beta_from_ssd,
                                               beta_metrics =  beta_metrics,
                                               nb_clusters = nb_clusters,
                                               pcelim = pcelim, p = p,
                                               future.seed = TRUE,
                                               future.chunk.size = NULL,
                                               future.scheduling = 1)
    }))
    parallel::stopCluster(cl)
    plan(sequential)
  } else {
    Beta_info <- lapply(X = SSdist,
                        FUN = get_beta_from_ssd,
                        beta_metrics =  beta_metrics,
                        nb_clusters = nb_clusters,
                        pcelim = pcelim)
  }

  ssd <- lapply(Beta_info, '[[','ssd')
  mat_diss <- beta_pco <- list()
  for (beta in beta_metrics){
    mat_diss_iter <- lapply(lapply(Beta_info, '[[','mat_diss'), '[[',beta)
    mat_diss[[beta]] <- Reduce('+', mat_diss_iter)/nb_iter
    mean_mat_diss <- stats::as.dist(mat_diss[[beta]], diag = FALSE, upper = FALSE)
    if (verbose ==TRUE)
      message(paste('perform PCoA for', beta))
    beta_pco[[beta]] <- pco(mean_mat_diss, k = dimPCoA)
    # Beta_Ordination_sel <- beta_pco$points
  }
  Beta_info <- list('ssd' = ssd, 'mat_diss' = mat_diss, 'beta_pco' = beta_pco)

  # MatBC_iter <- lapply(Beta_info, '[[','MatBC')
  # SSD <- lapply(Beta_info, '[[','SSD')
  # MatBC <- Reduce('+', MatBC_iter)/nb_iter
  # MatBCdist <- stats::as.dist(MatBC, diag = FALSE, upper = FALSE)
  # if (verbose ==TRUE)
  #   message('perform PCoA')
  # BetaPCO <- pco(MatBCdist, k = dimPCoA)
  # # Beta_Ordination_sel <- BetaPCO$points
  # Beta_info <- list('SSD' = SSD, 'MatBC' = MatBC, 'BetaPCO' = BetaPCO)
  if (is.null(Beta_info_save))
    Beta_info_save <- file.path(output_dir, 'Beta_info.RData')
  save(Beta_info, file = Beta_info_save)
  return(Beta_info)
}
