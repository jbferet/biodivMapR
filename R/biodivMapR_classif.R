#' computes diversity metrics from a classification raster containing information
#' on a specific class for each pixel
#'
#' @param input_raster_path character. path for the input rasters
#' @param output_dir character. path for the output files
#' @param window_size numeric. window size for square plots
#' @param input_mask_path character. path for mask file
#' @param site_name character. nname of site
#' @param alpha_metrics list. alpha diversity metrics
#' @param beta_metrics list. beta diversity metrics
#' @param pcelim numeric. minimum proportion of pixels to consider spectral species
#' @param minsun numeric. minimum proportion of sunlit pixels in windows
#' @param compute_beta boolean. set TRUE if beta is to be computed
#' @param nb_samples_beta numeric. number of samples to compute beta diversity
#' @param Hill_order numeric. hill order
#' @param save_beta_info boolean. should Beta_info be saved?
#' @param progressbar boolean. progressbar during process
#'
#' @return diversity_maps_ground
#' @importFrom terra vect crs rast extract values aggregate writeRaster
#' @importFrom exactextractr exact_extract
#' @export

biodivMapR_classif <- function(
    input_raster_path, output_dir, window_size, input_mask_path = NULL, site_name = NULL,
    alpha_metrics = c('richness', 'shannon', 'simpson', 'hill'),
    beta_metrics = c('bray', 'brayturn', 'simpson_diss', 'sorensen', 'jaccard', 'jaccardturn'),
    pcelim = 0.02, minsun = 0.5, compute_beta = TRUE, nb_samples_beta = 1000,
    Hill_order = 1, save_beta_info = TRUE, progressbar = TRUE){

  # multiprocess not supported (terra rast objects cannot be parallelized)
  nbCPU <- 1
  # create output_dir if does not exist
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # read classification map
  message('get number of clusters')
  input_rast <- terra::rast(input_raster_path)
  clusters <- terra::unique(x = input_rast)
  nb_clusters <- length(na.omit(clusters[[1]]))

  # produce a plot grid over the full raster
  message('produce grid')
  res_raster <- window_size*terra::res(input_rast)[1]
  grid_plot <- define_grid(raster_path = input_raster_path,
                           cellsize = res_raster,
                           output_path = output_dir)
  plots <- grid_plot$plots
  # read grid and add cell ID
  grid <- terra::vect(grid_plot$aoi_grid_path)
  grid$cell_id <- seq_len(nrow(grid))
  # produce mask with NA
  message('get mask')
  if (!is.null(input_mask_path)){
    input_mask <- terra::rast(input_mask_path)
    # input_mask <- input_mask>0
  } else {
    input_mask <- !is.na(input_rast)
    input_mask[which(terra::values(input_mask)==F)] <- 0
    input_mask[which(terra::values(input_mask)==T)] <- 1
    # input_mask[input_mask==F] <- 0
    # input_mask[input_mask==T] <- 1
    input_mask_path <- file.path(output_dir, paste0('mask_', site_name, '.tiff'))
    terra::writeRaster(x = input_mask, filename = input_mask_path,
                       wopt= list(gdal=c("COMPRESS=DEFLATE"),
                                  datatype='INT1U',
                                  filetype = 'GTiff'),
                       overwrite = TRUE)
  }
  # z <- zonal(input_mask, rasterize(grid, input_mask, field = "cell_id"))
  frac <- exactextractr::exact_extract(x = input_mask,
                                       y = sf::st_as_sf(grid), "sum")
  sel <- which((frac/(window_size**2))>minsun)
  plots <- plots[sel]
  grid <- grid[sel]

  # define plot selection for beta diversity and sample from raster
  Beta_info <- NULL
  if (compute_beta){
    if (nb_samples_beta > length(grid))
      nb_samples_beta <- length(grid)

    grid_beta <- grid[sample(x = seq_along(grid), nb_samples_beta,
                             replace = FALSE)]
    message('sample plots to prepare for the computation of beta diversity')
    # extract data from classification raster
    samples_beta <- exactextractr::exact_extract(x = input_rast,
                                                 y = sf::st_as_sf(grid_beta))
    samples_beta <- lapply(X = samples_beta, '[[', 1)
    # extract data from mask
    mask_beta <- exactextractr::exact_extract(x = input_mask,
                                              y = sf::st_as_sf(grid_beta))
    mask_beta <- lapply(X = mask_beta, '[[', 1)
    # apply mask on classification data
    # (may be redundant if already applied in original classification data)
    samples_beta <- mapply(X = samples_beta, mask = mask_beta,
                           FUN = function(X, mask){X <- X[which(mask==1)]},
                           SIMPLIFY = F)

    # compute spectral dissimilarity
    ssd <- lapply(X = samples_beta, FUN = table)
    # full spectral species distribution = missing clusters set to 0
    ssd_mat <- do.call('rbind', lapply(X = ssd, FUN = get_normalized_ssd_mat,
                                       nb_clusters = nb_clusters, pcelim = pcelim))
    mat_diss <- compute_dissimilarity(A = ssd_mat, B = ssd_mat,
                                      beta_metrics = beta_metrics)
    beta_pco <- list()
    for (beta in beta_metrics){
      mat_diss_dist <- stats::as.dist(mat_diss[[beta]], diag = FALSE, upper = FALSE)
      beta_pco[[beta]] <- pco(mat_diss_dist, k = 3)
    }
    Beta_info <- list('ssd' = ssd_mat, 'mat_diss' = mat_diss, 'beta_pco' = beta_pco)
    # save spectral dissimilarity
    if (save_beta_info){
      Beta_info_path <- file.path(output_dir, 'Beta_info_classif.RData')
      save(Beta_info, file = Beta_info_path)
    }
  }

  # compute alpha and beta diversity over the full image
  message('compute alpha and beta diversity')
  # rasterize grid
  out <- terra::rast(grid, resolution = res_raster)
  output_rast_tmp <- terra::resample(input_mask, out, method = "average")
  # get cell id for each pixel
  grid_sf <- sf::st_as_sf(grid)
  split_sf <- rep(1:ceiling(length(grid)/1000), each = 1000)
  split_sf <- split_sf[1:length(grid)]
  grid_subset <- split(grid_sf, split_sf)

  # # compute alpha and beta diversity on classification image subset
  # ab_subset <- function(grid_subset, input_rast, input_mask, output_rast = NULL,
  #                       nb_clusters, Beta_info, alpha_metrics, beta_metrics,
  #                       Hill_order = 1, pcelim, p = NULL){
  #
  #   extracted_val <- NULL
  #   if (!is.null(output_rast))
  #     extracted_val <- exactextractr::exact_extract(x = output_rast,
  #                                                   y = grid_subset,
  #                                                   include_cell = TRUE,
  #                                                   progress = FALSE)
  #   # extract information to get alpha and beta diversity metrics
  #   samples <- exactextractr::exact_extract(x = input_rast, y = grid_subset,
  #                                           progress = FALSE)
  #   if (!is.null(input_mask)){
  #     mask_sub <- exactextractr::exact_extract(x = input_mask, y = grid_subset,
  #                                              progress = FALSE)
  #     samples <- mapply(samples = samples, mask_sub = mask_sub,
  #                       FUN = function(samples, mask_sub){
  #                         samples <- samples[which(mask_sub$value==1), ]},
  #                       SIMPLIFY = FALSE)
  #   }
  #   samples <- lapply(X = samples, '[[', 'value')
  #   alphabeta <- alphabeta_window_classif(SSwindow = samples,
  #                                         nb_clusters = nb_clusters,
  #                                         Beta_info = Beta_info,
  #                                         alpha_metrics = alpha_metrics,
  #                                         beta_metrics = beta_metrics,
  #                                         Hill_order = Hill_order, pcelim = pcelim)
  #   if (!is.null(p)) p()
  #   return(list('extracted_val' = extracted_val, 'alphabeta' = alphabeta))
  # }


  if (nbCPU>1){
    # plan(multisession, workers = nbCPU) ## Parallelize using four cores
    cl <- parallel::makeCluster(nbCPU)
    with(plan("cluster", workers = cl), local = TRUE)
    fun_apply <- future_lapply
  } else {
    fun_apply <- lapply
  }
  if (progressbar==TRUE & nbCPU>1){
    suppressWarnings(progressr::handlers("cli"))
    suppressWarnings(with_progress({
      p <- progressr::progressor(steps = length(grid_subset))
      res <- fun_apply(X = grid_subset,
                       FUN = ab_subset,
                       input_rast = input_rast,
                       input_mask = input_mask,
                       output_rast = output_rast_tmp,
                       nb_clusters = nb_clusters,
                       Beta_info = Beta_info,
                       alpha_metrics = alpha_metrics,
                       beta_metrics = beta_metrics,
                       Hill_order = Hill_order,
                       pcelim = pcelim,
                       p = p,
                       future.seed = TRUE,
                       future.chunk.size = NULL,
                       future.scheduling = 1)
    }))
  } else if (progressbar==TRUE & nbCPU==1){
    suppressWarnings(progressr::handlers("cli"))
    suppressWarnings(with_progress({
      p <- progressr::progressor(steps = length(grid_subset))
      res <- fun_apply(X = grid_subset,
                       FUN = ab_subset,
                       input_rast = input_rast,
                       input_mask = input_mask,
                       output_rast = output_rast_tmp,
                       nb_clusters = nb_clusters,
                       Beta_info = Beta_info,
                       alpha_metrics = alpha_metrics,
                       beta_metrics = beta_metrics,
                       Hill_order = Hill_order,
                       pcelim = pcelim,
                       p = p)
    }))
  } else {
    res <- fun_apply(X = grid_subset,
                     FUN = ab_subset,
                     input_rast = input_rast,
                     input_mask = input_mask,
                     output_rast = output_rast_tmp,
                     nb_clusters = nb_clusters,
                     Beta_info = Beta_info,
                     alpha_metrics = alpha_metrics,
                     beta_metrics = beta_metrics,
                     Hill_order = Hill_order,
                     pcelim = pcelim,
                     p = NULL,
                     future.seed = TRUE)
  }
  if (nbCPU>1){
    parallel::stopCluster(cl)
    plan(sequential)
  }

  extracted_val <- lapply(res, '[[', 'extracted_val')
  extracted_val <- dplyr::bind_rows(lapply(X = extracted_val,
                                           FUN = dplyr::bind_rows))
  # cell_order <- unlist(lapply(extracted_val, '[[', 'cell'))
  cell_order <- extracted_val$cell

  # transform alpha & beta into
  abx <- list()
  alphabeta <- lapply(res, '[[', 'alphabeta')
  for (idx in names(alphabeta[[1]])){
    abx[[idx]] <- lapply(alphabeta, '[[', idx)
    # chck if alpha or beta diversity
    if (inherits(abx[[idx]][[1]], what = 'matrix')){
      abx[[idx]] <- do.call(what = rbind, args = abx[[idx]])
    } else if (inherits(abx[[idx]][[1]], what = 'numeric') | inherits(abx[[idx]][[1]], what = 'integer')){
      abx[[idx]] <- c(unlist(abx[[idx]]))
    }
  }
  if (is.null(Beta_info)){
    elim <- grep(x = names(abx), pattern = 'pcoa_')
    if (length(elim) > 0)
      abx <- abx[-elim]
  }

  # save diversity maps
  diversity_maps_ground <- list()
  output_rast_tmp <- NA*output_rast_tmp
  for (idx in names(abx)){
    varraw <- gsub(x = idx, pattern = 'pcoa_', replacement = '')
    if (varraw %in% beta_metrics){
      output <- list(output_rast_tmp, output_rast_tmp, output_rast_tmp)
      for (i in 1:3)
        output[[i]][cell_order] <- abx[[idx]][,i]
      output <- terra::rast(output)
      names(output) <- c('pco1', 'pco2', 'pco3')
    } else if (varraw %in% alpha_metrics){
      output <- output_rast_tmp
      output[cell_order] <- abx[[idx]]
      names(output) <- idx
    }
    filename <- file.path(output_dir, paste0(idx, '_classif.tiff'))
    if (!is.null(site_name))
      filename <- file.path(output_dir, paste(site_name, idx, 'classif.tiff', sep = '_'))
    terra::writeRaster(x = output, filename = filename, overwrite = TRUE)
    diversity_maps_ground[[idx]] <- filename
  }
  return(diversity_maps_ground)
}
