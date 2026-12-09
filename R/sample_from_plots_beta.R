#' get samples for beta diversity mapping
#'
#' @param feature_dir character.
#' @param list_features character.
#' @param plot_names character. plot names
#' @param nb_pix_valid numeric.
#' @param mask_dir character.
#' @param nb_samples_beta numeric.
#' @param window_size numeric.
#' @param nbCPU numeric.
#'
#' @return samples_beta_terra
#' @importFrom progressr progressor handlers with_progress
#' @export

sample_from_plots_beta <- function(feature_dir, list_features, plot_names,
                                   nb_pix_valid, mask_dir = NULL, window_size,
                                   nb_samples_beta = 2e3, nbCPU = 1){

  # define number of samples per tile
  totalPixels <- sum(unlist(nb_pix_valid))
  if (totalPixels<nb_samples_beta)
    nb_samples_beta <- totalPixels
  ratioStats <- nb_samples_beta/totalPixels
  plots2sel <- lapply(X = nb_pix_valid,
                      FUN = function(x, ratio){as.numeric(ceiling(x*ratio))},
                      ratio = ratioStats)

  # define features to sample
  if (is.null(mask_dir)){
    listfiles <- list.files(path = feature_dir, pattern = '.tiff',
                            full.names = TRUE)
    feat_list <- list_features
  } else {
    listfiles <- c(list.files(path = feature_dir, pattern = '.tiff',
                              full.names = TRUE),
                   list.files(path = mask_dir, pattern = '.tiff',
                              full.names = TRUE))
    feat_list <- c(list_features, 'mask')
  }

      samples_beta_terra <- get_plots_from_tiles(
                                   plotID = plot_names, 
                                   plots2sel = plots2sel,
                                   listfiles = listfiles,
                                   feat_list = feat_list,
                                   window_size = window_size,
                                   p = p)
  # extract samples
  if (nbCPU==1){
    progressr::handlers("cli")
    suppressWarnings(with_progress({
      p <- progressr::progressor(steps = length(plot_names),
                                 message = 'get samples for beta diversity')
      samples_beta_terra <- mapply(FUN = get_plots_from_tiles,
                                   plotID = plot_names, plots2sel = plots2sel,
                                   MoreArgs = list(listfiles = listfiles,
                                                   feat_list = feat_list,
                                                   window_size = window_size,
                                                   p = p),
                                   SIMPLIFY = FALSE)}))
  } else {
    message('get samples for beta diversity')
    cl <- parallel::makeCluster(nbCPU)
    with(future::plan("cluster", workers = cl), local = TRUE)
    samples_beta_terra <- future.apply::future_mapply(FUN = get_plots_from_tiles,
                                                      plotID = plot_names,
                                                      plots2sel = plots2sel,
                                                      MoreArgs = list(listfiles = listfiles,
                                                                      feat_list = feat_list,
                                                                      window_size = window_size),
                                                      future.seed = TRUE,
                                                      future.chunk.size = NULL,
                                                      future.scheduling = 1,
                                                      SIMPLIFY = FALSE)
    parallel::stopCluster(cl)
    plan(sequential)
  }
  elimNull <- unlist(lapply(samples_beta_terra,
                            function(x){which(is.null(x))}))
  if (length(elimNull)>0){
    elim <- match(names(elimNull), names(samples_beta_terra))
    samples_beta_terra <- samples_beta_terra[-elim]
  }
  return(samples_beta_terra)
}
