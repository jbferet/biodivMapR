#' compute alpha and beta diversity on classification image subset
#'
#' @param grid_subset sf object
#' @param input_rast spatRaster. path for the input raster
#' @param input_mask spatRaster. path for the input mask
#' @param output_rast spatRaster. path
#' @param nb_clusters numeric. number of clusters
#' @param Beta_info list. information for beta diversity
#' @param alpha_metrics list. alpha diversity metrics
#' @param beta_metrics list. beta diversity metrics
#' @param pcelim numeric. minimum proportion of pixels to consider spectral species
#' @param Hill_order numeric. hill order
#' @param diss_output boolean. if dissimilarity matrix is provided
#' @param p list. for progressbar
#'
#' @return diversity_maps_ground
#' @importFrom terra vect crs rast extract values aggregate writeRaster
#' @importFrom exactextractr exact_extract
#' @export

ab_subset <- function(grid_subset, input_rast, input_mask, output_rast = NULL,
                      nb_clusters, Beta_info, alpha_metrics, beta_metrics,
                      Hill_order = 1, pcelim, diss_output = FALSE, p = NULL){

  extracted_val <- NULL
  if (!is.null(output_rast))
    extracted_val <- exactextractr::exact_extract(x = output_rast,
                                                  y = grid_subset,
                                                  include_cell = TRUE,
                                                  progress = FALSE)
  # extract information to get alpha and beta diversity metrics
  samples <- exactextractr::exact_extract(x = input_rast, y = grid_subset,
                                          progress = FALSE)
  if (!is.null(input_mask)){
    mask_sub <- exactextractr::exact_extract(x = input_mask, y = grid_subset,
                                             progress = FALSE)
    samples <- mapply(samples = samples, mask_sub = mask_sub,
                      FUN = function(samples, mask_sub){
                        samples <- samples[which(mask_sub$value==1), ]},
                      SIMPLIFY = FALSE)
  }
  samples <- lapply(X = samples, '[[', 'value')
  alphabeta <- alphabeta_window_classif(SSwindow = samples,
                                        nb_clusters = nb_clusters,
                                        Beta_info = Beta_info,
                                        alpha_metrics = alpha_metrics,
                                        beta_metrics = beta_metrics,
                                        Hill_order = Hill_order,
                                        pcelim = pcelim,
                                        diss_output = diss_output)
  if (!is.null(p)) p()
  return(list('extracted_val' = extracted_val, 'alphabeta' = alphabeta))
}
