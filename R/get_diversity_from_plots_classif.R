#' computes diversity metrics from validation plots
#'
#' @param input_rast SpatRaster
#' @param validation_vect SpatVector
#' @param Beta_info list. BC dissimilarity & associated beta metrics from training set
#' @param input_mask SpatRaster
#' @param min_sun numeric. minimum amount of sunlit pixels in the plots
#' @param pcelim numeric. minimum proportion of pixels to consider spectral species
#' @param Hill_order numeric. Hill order
#' @param alpha_metrics character.
#' @param beta_metrics character.
#'
#' @return SpatVector including diversity metrics and BC dissimilarity for the plots
#' @importFrom dplyr group_split
#' @importFrom stats as.dist
#' @importFrom exactextractr exact_extract
#' @export

get_diversity_from_plots_classif <- function(
    input_rast, validation_vect, Beta_info = NULL, input_mask  = NULL,
    min_sun = 0.25, pcelim = 0.02, Hill_order = 1,
    alpha_metrics = c('richness', 'shannon', 'simpson', 'hill'),
    beta_metrics = c('bray', 'brayturn', 'jaccard', 'jaccardturn', 'sorensen', 'simpson_diss')){

  message('Compute diversity from vector plot network')
  # get nb_iter and nb_clusters
  nb_iter <- 1
  clusters <- terra::unique(x = input_rast)
  nb_clusters <- length(na.omit(clusters[[1]]))
  grid_subset <- sf::st_as_sf(validation_vect)
  res <- ab_subset(grid_subset = grid_subset,
                   input_rast = input_rast,
                   input_mask = input_mask,
                   nb_clusters = nb_clusters,
                   Beta_info = Beta_info,
                   alpha_metrics = alpha_metrics,
                   beta_metrics = beta_metrics,
                   Hill_order = Hill_order,
                   pcelim = pcelim,
                   diss_output = TRUE)
  alphabeta <- res$alphabeta
  names_beta <- paste0('pcoa_', beta_metrics)
  names_beta_diss <- paste0('diss_', beta_metrics)
  Attributes <- list()
  for (aind in alpha_metrics)
    Attributes[[aind]] <- alphabeta[[aind]]
  if (!is.null(Beta_info)){
    for (bind in names_beta) {
      Attributes[[paste0(bind, '_1')]] <- alphabeta[[bind]][,1]
      Attributes[[paste0(bind, '_2')]] <- alphabeta[[bind]][,2]
      Attributes[[paste0(bind, '_3')]] <- alphabeta[[bind]][,3]
    }
  }
  Attributes <- data.frame(Attributes)
  dissimilarity_matrices <- list()
  for (bdiss in names_beta_diss)
    dissimilarity_matrices[[bdiss]] <- alphabeta[[bdiss]]

  return(list('specdiv' = Attributes,
              'dissimilarity_matrices' = dissimilarity_matrices))
}
