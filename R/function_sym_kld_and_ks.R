#' Returns symmetrized Kullback-Leibler divergence for two distributions
#'
#' @param distA Model A distribution
#' @param distB Model B distribution
#' @param n the number of equally spaced points at which the density is to be estimated
#' @param eps constant added to density values for numerical stability
#'
#' @returns numeric value of symmetrized KL divergence
#' @export
#'
#' @examples

sym_kld <- function(distA, distB, n = 1024, eps = 1e-10) {
  if(any(is.infinite(c(distA, distB)))) {
    return(NaN)
  } else {
    # Set up common grid to evaluate density across
    bw  <- mean(c(bw.nrd0(distA), bw.nrd0(distB)))   # shared bandwidth
    pad <- 3 * bw
    lo  <- min(distA, distB) - pad
    hi  <- max(distA, distB) + pad
    
    # Get density for each distribution
    px <- density(distA, bw = bw, from = lo, to = hi, n = n)$y
    py <- density(distB, bw = bw, from = lo, to = hi, n = n)$y
    
    px <- px / sum(px);  py <- py / sum(py)           # normalize first
    px <- (px + eps) / sum(px + eps)                  # then floor
    py <- (py + eps) / sum(py + eps)
    
    kl_xy <- sum(px * log(px / py))
    kl_yx <- sum(py * log(py / px))
    
    kl <- 0.5*kl_xy + 0.5*kl_yx
    
    return(kl)  
    }
  
  
}

#' Returns KS statistic for two distributions
#'
#' @param distA Model A distribution
#' @param distB Model B distribution
#'
#' @returns numeric value of KS statistic
#' @export
#'
#' @examples

ks_dist_fast <- function(distA, distB) {
  grid <- sort(unique(c(distA, distB)))
  max(abs(ecdf(distA)(grid) - ecdf(distB)(grid)))
}
