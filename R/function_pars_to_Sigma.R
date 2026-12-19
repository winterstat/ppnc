#' Transform posterior parameter draws from blavaan object into model implied covariance matrices
#'
#' @param modelmat list of model matrices used to figure out what parameters are estimated
#' @param estmat list of model matrices with estimates used to figure out reference indicators
#'
#' @returns the model implied covariance matrix for a specific draw from the posterior
#' @export
#'
#' @examples

make_pars_to_Sigma <- function(modelmat, estmat) {
  
  # --- lambda ---
  lam_fix1 <- which(estmat$lambda == 1)                  # loadings fixed to 1
  lam_pos  <- which(modelmat$lambda > 0)                 # free positions
  lam_col  <- modelmat$lambda[lam_pos]                   # which par each maps to
  keep     <- !(lam_pos %in% lam_fix1)                   # fixed-to-1 wins over free
  lam_pos  <- lam_pos[keep]; lam_col <- lam_col[keep]
  lam_tmpl <- modelmat$lambda
  lam_tmpl[] <- 0
  lam_tmpl[lam_fix1] <- 1
  
  # --- theta ---
  th_pos  <- which(modelmat$theta > 0)
  th_col  <- modelmat$theta[th_pos]
  th_tmpl <- modelmat$theta; th_tmpl[] <- 0
  
  # --- psi ---
  psi_fix1 <- which(estmat$psi == 1)
  psi_pos  <- which(modelmat$psi > 0)
  psi_col  <- modelmat$psi[psi_pos]
  keep     <- !(psi_pos %in% psi_fix1)
  psi_pos  <- psi_pos[keep]; psi_col <- psi_col[keep]
  psi_tmpl <- modelmat$psi; psi_tmpl[] <- 0
  psi_tmpl[psi_fix1] <- 1
  
  # returned function: takes ONE draw as a plain numeric vector
  function(pars) {
    L   <- lam_tmpl; L[lam_pos]   <- pars[lam_col]
    Th  <- th_tmpl;  Th[th_pos]   <- pars[th_col]
    Psi <- psi_tmpl; Psi[psi_pos] <- pars[psi_col]
    L %*% tcrossprod(Psi, L) + Th
  }
}