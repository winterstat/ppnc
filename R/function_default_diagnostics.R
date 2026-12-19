# Organize model implied covariance and mean information in a way that diagnostics can easily use them
prep_diag <- function(Sigma_list, mu) {
  p <- length(mu)
  logdet <- vapply(Sigma_list, function(S) determinant(S, logarithm = TRUE)$modulus[1], numeric(1))
  Pbar   <- Reduce(`+`, lapply(Sigma_list, solve)) / length(Sigma_list)
  list(mu = mu, p = p, mean_logdet = mean(logdet), Pbar = Pbar)
}

# Default diagnostics
# Average loglikelihood
ll_diag <- function(y_new, prep) {
  xc  <- as.matrix(sweep(y_new, 2, prep$mu))         # center at mu_val (not at y_new's own mean)
  Sx  <- crossprod(xc) / nrow(xc)
  avg_loglik <- -0.5 * prep$p * log(2 * pi) -
    0.5 * prep$mean_logdet -
    0.5 * sum(prep$Pbar * Sx) # trace(Pbar %*% Sx), both symmetric
  avg_loglik                              
}

# Chi-square
chisq_diag <- function(y_new, prep) {
  n <- nrow(y_new)
  S <- cov(y_new) * (n - 1) / n                 # ML covariance, own mean
  n * (prep$mean_logdet + sum(prep$Pbar * S) -
         as.numeric(determinant(S, logarithm = TRUE)$modulus) - prep$p)
}

# SRMR averaged over validation-posterior draws; larger = worse
srmr_diag <- function(y_new, Sigma_list) {
  n <- nrow(y_new)
  S  <- cov(y_new) * (n - 1) / n 
  w  <- outer(1 / sqrt(diag(S)), 1 / sqrt(diag(S)))
  lt <- lower.tri(S, diag = TRUE)
  mean(vapply(Sigma_list, 
              function(Sig) sqrt(mean(((S - Sig) * w)[lt]^2)), 
              numeric(1)))
}

# Max absolute standardized residual
maxres_diag <- function(y_new, Sigma_list) {
  n <- nrow(y_new)
  S <- cov(y_new) * (n - 1) / n 
  w <- outer(1 / sqrt(diag(S)), 1 / sqrt(diag(S)))
  mean(vapply(Sigma_list, function(Sig) max(abs((S - Sig) * w)[lower.tri(S)]), numeric(1)))
}

# Set up function that computes the code diagnostics
core_diags <- function() {
  list(
    ll     = list(fun = function(y, prep, S) ll_diag(y, prep),     direction = "less"),
    chisq  = list(fun = function(y, prep, S) chisq_diag(y, prep),  direction = "greater"),
    srmr   = list(fun = function(y, prep, S) srmr_diag(y, S),      direction = "greater"),
    maxres = list(fun = function(y, prep, S) maxres_diag(y, S),    direction = "greater")
  )
}

# Accepts a bare function (direction defaults to "greater") or list(fun=, direction=)
build_diags <- function(extra = NULL) {
  if (!is.null(extra)) {
    stopifnot(is.list(extra), !is.null(names(extra)), all(nzchar(names(extra))))
    extra <- lapply(extra, function(e) {
      if (is.function(e)) e <- list(fun = e, direction = "greater")
      if (is.null(e$direction)) e$direction <- "greater"
      stopifnot(is.function(e$fun),
                e$direction %in% c("greater", "less", "two.sided"))
      e
    })
  }
  specs <- c(core_diags(), extra)
  if (anyDuplicated(names(specs)))
    stop("Diagnostic names must be unique (core: ll, chisq, srmr, maxres).")
  specs
}

# Run all diagnostics for a set of posterior predictive samples and a validation distribution
all_diags <- function(y_new, prep, Sigma_list, specs = core_diags()) {
  vapply(specs, function(s) as.numeric(s$fun(y_new, prep, Sigma_list)),
         numeric(1))
}

# Get direction of diagnostic for ppp-value
get_direction <- function(specs) vapply(specs, function(s) s$direction, character(1))

# Compute ppp-value based on direction
p_heldout <- function(rep_scores, obs_score, dir) {
  dir <- match.arg(dir, c("greater", "less", "two.sided"))
  switch(dir,
         greater   = mean(rep_scores > obs_score),
         less      = mean(rep_scores < obs_score),
         two.sided = min(1, 2 * min(mean(rep_scores > obs_score),
                                    mean(rep_scores < obs_score)))
  )
}