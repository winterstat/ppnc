# Load packages ----
library(MASS)
library(Matrix)
library(pbivnorm)
library(e1071)

# Information taken from Table 2 in Overstreet et al. 2022 ----
items <- paste0("y", 1:17)
m <- c(1.97,1.77,1.58,1.79,1.61,1.91,1.51,1.59,2.13,2.00,1.77,1.81,2.13,1.93,1.90,2.01,1.83)
s <- c(1.14,1.09,0.98,1.10,1.02,1.21,1.17,1.01,1.23,1.24,1.16,1.19,1.31,1.12,1.09,1.28,1.18)

skew <- c(.99,1.34,1.75,1.34,1.71,1.16,1.51,1.75,.86,1.05,1.43,1.38,.68,1.14,1.18,1.04,1.33)
kurt <- c(-.05,.82,2.27,.85,2.07,.17,1.17,2.27,-.36,-.09,.91,.74,-.76,.45,.59,-.15,.68)

# Spearman correlations
vals <- c(
  .76,
  .71,.72,
  .75,.69,.74,
  .67,.67,.73,.73,
  .71,.66,.66,.72,.68,
  .67,.65,.69,.71,.70,.76,
  .55,.54,.56,.57,.57,.58,.59,
  .54,.50,.52,.55,.52,.54,.55,.50,
  .60,.54,.57,.61,.58,.60,.60,.52,.69,
  .56,.53,.56,.58,.57,.58,.58,.50,.60,.71,
  .56,.53,.56,.57,.56,.56,.56,.49,.60,.64,.62,
  .51,.49,.48,.50,.50,.49,.48,.41,.50,.52,.48,.50,
  .55,.52,.54,.58,.55,.55,.54,.47,.53,.59,.58,.54,.51,
  .57,.53,.56,.58,.56,.56,.57,.56,.62,.63,.59,.57,.53,.61,
  .60,.58,.60,.61,.60,.60,.60,.50,.51,.56,.54,.53,.48,.55,.53,
  .63,.61,.64,.64,.65,.62,.63,.54,.54,.59,.57,.56,.50,.60,.60,.70)

Rs <- diag(17)
Rs[upper.tri(Rs)] <- vals          # row-wise lower = column-wise upper
Rs[lower.tri(Rs)] <- t(Rs)[lower.tri(Rs)]
dimnames(Rs) <- list(items, items)

# Tranform Spearman to latent Pearson, then make sure it is positive definite
Rp <- 2 * sin(pi * Rs / 6)
Rp <- as.matrix(nearPD(Rp, corr = TRUE)$mat)
dimnames(Rp) <- list(items, items)

# Fit gamma parameters so discretized 1-5 responses to match each mean and SD
fit_gamma <- function(mu, sdv) {
  f <- function(p) {
    pr <- diff(c(0, pgamma(1:4, shape = exp(p[1]), scale = exp(p[2])), 1))
    k  <- 0:4
    mm <- sum(k * pr); vv <- sum((k - mm)^2 * pr)
    (mm - (mu - 1))^2 + (sqrt(vv) - sdv)^2
  }
  exp(optim(c(0, 0), f)$par)
}
pars <- t(mapply(fit_gamma, m, s))

# Category probabilities (1..5) matching mean, SD, skew, excess kurtosis ----
mom <- function(p) {
  x <- 1:5; mu <- sum(x * p); v <- sum((x - mu)^2 * p)
  c(mu, sqrt(v), sum((x - mu)^3 * p) / v^1.5, sum((x - mu)^4 * p) / v^2 - 3)
}

fit_probs <- function(target, starts = 30) {
  obj <- function(a) { p <- exp(a) / sum(exp(a)); sum((mom(p) - target)^2) }
  best <- NULL
  for (i in 1:starts) {
    o <- optim(rnorm(5), obj, method = "BFGS",
               control = list(reltol = 1e-14, maxit = 5000))
    if (is.null(best) || o$value < best$value) best <- o
  }
  list(p = exp(best$par) / sum(exp(best$par)), err = best$value)
}

set.seed(123)
fits <- lapply(1:17, function(j) fit_probs(c(m[j], s[j], skew[j], kurt[j])))
P    <- t(sapply(fits, `[[`, "p"))          # 17 x 5 category probabilities
max(sapply(fits, `[[`, "err"))              # near 0 means moments matched
tau  <- lapply(1:17, function(j) qnorm(cumsum(P[j, ])[1:4]))   # latent thresholds

# Spearman correlation of two discretized items given latent correlation r ----
spear_disc <- function(r, pi_, pj, ti, tj) {
  g  <- expand.grid(i = 1:4, j = 1:4)
  Fm <- matrix(0, 6, 6)
  Fm[2:5, 2:5] <- matrix(pbivnorm(ti[g$i], tj[g$j], r), 4, 4)
  Fm[2:5, 6]   <- pnorm(ti)
  Fm[6, 2:5]   <- pnorm(tj)
  Fm[6, 6]     <- 1
  cell <- diff(t(diff(t(Fm))))              # 5 x 5 joint probabilities
  u <- cumsum(pi_) - pi_ / 2                # mid-rank scores in [0,1]
  v <- cumsum(pj)  - pj  / 2
  cv <- sum(cell * outer(u, v)) - 0.25
  cv / sqrt((sum(pi_ * u^2) - 0.25) * (sum(pj * v^2) - 0.25))
}

# Latent correlation matrix that reproduces the target Spearman matrix ----
Rp <- diag(17)
for (a in 1:16) for (b in (a + 1):17) {
  f <- function(r) spear_disc(r, P[a, ], P[b, ], tau[[a]], tau[[b]]) - Rs[a, b]
  Rp[a, b] <- Rp[b, a] <- uniroot(f, c(-0.999, 0.999), tol = 1e-6)$root
}
Rp <- as.matrix(nearPD(Rp, corr = TRUE)$mat)
dimnames(Rp) <- list(items, items)

# Simulate data ----
sim_ptsd <- function(n, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  z <- mvrnorm(n, rep(0, 17), Rp)
  out <- sapply(1:17, function(j) 1 + findInterval(z[, j], tau[[j]]))
  colnames(out) <- items
  as.data.frame(out)
}

dat <- sim_ptsd(10000, seed = 1)

# Check accuracy of simulated data ----

# mean, sd, skew, kurtosis
chk <- data.frame(m, mean = colMeans(dat), s, sd = apply(dat, 2, sd),
                  skew, sk = apply(dat, 2, skewness, type = 1),
                  kurt, ku = apply(dat, 2, kurtosis, type = 1))
round(chk, 2)
# spearman correlations
max(abs(cor(dat, method = "spearman") - Rs))

# Save data ----
write.csv(dat, file = "example_simulated_pcl17.csv", row.names = F)
