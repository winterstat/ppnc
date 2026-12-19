# Load packages ----
library(blavaan)
library(lavaan)
library(psych)
library(tidyverse)
library(patchwork)

# Import data ----
sim_dat <- read.csv(file = "example_simulated_pcl17.csv")

# Specify models ----
est_ptsd5 <- '
reexp =~ y1 + y2 + y3 + y4 + y5
avoid =~ y6 + y7
numb =~ y8 + y9 + y10 + y11
dysp =~ y12 + y13 + y14 + y15
anx =~ y16 + y17'

est_ptsd4d <- '
reexp =~ y1 + y2 + y3 + y4 + y5
avoid =~ y6 + y7
dysp =~ y8 + y9 + y10 + y11 + y12 + y13 + y14 + y15
anx =~ y16 + y17'

est_ptsd4n <- '
reexp =~ y1 + y2 + y3 + y4 + y5
avoid =~ y6 + y7
numb =~ y8 + y9 + y10 + y11 + y12
anx =~ y13 + y14 + y15 + y16 + y17'

est_ptsd3 <- '
reexp =~ y1 + y2 + y3 + y4 + y5
avoid =~ y6 + y7 + y8 + y9 + y10 + y11 + y12
anx =~ y13 + y14 + y15 + y16 + y17'

# Check model nestedness
fit_ptsd5 <- cfa(est_ptsd5, data = sim_dat, std.lv = T)
fit_ptsd4d <- cfa(est_ptsd4d, data = sim_dat, std.lv = T)
fit_ptsd4n <- cfa(est_ptsd4n, data = sim_dat, std.lv = T)
fit_ptsd3 <- cfa(est_ptsd3, data = sim_dat, std.lv = T)

semTools::net(fit_ptsd5, fit_ptsd4d, fit_ptsd4n, fit_ptsd3)

# Set up custom diagnostics ----
# Set up custom diagnostics
tet <- function(R, q = c(10, 11, 12 ,13)) {
  i <- q[1]; j <- q[2]; k <- q[3]; l <- q[4]
  c(R[i,j]*R[k,l] - R[i,k]*R[j,l],
    R[i,j]*R[k,l] - R[i,l]*R[j,k],
    R[i,k]*R[j,l] - R[i,l]*R[j,k])
}

resid_tetrad_diag <- function(y_new, Sigma_list, q, index) {   # q: 4 item indices
  if (length(unique(q)) != 4) stop("Argument q requires 4 unique item indices.")
  obs_c <- cor(y_new)
  obs_tet <- tet(obs_c, q)
  implied_tet <- rowMeans(vapply(Sigma_list, function(Sg) tet(cov2cor(Sg), q), numeric(3)))
  
  # diagnostic: specific tetrad residual (raw)
  obs_tet[index] - implied_tet[index]
}

crmr_diag <- function(y_new, Sigma_list) {
  R <- cor(y_new)
  lt <- lower.tri(R, diag = FALSE)
  mean(vapply(Sigma_list, 
              function(Sig) sqrt(mean((R - cov2cor(Sig))[lt]^2)), 
              numeric(1)))
}


resid_tetrad <- function(q, index) function(y, prep, S) resid_tetrad_diag(y, S, q = q, index = index)
crmr <- function() function(y, prep, S) crmr_diag(y, S)

# Split data ----
# Check that y_out <= y_in for posterior predictive checks
set.seed(123)
n   <- nrow(sim_dat)
grp <- sample(cut(seq_len(n), breaks = n * c(0, 1/3, 2/3, 1), labels = c("in", "out", "val")))

y_in  <- sim_dat[grp == "in",  ]
y_out <- sim_dat[grp == "out", ]
y_val <- sim_dat[grp == "val", ]

# Fit models to y_in and y_val ----
fitval3 <- bcfa(est_ptsd3, data = y_val, 
                burnin = 2000, sample = 2500, 
                bcontrol = list(cores = 3))
fitval4n <- bcfa(est_ptsd4n, data = y_val, 
                 burnin = 2000, sample = 2500, 
                 bcontrol = list(cores = 3))
fitval4d <- bcfa(est_ptsd4d, data = y_val, 
                 burnin = 2000, sample = 2500, 
                 bcontrol = list(cores = 3))
fitval5 <- bcfa(est_ptsd5, data = y_val, 
                burnin = 2000, sample = 2500,
                bcontrol = list(cores = 3))

fitin3 <- bcfa(est_ptsd3, data = y_in, 
               burnin = 2000, sample = 2500, 
               bcontrol = list(cores = 3))
fitin4n <- bcfa(est_ptsd4n, data = y_in, 
                burnin = 2000, sample = 2500, 
                bcontrol = list(cores = 3))
fitin4d <- bcfa(est_ptsd4d, data = y_in, 
                burnin = 2000, sample = 2500, 
                bcontrol = list(cores = 3))
fitin5 <- bcfa(est_ptsd5, data = y_in, 
               burnin = 2000, sample = 2500,
               bcontrol = list(cores = 3))


# Run ppnc function ----
nc_ptsd <- ppnc(y_in, y_out, y_val, 
                 fitval = list('3F' = fitval3, '4FN' = fitval4n, '4FD' = fitval4d, '5F' = fitval5),
                 fitin = list('3F' = fitin3, '4FN' = fitin4n, '4FD' = fitin4d, '5F' = fitin5),
                 thin = 5, nrep = 1000, seed = 42,
                 extra_diags = list(
                   crmr = crmr(),
                   resid_tetrad = list(fun = resid_tetrad(q = c(10, 11, 12, 14), index = 1), direction = "two.sided")
                 )
                 )

summary(nc_ptsd)
nc_ptsd$kl

plot(nc_ptsd, diagnostic = "crmr", distance = "KS",
     diag_labels = c(crmr = "CRMR"))
plot(nc_ptsd, diagnostic = "resid_tetrad12", distance = "KS",
     diag_labels = c(resid_tetrad12 = "First tetrad residual for items 10, 11, 12, 14")) 