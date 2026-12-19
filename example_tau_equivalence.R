# PPNC Example 1: Tau-equivalence ----

# Source custom functions ----
r_files <- list.files(path = "R", pattern = "\\.R$", full.names = TRUE)
sapply(r_files, source)

# Load packages ----
library(blavaan)
library(lavaan)
library(ggplot2)
library(patchwork)

# Set seed ----

set.seed(11235)

# Estimation Models ----

# congeneric
est_mod <- '
f =~ y1 + y2 + y3 + y4 + y5 + y6'

# tau-equivalent
est_mod2 <- 'f =~ a*y1 + a*y2 + a*y3 + a*y4 + a*y5 + a*y6
f ~~NA*f'


# Scenario 1: Tau-equivalent = true ----
pop_mod1 <- '
f =~ .75*y1 + .75*y2 + .75*y3 + .75*y4 + .75*y5 + .75*y6

f ~~ 1*f

y1 ~~ .4375*y1
y3 ~~ .4375*y3
y6 ~~ .4375*y6
y2 ~~ .4375*y2
y4 ~~ .4375*y4
y5 ~~ .4375*y5'

sim_dat1 <- simulateData(pop_mod1, "cfa", std.lv = T, sample.nobs = 500)

n   <- nrow(sim_dat1)
grp <- sample(cut(seq_len(n), breaks = n * c(0, 0.4, 0.6, 1), labels = c("in", "out", "val")))

x_in1  <- sim_dat1[grp == "in",  ]
x_out1 <- sim_dat1[grp == "out", ]
x_val1 <- sim_dat1[grp == "val", ]


fitval_tau1 <- bcfa(est_mod2, data = x_val1, burnin = 2000, sample = 2500, 
                   bcontrol = list(cores = 3))
fitval_con1 <- bcfa(est_mod, data = x_val1, burnin = 2000, sample = 2500,
                   bcontrol = list(cores = 3))

fitin_tau1 <- bcfa(est_mod2, data = x_in1, burnin = 2000, sample = 2500, 
                  bcontrol = list(cores = 3))
fitin_con1 <- bcfa(est_mod, data = x_in1, burnin = 2000, sample = 2500,
                  bcontrol = list(cores = 3))

# pop model is tau eq (.75 for all), n = 500
nc_taueq1 <- ppnc(x_in1, x_out1, x_val1, 
                 fitval = list('tau-equiv' = fitval_tau1, 'congeneric' = fitval_con1),
                 fitin = list('tau-equiv' = fitin_tau1, 'congeneric' = fitin_con1),
                 thin = 5, nrep = 1000, seed = 42)

summary(nc_taueq1)
nc_taueq1$ks
nc_taueq1$kl
plot(nc_taueq1, diagnostic = "chisq")

# Scenario 2: tau-equivalent is not true ----
set.seed(6603)

pop_mod2 <- '
f =~ .6*y1 + .8*y2 + .5*y3 + .85*y4 + .7*y5 + .75*y6

f ~~ 1*f

y1 ~~ .64*y1
y3 ~~ .75*y3
y6 ~~ .4375*y6
y2 ~~ .36*y2
y4 ~~ .2775*y4
y5 ~~ .51*y5'

sim_dat2 <- simulateData(pop_mod2, "cfa", std.lv = T, sample.nobs = 500)

n   <- nrow(sim_dat2)
grp <- sample(cut(seq_len(n), breaks = n * c(0, 0.4, 0.6, 1), labels = c("in", "out", "val")))

x_in2  <- sim_dat2[grp == "in",  ]
x_out2 <- sim_dat2[grp == "out", ]
x_val2 <- sim_dat2[grp == "val", ]


fitval_tau2 <- bcfa(est_mod2, data = x_val2, burnin = 2000, sample = 2500, 
                    bcontrol = list(cores = 3))
fitval_con2 <- bcfa(est_mod, data = x_val2, burnin = 2000, sample = 2500,
                    bcontrol = list(cores = 3))

fitin_tau2 <- bcfa(est_mod2, data = x_in2, burnin = 2000, sample = 2500, 
                   bcontrol = list(cores = 3))
fitin_con2 <- bcfa(est_mod, data = x_in2, burnin = 2000, sample = 2500,
                   bcontrol = list(cores = 3))

nc_taueq2 <- ppnc(x_in2, x_out2, x_val2, 
                  fitval = list('tau-equiv' = fitval_tau2, 'congeneric' = fitval_con2),
                  fitin = list('tau-equiv' = fitin_tau2, 'congeneric' = fitin_con2),
                  thin = 5, nrep = 1000, seed = 42)

summary(nc_taueq2)
nc_taueq2$ks
nc_taueq2$kl
plot(nc_taueq2, diagnostic = "chisq")