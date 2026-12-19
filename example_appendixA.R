# PPNC Example Appendix A: Two-Factor Science Attitude Scale

# Source custom functions ----
r_files <- list.files(path = "R", pattern = "\\.R$", full.names = TRUE)
sapply(r_files, source)

# Load packages ----
library(blavaan)

# Get data, make numeric, simplify column names ----
data(Science, package = "ltm")
Science[] <- lapply(Science, as.integer)
colnames(Science) <- paste0("y", 1:7)

# Specify models ----
Science_model1 <- ' 
pos =~ y1 + y3 + y4 +y7 
neg =~ y2 + y5 + y6'

Science_model2<- ' 
pos =~ y1 + y3 + y4 +y7 
neg =~ y2 + y5 + y6

y1 ~~ y7'

# Split data in equal parts ----
# note that this sample is already small so parts will be very small!
# Check that y_out <= y_in for posterior predictive checks
set.seed(123)
n   <- nrow(Science)
grp <- sample(cut(seq_len(n), breaks = n * c(0, 1/3, 2/3, 1), labels = c("val", "out", "in")))

y_in  <- Science[grp == "in",  ]
y_out <- Science[grp == "out", ]
y_val <- Science[grp == "val", ]

# Fit models to y_in and y_val ----
fitval_simple <- bcfa(Science_model1, data = y_val, 
                      burnin = 5000, sample = 2500, 
                      bcontrol = list(cores = 3))
fitval_RC <- bcfa(Science_model2, data = y_val, 
                  burnin = 5000, sample = 2500,
                  bcontrol = list(cores = 3))

fitin_simple <- bcfa(Science_model1, data = y_in, 
                     burnin = 5000, sample = 2500, 
                     bcontrol = list(cores = 3))
fitin_RC <- bcfa(Science_model2, data = y_in, 
                 burnin = 5000, sample = 2500,
                 bcontrol = list(cores = 3))

# Run ppnc function ----
# By default, function uses chi-square, ll, srmr, and maximum residual diagnostics
# Provide data partitions, lists of models fitted to validation and in-sample data
# Number of replicated datasets for posterior predictive distributions
# Set a seed
# Additional options can be adjusted
Science_ppnc <- ppnc(y_in, y_out, y_val, 
                fitval = list('simple' = fitval_simple, 'RC' = fitval_RC),
                fitin = list('simple' = fitin_simple, 'RC' = fitin_RC),
                nrep = 1000, seed = 42)

# Summary output of PPNC showing PPC results and
# max. KL and KS found for each model pair
summary(Science_ppnc)

# closer look at KL values
Science_ppnc$kl
Science_ppnc$ks

# visualize PPNC for a specific diagnostic
# this function has additional arguments for customization
plot(Science_ppnc, diagnostic = "srmr")


