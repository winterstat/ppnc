# PPNC Example 2: Penn State Worry Questionnaire ----

# Source custom functions ----
r_files <- list.files(path = "R", pattern = "\\.R$", full.names = TRUE)
sapply(r_files, source)

# Load packages ----
library(blavaan)
library(lavaan)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

# Import data ----
# These data can be found here:
# https://osf.io/4b85w
# Citation: Parsons, S., Fox, E., Songco, A., Todorovic, A., & Lim, M. (2022, January 14). 
# Oxford ARC study. https://doi.org/10.17605/OSF.IO/4B85W
pswq <- read.csv("ARC_processed_data_UKonly.csv")

# select baseline measure of adolescents, remove all other variables (current limitation of ppnc function!)
pswq <- pswq %>% filter(redcap_event_name == "baseline" & group == "young person") %>%
  select(starts_with("pswq_c")) %>%
  select(-pswq_complete, -pswq_c_total) %>%
  drop_na()

# Specify models ----
items <- paste0("pswq_c_", 1:14)

# items 2, 7, 9
resid_covar <- '
pswq_c_2 ~~ pswq_c_7 + pswq_c_9
pswq_c_7 ~~ pswq_c_9'

items_f1 <- paste0("pswq_c_", c(1, 3:6, 8, 10:14))
items_f2 <- paste0("pswq_c_", c(2, 7, 9))

model1 <- paste0("f1 =~ ", paste(items, collapse = " + "))
model2 <- paste0(model1,resid_covar)
model3 <- paste0(paste0("f1 =~ ", paste(items_f1, collapse = " + ")),
                 "\n",
                paste0("f2 =~ ", paste(items_f2, collapse = " + ")))

# Check nestedness of models
fit1 <- cfa(model1, data = pswq, std.lv = T)
fit2 <- cfa(model2, data = pswq, std.lv = T)
fit3 <- cfa(model3, data = pswq, std.lv = T)

semTools::net(fit1, fit2, fit3)

# Split data ----
# Check that y_out <= y_in for posterior predictive checks
set.seed(123)
n   <- nrow(pswq)
grp <- sample(cut(seq_len(n), breaks = n * c(0, 1/3, 2/3, 1), labels = c("in", "out", "val")))

y_in  <- pswq[grp == "in",  ]
y_out <- pswq[grp == "out", ]
y_val <- pswq[grp == "val", ]

# Fit models to y_in and y_val ----
fitval_one <- bcfa(model1, data = y_val, 
                   burnin = 2000, sample = 2500, 
                   bcontrol = list(cores = 3))
fitval_two <- bcfa(model2, data = y_val, 
                   burnin = 2000, sample = 2500,
                   bcontrol = list(cores = 3))
fitval_method <- bcfa(model3, data = y_val, 
                      burnin = 2000, sample = 2500,
                      bcontrol = list(cores = 3))

fitin_one <- bcfa(model1, data = y_in, 
                  burnin = 2000, sample = 2500, 
                  bcontrol = list(cores = 3))
fitin_two <- bcfa(model2, data = y_in, 
                  burnin = 2000, sample = 2500,
                  bcontrol = list(cores = 3))
fitin_method <- bcfa(model3, data = y_in, 
                     burnin = 2000, sample = 2500,
                     bcontrol = list(cores = 3))

# Run ppnc function ----
nc_pswq <- ppnc(x_in, x_out, x_val, 
                fitval = list('1F' = fitval_one, '2F' = fitval_two, 'RC' = fitval_method),
                fitin = list('1F' = fitin_one, '2F' = fitin_two, 'RC' = fitin_method),
                thin = 5, nrep = 1000, seed = 42)


summary(nc_pswq)
nc_pswq$kl
nc_pswq$ks
plot(nc_pswq, diagnostic = "chisq")
plot(nc_pswq, diagnostic = "srmr")