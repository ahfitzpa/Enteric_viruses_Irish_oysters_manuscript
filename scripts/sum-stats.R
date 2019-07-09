# Descriptive and Summary statistics

# Calculate summary statistics

# load necessary libraries
library(tidyverse)
library(magrittr)
library(dplyr)


# source user defined functions
source('scripts/custom_functions.R')

############################################################################################################
#load cleaned dataset
clean <- read_csv("data/clean.csv") %>% 
  mutate(status = as.logical(as.numeric(status))) %>% 
  mutate(variable= as.factor(variable))  %>% 
  mutate(treatment = ifelse(treatment  == 0, 'PA', 'EP'))

# no groups available for ROS/MLE so must split variables by variable
list2env(split(clean, clean$variable), envir = .GlobalEnv)
list2env(split(clean, clean$treatment), envir = .GlobalEnv)

# split each virus by treatment group aka, production area or end product
library(rlist)
SaV_list <-  setNames(split(SaV, SaV$treatment), paste0("SaV", unique(SaV$treatment))) %>% 
  rlist::list.append(SaV) %>% 
  set_names( c('SaV_ep', 'SaV_pa','SaV_t'))
NoV_GI_list <- setNames(split(NoV_GI, NoV_GI$treatment), paste0("NoV_GI", unique(NoV_GI$treatment))) %>% 
  rlist::list.append(NoV_GI) %>% 
  set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))
NoV_GII_list <- setNames(split(NoV_GII, NoV_GII$treatment), paste0("NoV_GII", unique(NoV_GII$treatment))) %>% 
  rlist::list.append(NoV_GII) %>% 
  set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))

############################################################################################################
# MAXIMUM LIKELIHOOD ESTIMATION LNORM AND GAMMA FOR SaV using EnvStats

#  apply MLE lognormal or gamma for each virus group 
SaV_MLE <- SaV_list %>% lapply(sav_envstats_mle)
GI_MLE <- NoV_GI_list %>% lapply(nov_envstats_mle)
GII_MLE <-  NoV_GII_list %>% lapply(nov_envstats_mle)

# parameter estiamtes for MLE models and PA, total datasets summary results
#  RESULTS order end product, production area and total
SaV_mle_results <- mle_results_envstats(SaV_MLE)
GI_mle_results <- mle_results_envstats(GI_MLE)
GII_mle_results <-  mle_results_envstats(GII_MLE)

# Add mle objects to txt files 
sink("results/sav_mle.txt")
print(SaV_MLE)
sink()

sink("results/NoV_GI_mle.txt")
print(GI_MLE)
sink()

sink("results/NoV_GII_mle.txt")
print(GII_MLE)
sink()
