# Summary statistics

# Calculate summary statistics using MLE, KM and rROS from EnvStats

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

#  apply MLE lognormal or gamma for each virus group, using alt formula and quantile function
SaV_MLE_alt <- SaV_list %>% lapply(sav_envstats_mle_alt)
SaV_MLE <- quantiles_env_mle(SaV_list, env_q10_mle, env_q90_mle)
GI_MLE_alt <- NoV_GI_list %>% lapply(nov_envstats_mle_alt)
GI_MLE <- quantiles_env_mle(NoV_GI_list, env_q10_mle, env_q90_mle)
GII_MLE_alt <-  NoV_GII_list %>% lapply(nov_envstats_mle_alt)
GII_MLE <-  quantiles_env_mle(NoV_GII_list, env_q10_mle, env_q90_mle)

# Using results of MLE to output the LCL and UCL for mean
# parameter estiamtes for MLE models and PA, total datasets summary results
#  RESULTS order end product, production area and total
# Need to generate shape parameters and mean/cv estimates in order to obtain quantiles and UCL/LCL mean
SaV_mle_alt <- results_envstats(SaV_MLE_alt)%>% 
  lapply(setNames, paste0(c("n","perc_cens", "mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GI_mle_alt <- results_envstats(GI_MLE_alt)%>% 
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GII_mle_alt <-  results_envstats(GII_MLE_alt)%>%
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))

# output estimates 
options(digits=2)
options(scipen = 999)
sum_sav_mle <- SaV_mle_alt  %>% set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
               do.call(rbind,.)
sum_gi_mle <- GI_mle_alt %>% set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
              do.call(rbind,.)
sum_gii_mle <- GII_mle_alt %>% set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
               do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_mle_alt  <- rbind(sum_sav_mle,sum_gi_mle,sum_gii_mle)
group_names_alt <- attributes(sum_mle_alt[1:9, 0 ])$dimnames[[1]]
library(data.table)
sum_pa_mle_alt <- as_tibble(sum_mle_alt) %>%
  mutate(group = group_names_alt) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

sum_mle  <- do.call (rbind, list(SaV_MLE =SaV_MLE,GI_MLE=GI_MLE ,GII_MLE=GII_MLE))
group_names <- attributes(sum_mle)$row.names
sum_pa_mle <- as_tibble(sum_mle) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))%>%
  separate(group, into=c('virus', 'quantile'), sep = "\\.")%>%
  pivot_wider(names_from = quantile, values_from = c(quantile_value, LCL, UCL))
         
total_mle <- do.call(cbind,list(sum_pa_mle_alt,sum_pa_mle))  

 # Add mle_pa objects to excel file
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/MLEpa_EnvStats_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "mle_sum")
# Add table : add a data frame
xlsx::addDataFrame(total_mle, sheet1)
# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/MLEpa_EnvStats_summary.xlsx')
#****************************************************************************************#
#  apply ROS lognormal for each virus group, rROS,ci.method='bootstrap'
SaV_ROS_alt <- SaV_list %>% lapply(sav_envstats_ros)
SaV_ROS <- quantiles_env_mle(SaV_list, env_q10_rROS, env_q90_rROS)
GI_ROS_alt <- NoV_GI_list %>% lapply(nov_envstats_ros)
GI_ROS <- quantiles_env_mle(NoV_GI_list , env_q10_rROS, env_q90_rROS)
GII_ROS_alt <-  NoV_GII_list %>% lapply(nov_envstats_ros)
GII_ROS <- quantiles_env_mle(NoV_GII_list, env_q10_rROS, env_q90_rROS)

# parameter estiamtes for rROS models and PA, total datasets summary results
#  RESULTS order end product, production area and total
SaV_ros_alt <- results_envstats(SaV_ROS_alt)%>% 
  lapply(setNames, paste0(c("n","perc_cens", "mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GI_ros_alt <- results_envstats(GI_ROS_alt)%>% 
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GII_ros_alt <- results_envstats(GII_ROS_alt)%>%
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))

# output estimates 
options(digits=2)
options(scipen = 999)
sum_sav_ros <- SaV_ros_alt  %>% set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
sum_gi_ros <- GI_ros_alt %>% set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
sum_gii_ros <- GII_ros_alt %>% set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_ros_alt <- rbind(sum_sav_ros,sum_gi_ros,sum_gii_ros)
group_names <- attributes(sum_ros_alt[1:9, 0 ])$dimnames[[1]]
library(data.table)
sum_pa_ros_alt <- as_tibble(sum_ros_alt) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

sum_ros  <- do.call(rbind, list(SaV_ROS =SaV_ROS,GI_ROS=GI_ROS ,GII_ROS=GII_ROS))
group_names <- attributes(sum_ros)$row.names
sum_pa_ros <- as_tibble(sum_ros) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))%>%
  separate(group, into=c('virus', 'quantile'), sep = "\\.")%>%
  pivot_wider(names_from = quantile, values_from = c(quantile_value, LCL, UCL))

total_ros <- do.call(cbind,list(sum_pa_ros_alt,sum_pa_ros )) 
# Add ros_pa objects to excel file
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/rROSpa_EnvStats_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "rROS_sum")
# Add table : add a data frame
xlsx::addDataFrame(total_ros, sheet1)
# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/rROSpa_EnvStats_summary.xlsx')

#****************************************************************************************#
# Apply KM Method from EnvStats
#  apply kaplan-meier for each virus group,ci.method='bootstrap'
# Can't input censored inputs into eqnpar so must use detected values... bear in mind for comparison
SaV_KM_alt <- SaV_list %>% lapply(envstats_km)
SaV_KM <- quantiles_env_mle(SaV_list, env_q10_km, env_q90_km)
GI_KM_alt <- NoV_GI_list %>% lapply(envstats_km)
GI_KM <-quantiles_env_mle(NoV_GI_list, env_q10_km, env_q90_km)
GII_KM_alt <-  NoV_GII_list %>% lapply(envstats_km)
GII_KM <- quantiles_env_mle(NoV_GII_list, env_q10_km, env_q90_km)

# parameter estiamtes for KM models, total datasets summary results
#  RESULTS order end product, production area and total
SaV_km_alt <- km_envstats(SaV_KM_alt)%>% 
  lapply(setNames,
  paste0(c("n","perc_cens","mean","sd","se.mean",'cv', "Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL","t.LCL","t.UCL")))
GI_km_alt <- km_envstats(GI_KM_alt)%>% 
  lapply(setNames,
  paste0(c("n","perc_cens","mean","sd","se.mean",'cv',"Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL","t.LCL","t.UCL")))
GII_km_alt <- km_envstats(GII_KM_alt)%>%
  lapply(setNames,
  paste0(c("n","perc_cens","mean","sd","se.mean",'cv',"Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL","t.LCL","t.UCL")))

# output estimates 
options(digits=2)
options(scipen = 999)
sum_sav_km <- SaV_km_alt  %>% set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
sum_gi_km <- GI_km_alt%>% set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
sum_gii_km <- GII_km_alt %>% set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_km_alt <- rbind(sum_sav_km,sum_gi_km,sum_gii_km)
group_names <- attributes(sum_km_alt[1:9, 0 ])$dimnames[[1]]
library(data.table)
sum_pa_km_alt <- as_tibble(sum_km_alt) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

sum_km  <- do.call (rbind, list(SaV_KM =SaV_KM,GI_KM=GI_KM ,GII_KM=GII_KM))
group_names <- attributes(sum_km)$row.names
sum_pa_km <- as_tibble(sum_km) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))%>%
  separate(group, into=c('virus', 'quantile'), sep = "\\.")%>%
  pivot_wider(names_from = quantile, values_from = c(quantile_value, LCL, UCL))

total_km <- do.call(cbind, list(sum_pa_km_alt,sum_pa_km))   

# Add km_pa objects to excel file
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/KMpa_EnvStats_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "KM_EnvStats_sum")
# Add table : add a data frame
xlsx::addDataFrame(total_km, sheet1)
# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/KMpa_EnvStats_summary.xlsx')

