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
# Using results of MLE to output the LCL and UCL for mean

# parameter estiamtes for MLE models and PA, total datasets summary results
#  RESULTS order end product, production area and total
SaV_mle_results <- results_envstats(SaV_MLE)%>% 
  lapply(setNames, paste0(c("n","perc_cens", "mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GI_mle_results <- results_envstats(GI_MLE)%>% 
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GII_mle_results <-  results_envstats(GII_MLE)%>%
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))

# output estimates 
options(digits=2)
options(scipen = 999)
sum_sav_mle <- SaV_mle_results  %>% set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
               do.call(rbind,.)
sum_gi_mle <- GI_mle_results%>% set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
              do.call(rbind,.)
sum_gii_mle <- GII_mle_results %>% set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
               do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_mle  <- rbind(sum_sav_mle,sum_gi_mle,sum_gii_mle)
group_names <- attributes(sum_mle[1:9, 0 ])$dimnames[[1]]
library(data.table)
sum_pa_mle <- as_tibble(sum_mle) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))
        
# Add mle_pa objects to excel file
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/MLEpa_EnvStats_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "mle_sum")

# Add table : add a data frame
xlsx::addDataFrame(sum_pa_mle, sheet1)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/MLE_pa_summary.xlsx')
#****************************************************************************************#
#  apply ROS lognormal for each virus group, rROS,ci.method='bootstrap'
SaV_ROS <- SaV_list %>% lapply(sav_envstats_ros)
GI_ROS <- NoV_GI_list %>% lapply(nov_envstats_ros)
GII_ROS <-  NoV_GII_list %>% lapply(nov_envstats_ros)

# parameter estiamtes for rROS models and PA, total datasets summary results
#  RESULTS order end product, production area and total
SaV_ros_results <- results_envstats(SaV_ROS)%>% 
  lapply(setNames, paste0(c("n","perc_cens", "mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GI_ros_results <- results_envstats(GI_ROS)%>% 
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))
GII_ros_results <- results_envstats(GII_ROS)%>%
  lapply(setNames, paste0(c("n","perc_cens","mean","cv","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL")))

# output estimates 
options(digits=2)
options(scipen = 999)
sum_sav_ros <- SaV_ros_results  %>% set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
sum_gi_ros <- GI_ros_results%>% set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
sum_gii_ros <- GII_ros_results %>% set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_ros <- rbind(sum_sav_ros,sum_gi_ros,sum_gii_ros)
group_names <- attributes(sum_ros[1:9, 0 ])$dimnames[[1]]
library(data.table)
sum_pa_ros <- as_tibble(sum_ros) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

# Add ros_pa objects to excel file
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/rROSpa_EnvStats_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "rROS_sum")

# Add table : add a data frame
xlsx::addDataFrame(sum_pa_ros, sheet1)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/rROS_pa_summary.xlsx')

#****************************************************************************************#
# Apply KM Method from EnvStats
#  apply kaplan-meier for each virus group,ci.method='bootstrap'
SaV_KM <- SaV_list %>% lapply(envstats_km)
GI_KM <- NoV_GI_list %>% lapply(envstats_km)
GII_KM <-  NoV_GII_list %>% lapply(envstats_km)

# parameter estiamtes for KM models, total datasets summary results
#  RESULTS order end product, production area and total
SaV_km_results <- results_envstats(SaV_KM)%>% 
  lapply(setNames,
  paste0(c("n","perc_cens","mean","sd","se.mean","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL","t.LCL","t.UCL")))
GI_km_results <- results_envstats(GI_KM)%>% 
  lapply(setNames,
  paste0(c("n","perc_cens","mean","sd","se.mean","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL","t.LCL","t.UCL")))
GII_km_results <- results_envstats(GII_KM)%>%
  lapply(setNames,
  paste0(c("n","perc_cens","mean","sd","se.mean","Pct.LCL","Pct.UCL","BCa.LCL","BCa.UCL","t.LCL","t.UCL")))

# output estimates 
options(digits=2)
options(scipen = 999)
sum_sav_km <- SaV_km_results  %>% set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
sum_gi_km <- GI_km_results%>% set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
sum_gii_km <- GII_km_results %>% set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_km <- rbind(sum_sav_km,sum_gi_km,sum_gii_km)
group_names <- attributes(sum_km[1:9, 0 ])$dimnames[[1]]
library(data.table)
sum_pa_km <- as_tibble(sum_km) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

# Add km_pa objects to excel file
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/KMpa_EnvStats_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "KM_EnvStats_sum")

# Add table : add a data frame
xlsx::addDataFrame(sum_pa_km, sheet1)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/KMpa_EnvStats_summary.xlsx')

