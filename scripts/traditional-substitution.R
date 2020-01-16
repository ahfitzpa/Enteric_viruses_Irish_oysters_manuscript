# Traditional substitution methods
# load relevant library 
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality

# source user defined functions
source('scripts/custom_functions.R')

#****************************************************************************************#
# Load datasets and split into workable datasets
#load cleaned dataset
clean <- read_csv("data/clean.csv") %>% 
  mutate(status = as.logical(as.numeric(status))) %>% 
  mutate(variable= as.factor(variable))  %>% 
  mutate(treatment = ifelse(treatment  == 0, 'PA', 'EP'))

# Split by variable or treatment group, i.e. virus or intervention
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

#****************************************************************************************#
# Substitute 1/2 detection limit
# Right censored data is already set to DL
SaV_half <- lapply(SaV_list, sav_sub_half)
NoV_gi_half <- lapply(NoV_GI_list, nov_sub_half)
NoV_gii_half <- lapply(NoV_GII_list, nov_sub_half)

#summary statistics
library(psych)
SaVhalf_sum  <- lapply(SaV_half,describe) %>% lapply(.,slice, 13)  %>% 
  set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
NoVgi_half_sum  <- lapply(NoV_gi_half,describe) %>% lapply(.,slice, 13)%>% 
  set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
NoVgii_half_sum  <- lapply(NoV_gii_half,describe) %>% lapply(.,slice, 13)%>% 
  set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_trad_subs  <- rbind(SaVhalf_sum, NoVgi_half_sum, NoVgii_half_sum)
group_names <- attributes(sum_trad_subs[1:9, 0 ])$row.names
library(data.table)
sumpa_trad_subs  <- as_tibble(sum_trad_subs) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

# Add sum_trad_subs objects to excel 
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/tshalf_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "tshalf_sum")

# Add table : add a data frame
xlsx::addDataFrame(sumpa_trad_subs, sheet1)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/tshalf_summary.xlsx')
#****************************************************************************************#
# Substitute random
set.seed(8*3*2016)

# Substitute random detection limit
SaV_random <- lapply(SaV_list, sav_sub_random)
NoV_gi_random <- lapply(NoV_GI_list, nov_sub_random)
NoV_gii_random <- lapply(NoV_GII_list, nov_sub_random)

#summary statistics
library(psych)
SaVrandom_sum  <- lapply(SaV_random,describe) %>% lapply(.,slice, 13)  %>% 
  set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
NoVgi_random_sum  <- lapply(NoV_gi_random,describe) %>% lapply(.,slice, 13)%>% 
  set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
NoVgii_random_sum  <- lapply(NoV_gii_random,describe) %>% lapply(.,slice, 13)%>% 
  set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_random <- rbind(SaVrandom_sum, NoVgi_random_sum, NoVgii_random_sum)
group_names <- attributes(sum_random[1:9, 0 ])$row.names
library(data.table)
sumpa_random  <- as_tibble(sum_random) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

# Add sum random objects to excel 
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/tsrandom_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "tsrandom_sum")

# Add table : add a data frame
xlsx::addDataFrame(sumpa_random , sheet1)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/tsrandom_summary.xlsx')
#****************************************************************************************#
# Substitute detection limit
SaV_dl <- lapply(SaV_list, sav_sub_dl)
NoV_gi_dl <- lapply(NoV_GI_list, nov_sub_dl)
NoV_gii_dl <- lapply(NoV_GII_list, nov_sub_dl)

#summary statistics
library(psych)
SaVdl_sum  <- lapply(SaV_dl,describe) %>% lapply(.,slice, 13)  %>% 
  set_names( c('SaV_ep', 'SaV_pa','SaV_t'))%>% 
  do.call(rbind,.)
NoVgi_dl_sum  <- lapply(NoV_gi_dl,describe) %>% lapply(.,slice, 13)%>% 
  set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))%>% 
  do.call(rbind,.)
NoVgii_dl_sum  <- lapply(NoV_gii_dl,describe) %>% lapply(.,slice, 13)%>% 
  set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))%>% 
  do.call(rbind,.)

# Combine results and pull out only production area due to lower degree of censoring
sum_dl <- rbind(SaVdl_sum, NoVgi_dl_sum, NoVgii_dl_sum)
group_names <- attributes(sum_dl[1:9, 0 ])$row.names
library(data.table)
sumpa_dl  <- as_tibble(sum_dl) %>%
  mutate(group = group_names) %>%
  select(group, everything()) %>%
  filter(str_detect(group, 'pa' ))

# Add sum dl objects to excel 
# Create a sheet in that workbook to contain the KM descp stats
library(rJava)
library(xlsx)
template_wb <-createWorkbook(type="xlsx")
template_wb <- write.xlsx(file = "results/tsDL_summary.xlsx")
sheet1 <- createSheet(template_wb, sheetName = "tsDL_sum")

# Add table : add a data frame
xlsx::addDataFrame(sumpa_dl , sheet1)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/tsDL_summary.xlsx')
