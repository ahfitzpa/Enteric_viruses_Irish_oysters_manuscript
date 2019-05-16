# Descriptive and Summary statistics

##  Calculate prevalence

# load necessary libraries
library(tidyverse)
library(dplyr)
library(magrittr)

# source user defined functions
source('scripts/custom_functions.R')

############################################################################################################
#load cleaned dataset
clean <- read_csv("data/clean.csv") 

# no groups available for ROS so must split variables by variable
list2env(split(clean, clean$variable), envir = .GlobalEnv)

SaV_prev <- SaV_df %>% 
  lapply(sav_prevalence) %>%
  dplyr::bind_rows(.id = "treatment") 

GI_df <- list(GI_t, GI_pa,GI_ep) 
GI_prev <- GI_df %>% 
  lapply(nov_prevalence) %>%
  dplyr::bind_rows(.id = "treatment")

GII_df <- list(GII_t, GII_pa, GII_ep) 
GII_prev <- GII_df %>% 
  lapply(nov_prevalence) %>%
  dplyr::bind_rows(.id = "treatment")

#  now lets add all of this data to an excel workbook
wb<-createWorkbook(type="xlsx")

# Create a new sheet in the workbook
filename <- "sav_summary.xlsx"
wb <- createWorkbook(type="xlsx")

# Create a sheet in that workbook to contain the data table
sheet <- createSheet(wb, sheetName = "prevalence")

# Add tables
xlsx::addDataFrame(SaV_prev, sheet, startRow=3, startColumn=1)

addDataFrame(GI_prev, sheet, startRow=3, startColumn=8)

addDataFrame(GII_prev, sheet, startRow=3, startColumn=16)