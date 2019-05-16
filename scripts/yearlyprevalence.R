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
clean <- read_csv("data/clean.csv")  %>% 
         mutate(positive= as.logical(positive))

# no groups available for ROS so must split variables by variable
list2env(split(clean, clean$variable), envir = .GlobalEnv)

# split each virus by treatment group aka, production area or end product
setNames(split(SaV, SaV$treatment), paste0("SaV", unique(SaV$treatment))) %>% 
              list2env( globalenv())

SaV_prev <-  list(SaV, SaV0, SaV1) %>% 
             lapply(sav_prevalence) %>%
             dplyr::bind_rows(.id = "treatment") 

setNames(split(NoV_GI, NoV_GI$treatment), paste0("NoV_GI", unique(NoV_GI$treatment))) %>% 
                list2env( globalenv())
GI_prev <- list(NoV_GI, NoV_GI0, NoV_GI1) %>% 
  lapply(nov_prevalence)%>%
  dplyr::bind_rows(.id = "treatment")

setNames(split(NoV_GII, NoV_GII$treatment), paste0("NoV_GII", unique(NoV_GII$treatment))) %>% 
  list2env( globalenv())
GII_prev <- list(NoV_GII, NoV_GII0, NoV_GII1) %>% 
  lapply(nov_prevalence)%>%
  dplyr::bind_rows(.id = "treatment")

#  now lets add all of this data to an excel workbook
library(xlsx)
wb<-createWorkbook(type="xlsx")

# Create a new sheet in the workbook
filename <- "results/sav_summary.xlsx"
wb <- createWorkbook(type="xlsx")

# Create a sheet in that workbook to contain the data table
sheet <- createSheet(wb, sheetName = "prevalence")

# Add tables
xlsx::addDataFrame(SaV_prev, sheet, startRow=3, startColumn=1)

addDataFrame(GI_prev, sheet, startRow=3, startColumn=8)

addDataFrame(GII_prev, sheet, startRow=3, startColumn=16)

# save the workbook to an Excel file
saveWorkbook(wb, filename)
