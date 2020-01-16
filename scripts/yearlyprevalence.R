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
         mutate(positive= as.logical(positive)) %>%
         mutate(treatment= ifelse(treatment ==  1, 'EP','PA')) 

# no groups available for ROS so must split variables by variable
list2env(split(clean, clean$variable), envir = .GlobalEnv)

# split each virus by treatment group aka, production area or end product
setNames(split(SaV, SaV$treatment), paste0("SaV", unique(SaV$treatment))) %>% 
              list2env( globalenv())
# Note the prevalence function for SaV uses cbind.fill from rowr, so it fills empty rows with a replication of available row
# So DOUBLE CHECK THE FUNCTION WORKS LINE BY LINE
# In the current script, there are no cases of<163 and >143 for SaV. So all cases are FALSE
SaV_prev <-  list(SaV, SaVPA, SaVEP) %>% 
             lapply(sav_prevalence) %>%
             dplyr::bind_rows(.id = "treatment") 

setNames(split(NoV_GI, NoV_GI$treatment), paste0("NoV_GI", unique(NoV_GI$treatment))) %>% 
                list2env( globalenv())
GI_prev <- list(NoV_GI, NoV_GIPA, NoV_GIEP) %>% 
  lapply(nov_prevalence)%>%
  dplyr::bind_rows(.id = "treatment")

setNames(split(NoV_GII, NoV_GII$treatment), paste0("NoV_GII", unique(NoV_GII$treatment))) %>% 
  list2env( globalenv())
GII_prev <- list(NoV_GII, NoV_GIIPA, NoV_GIIEP) %>% 
  lapply(nov_prevalence)%>%
  dplyr::bind_rows(.id = "treatment")

#  now lets add all of this data to an excel workbook
library(xlsx)
wb<-createWorkbook(type="xlsx")

# Create a new sheet in the workbook
filename <- "results/summary.xlsx"
wb <- createWorkbook(type="xlsx")

# Create a sheet in that workbook to contain the data table
sheet1 <- createSheet(wb, sheetName = "SaVprevalence")
sheet2 <- createSheet(wb, sheetName = "GIprevalence")
sheet3 <- createSheet(wb, sheetName = "GIIprevalence")

# Add tables
xlsx::addDataFrame(SaV_prev, sheet1)

addDataFrame(GI_prev, sheet2)

addDataFrame(GII_prev, sheet3)

# save the workbook to an Excel file
saveWorkbook(wb, filename)

# Remember looking at results, 
#1 Total samples
#2 Production area
#3 End Product

# For looking at these results in graph format. Rearrange and create comparison plot
filename <- "results/loq_lod.xlsx"
wb<-createWorkbook(type="xlsx")
sheet1 <- createSheet(wb, sheetName = "loq_lod")

# Rearrange data
overall <-do.call(cbind, list(SaV_prev=SaV_prev,GI_prev =GI_prev, GII_prev=GII_prev))
library(reshape)
loq_lod <- overall %>% melt(id=(c("SaV_prev.treatment", "SaV_prev.positive")))%>%
  separate(variable, c("virus","measure"), "_prev.")%>%
  select(-SaV_prev.positive)%>%
  dplyr::rename(treatment=SaV_prev.treatment)%>%
  dplyr::rename(percent=value)%>%
  dplyr::filter(percent != TRUE)%>%
  dplyr::filter(measure != 'treatment')%>%
  mutate(treatment= ifelse(treatment ==  1, 'Total',ifelse( treatment== 2,'PA', 'EP')))%>%
  mutate(percent= as.numeric(percent)) %>%
  dplyr::arrange(virus)
xlsx::addDataFrame(loq_lod, sheet1)
saveWorkbook(wb, filename)

# Load file and remove measurements irrelevant for plot
library(readxl)
library(dplyr)
library(magrittr)
library(tidyverse)
com_LOQ_LOD <-  read.xlsx('results/loq_lod.xlsx', sheetIndex = 1)%>%
                dplyr::filter(measure != 'prevalence') %>%
                dplyr::filter(measure !='censored') %>%
                mutate(as.numeric(percent))

# Create plot to compare percentage of samples above and below limits of method
library(ggplot2)
library(ggsci)
plot1<-  ggplot(com_LOQ_LOD, aes(x = treatment, y = percent , fill =measure, colour = treatment)) +
  geom_bar(position = "dodge", stat = 'identity') +
  scale_x_discrete(drop=FALSE) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))  + 
  scale_color_nejm() +
  scale_fill_grey() +
  guides(color = FALSE) +
  facet_wrap(~virus)

ggsave("figures/loq_lod.png",plot1, width = 4, height = 4)

                