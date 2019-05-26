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

################################################################################################
# MAXIMUM LIKELIHOOD ESTIMATION LNORM

# create censor groups
# use right column, as left censor means any value less than stated value
library(NADA)

# split each virus by treatment group aka, production area or end product
library(rlist)
SaV_list <-  setNames(split(SaV, SaV$treatment), paste0("SaV", unique(SaV$treatment))) %>% 
             rlist::list.append(SaV) %>% 
              set_names( c('SaV_pa', 'SaV_ep','SaV_t'))
NoV_GI_list <- setNames(split(NoV_GI, NoV_GI$treatment), paste0("NoV_GI", unique(NoV_GI$treatment))) %>% 
                rlist::list.append(NoV_GI) %>% 
                set_names( c('NoV_GI_pa', 'NoV_GI_ep','NoV_GI_t'))
NoV_GII_list <- setNames(split(NoV_GII, NoV_GII$treatment), paste0("NoV_GII", unique(NoV_GII$treatment))) %>% 
                rlist::list.append(NoV_GII) %>% 
                set_names( c('NoV_GII_pa', 'NoV_GII_ep','NoV_GII_t'))

#  apply MLE lognormal for each virus group and parametric test between variables in treatment groups
SaV_MLE <- SaV_list %>% lapply(nada_mle)
GI_MLE <- NoV_GI_list %>% lapply(nada_mle)
GII_MLE <-  NoV_GII_list %>% lapply(nada_mle)
PA_MLE <- with(PA,cenmle(PA$right, PA$status, PA$variable, conf.int=0.95),dist="lognormal")
t_MLE <- with(clean,cenmle(clean$right, clean$status, clean$variable, conf.int=0.95),dist="lognormal")

# parameter estiamtes for MLE models and PA, total datasets summary results
SaV_mle_results <- mle_results(SaV_MLE)  %>% lapply(as.data.frame)
GI_mle_results <- mle_results(GI_MLE) %>% lapply(as.data.frame)
GII_mle_results <- mle_results(GII_MLE) %>% lapply(as.data.frame)
sink("results/pa_mle.txt")
print(summary(PA_MLE))
sink()
sink("results/total_mle.txt")
print(summary(t_MLE))
sink()

# Add mle results to xls files 
mle_to_xls(SaV_mle_results,"results/sav_mle.xlsx")
mle_to_xls(GI_mle_results,"results/NoV_GI_mle.xlsx")
mle_to_xls(GII_mle_results,"results/NoV_GII_mle.xlsx")

# Add mle parametric group results to csv files
write.table(pa_mle_results, file =  "results/pa_mle.txt")
capture.output(pa_mle_results, "results/pa_mle.txt")
dput(t_mle_results, "results/total_mle.txt", control="all")

############################################################################################################
# ROS robust regression order statistics 

#  create nada datasets for each virus
SaV_nada <-  SaV_list %>%  lapply(nada_cen)
GI_nada <- NoV_GI_list %>% lapply(nada_cen)
GII_nada <-  NoV_GII_list %>% lapply(nada_cen)

#  apply robust regression on order statistics for each virus
SaV_ROS <- SaV_list %>% lapply(nada_ros)
GI_ROS <- NoV_GI_list %>% lapply(nada_ros)
GII_ROS <-  NoV_GII_list %>% lapply(nada_ros)

# Using results of ROS to calculate the geometric mean, median and maximum for all products
library(psych)

# simplify arguement important to output list of dataframes
ros_results <- mapply(ROS_comb_results,SaV_ROS, GI_ROS, GII_ROS, SIMPLIFY = F)

# set names of lists in ros_results
names(ros_results) <- c('production area', 'end product', 'total')

# Create a sheet in that workbook to contain the ROS descp stats
library(rJava)
library(xlsx)
template_wb <- loadWorkbook(file = "results/sav_summary.xlsx")
sheet2 <- createSheet(template_wb, sheetName = "ros_results")

# Add table : add a data frame
xlsx::addDataFrame(ros_results$`production area`, sheet2, startRow=3, startColumn=1)
xlsx::addDataFrame(ros_results$`end product`, sheet2, startRow=3, startColumn=7)
xlsx::addDataFrame(ros_results$total, sheet2, startRow=3, startColumn=13)

# save the workbook to an Excel file
saveWorkbook(template_wb, 'results/sav_summary.xlsx')