# censored analysis applied to clean.csv using survival analysis for the SaV data

# Libraries to load for initial script
library(ggfortify)
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality
library(purrr) # for mapping iteratively 
library(ggplot2)

# source user defined functions
source('scripts/custom_functions.R')

#load cleaned dataset
clean <- read_csv("data/clean.csv") 

# no groups available for ROS so must split variables by variabel
list2env(split(clean, clean$variable), envir = .GlobalEnv)

# prepare data for use in in survival functions, status and interval censoring are coded differently
# 2 status left censored
# 1 event or detected value
SaV_surv <- SaV %>% 
  mutate(status= ifelse(status==TRUE, 2,1)) %>% 
  mutate(left= ifelse(left==0,NA,left))%>% 
  mutate(treatment = as.factor(treatment) )

# change this formula if you wish to review left or interval censoring limits for values between LOQ and LOD. 
# formula below for interval data
# SaVt_surv <- survfit(Surv(SaV_surv$left, SaV_surv$right, type= "interval2")
#                      ~ SaV_surv$treatment)

# formula below for left censor data, use column 'right' as censor true values here are below set number
library(survival)  # for survival fitting functions
SaVt_surv <- survfit(Surv(SaV_surv$right, SaV_surv$status) ~SaV_surv$treatment)

# Can only use in right or left censor data

# cox proportional hazarsa model estimate
# Regression model for assoiation between 'time' and specific covariate
# works for categorical and numeircal covariates and can assess impact of several factors on 'survival time'
SaV_cox <- survival::coxph(Surv(SaV_surv$right, SaV_surv$status) ~ SaV_surv$treatment, data= SaV_surv)
results_coxph <- summary(SaV_cox)
SaV_cox_fit <- survfit(SaV_cox)
SaV_cox_p <- autoplot(SaV_cox_fit)

# aalen additive regression model for censored data? 
SaV_aareg <- survival::aareg(Surv(SaV_surv$right, SaV_surv$status) ~ SaV_surv$treatment,
                           data= SaV_surv)

SaV_aareg_p <-autoplot(aareg(Surv(right, status) ~ treatment, data = SaV_surv))

# kaplan meirplot of total SaV data
library(survminer)
SaV_KM_p <- plot_surv(SaVt_surv, SaV_surv) 

library(gridExtra)# to save combined plots using arrangeGrob
png("figures/SaV_coxph_aareg.png")
SaV1 <- arrangeGrob(SaV_cox_p,SaV_aareg_p)
grid::grid.draw(SaV1)
dev.off()

png("figures/SaV_KM.png")
p1 <- SaV_KM_p$plot
p2 <- SaV_KM_p$table
SaV2 <- arrangeGrob(p1, p2,nrow =2, ncol = 1, heights=c(3/4, 1/4))
grid::grid.draw(SaV2)
dev.off()
