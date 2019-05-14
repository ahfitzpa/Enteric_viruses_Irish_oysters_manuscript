# censored analysis applied to clean.csv using survival analysis for the SaV data

# Libraries to load for initial script
library(ggfortify)
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality
library(purrr) # for mapping iteratively 
library(survival)  # for survival fitting functions
library(survminer) # for plotting survival analysis
library(ggplot2)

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
SaVt_surv <- survfit(Surv(SaV_surv$right, SaV_surv$status) ~SaV_surv$treatment)

# Can only use in right or left censor data
# GGsurv plot with table indicating level of censoring
plot_surv <- function(x,y) {
  ggsurvplot(
    x,                     # survfit object with calculated statistics.
    data = y,             # data used to fit survival curves.
    risk.table = TRUE,       # show risk table.
    pval = TRUE,             # show p-value of log-rank test.
    conf.int = TRUE,         # show confidence intervals for 
    # point estimates of survival curves.
    palette = c("#E7B800", "#2E9FDF"),
    xlim = c(0,1800),         # present narrower X axis, but not affect
    # survival estimates.
    xlab = "gc/g of DT",   # customize X axis label.
    break.time.by = 200,     # break X axis in time intervals by 500.
    ggtheme = theme_light(), # customize plot and risk table with a theme.
    risk.table.y.text.col = T,# colour risk table text annotations.
    risk.table.height = 0.25, # the height of the risk table
    risk.table.y.text = FALSE,# show bars instead of names in text annotations
    # in legend of risk table.
    ncensor.plot = TRUE,      # plot the number of censored subjects at time t
    ncensor.plot.height = 0.25,
    conf.int.style = "step",  # customize style of confidence intervals
    surv.median.line = "hv",  # add the median survival pointer.
    legend.labs = c("Production area", "End Product")   # change legend labels.
  )
}

# cox proportional hazarsa model estimate
# Regression model for assoiation between 'time' and specific covariate
# works for categorical and numeircal covariates and can assess impact of several factors on 'survival time'
SaV_cox <- survival::coxph(Surv(SaV_surv$right, SaV_surv$status) ~ SaV_surv$treatment, data= SaV_surv)
results_coxph <- summary(SaV_cox)
SaV_cox_fit <- survfit(SaV_cox)
library(ggfortify)
SaV_cox_p <- autoplot(SaV_cox_fit)

# aalen additive regression model for censored data? 
SaV_aareg <- survival::aareg(Surv(SaV_surv$right, SaV_surv$status) ~ SaV_surv$treatment,
                           data= SaV_surv)
autoplot(aareg(Surv(right, status) ~ treatment, data = SaV_surv))
SaV_aareg_p<- autoplot(SaV_aareg)

# kaplan meirplot of total SaV data
SaV_KM_p <- plot_surv(SaVt_surv, SaV_surv) 

SaV1 <- ggarrange(SaV_cox_p,SaV_aareg_p, nrow= 2, ncol=1, hjust = -1.5, vjust= 0.8,labels= c("A: coxph", "B: aareg"))
SaV2 <-ggarrange(SaV_KM_p$plot, SaV_KM_p$table, ncol=1, nrow=2,labels= "KM", heights =c(2,0.7), widths = c(3,3))
SaV1
SaV2
