# censored analysis applied to clean.csv using survival analysis for the GII data

# Libraries to load for initial script
library(ggfortify)
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality
library(purrr) # for mapping iteratively 
library(ggplot2)

#load cleaned dataset
clean <- read_csv("data/clean.csv") 

# no groups available for ROS so must split variables by variabel
list2env(split(clean, clean$variable), envir = .GlobalEnv)

# prepare data for use in in survival functions, status and interval censoring are coded differently
# 2 status left censored
# 1 event or detected value
GII_surv <- NoV_GII %>% 
  mutate(status= ifelse(status==TRUE, 2,1)) %>% 
  mutate(left= ifelse(left==0,NA,left))%>% 
  mutate(treatment = as.factor(treatment) )

# formula below for left censor data, use column 'right' as censor true values here are below set number
library(survival)  # for survival fitting functions
GIIt_surv <- survfit(Surv(GII_surv$right, GII_surv$status) ~GII_surv$treatment)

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
GII_cox <- survival::coxph(Surv(GII_surv$right,GII_surv$status) ~ GII_surv$treatment, data= GII_surv)
results_coxph <- summary(GII_cox)
GII_cox_fit <- survfit(GII_cox)
GII_cox_p <- autoplot(GII_cox_fit)

# aalen additive regression model for censored data? 
GII_aareg <- survival::aareg(Surv(GII_surv$right,GII_surv$status) ~ GII_surv$treatment,
                             data= GII_surv)

GII_aareg_p <-autoplot(aareg(Surv(right, status) ~ treatment, data =GII_surv))

# kaplan meirplot of total SaV data
library(survminer)
GII_KM_p <- plot_surv(GIIt_surv,GII_surv) 

library(gridExtra)# to save combined plots using arrangeGrob
png("figures/GII_coxph_aareg.png")
GII1 <- arrangeGrob(GII_cox_p,GII_aareg_p)
grid::grid.draw(GII1)
dev.off()

png("figures/GII_KM.png")
p1 <- GII_KM_p$plot
p2 <- GII_KM_p$table
GII2 <- arrangeGrob(p1, p2,nrow =2, ncol = 1, heights=c(3/4, 1/4))
grid::grid.draw(GII2)
dev.off()
