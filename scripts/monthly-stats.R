# Descriptive and Summary statistics

# Calculate monthly prevalence and summary statitistics

# load necessary libraries
library(tidyverse)
library(broom)
library(dplyr)
library(magrittr)

# source user defined functions
source('scripts/custom_functions.R')

############################################################################################################
#load cleaned dataset
clean <- read_csv("data/clean.csv") %>% 
  mutate(status = as.logical(as.numeric(status))) %>% 
  mutate(variable= as.factor(variable))  %>% 
  mutate(treatment = ifelse(treatment  == 0, 'PA', 'EP'))

# no groups available for ROS so must split variables by variable
list2env(split(clean, clean$variable), envir = .GlobalEnv)

# First load dataset grouped by prevalence, date and variable =virus
library(zoo)
monthly_prev <- clean %>%
 mutate(date = zoo::as.yearmon(date)) %>%  
  mutate(treatment = as.factor(treatment))%>%
  dplyr::group_by(date,variable,positive,treatment) %>%
  summarise (n = n()) %>%
  mutate(freq = n / sum(n)) %>%  
  ungroup()

# check geometric mean, mean,median every month
# need to work with NADA modelled dataset
# recreate monthly but group by date and variable =virus and treatment

# apply function to ros_month to make dataframe containing modeled data for each month
library(NADA)

  monthly_MLE<- clean %>% 
    mutate(date = zoo::as.yearmon(date)) %>%  
    mutate(variable = as.factor(variable)) %>%
    mutate(treatment = as.factor(treatment)) %>%
    split(list( .$variable, .$treatment, .$date)) %>%
    lapply( .,  mle_month) %>%
    dplyr::bind_rows( .id = "source") %>%
    separate(source, into = c("variable", "treatment", "date"), sep = "\\.", remove =T) %>%  
    mutate(date = zoo::as.yearmon(date))  %>%  
    ungroup()
  
  monthly_ROS<- clean %>% 
    mutate(date = zoo::as.yearmon(date)) %>%  
    mutate(variable = as.factor(variable)) %>%
    mutate(treatment = as.factor(treatment)) %>%
    split(list( .$variable, .$treatment, .$date)) %>%
    lapply( ., ros_month) %>%
    lapply( ., descp_stats) %>%
    dplyr::bind_rows( .id = "source") %>%
    separate(source, into = c("variable", "treatment", "date"), sep = "\\.", remove =T) %>%  
    mutate(date = zoo::as.yearmon(date))  %>%  
    ungroup()

  # need to combine monthly prevalence data with monthly descriptive parameters
  overall_summary <-  full_join (monthly_prev, monthly_MLE) %>% mutate(date =as.Date(date))
  
  # Set the limits of each axis manually:
  ylim.prim <- c(0, 1)   # in this example, prevalence 1- 100 percent
  ylim.sec <- c(0, 10000)    # in this example, virus gc/g
  b <- diff(ylim.prim)/diff(ylim.sec)
  a <- b*(ylim.prim[1] - ylim.sec[1])

  library(ggsci)
  pa_summary <- overall_summary %>% filter(treatment == 'PA') %>% filter(positive == 1)
  ep_summary <- overall_summary %>% filter(treatment == 'EP')  %>% filter(positive == 1)
  write.xlsx( pa_summary, 'results/pa_mle_monthly.xlsx')
  write.xlsx( ep_summary, 'results/ep_mle_monthly.xlsx')
  
  library(ggpubr)
  png("figures/pa_prevalence.png") 
  pa_plot1 <-  plot_prevalence_facet (pa_summary, ylim.prim, ylim.sec, b, a)
  pa_plot2 <-  plot_prevalence(pa_summary, ylim.prim, ylim.sec, b, a)
  ggpubr::ggarrange(pa_plot1,pa_plot2, widths = 1.8:1.2)
  dev.off()
  
  png("figures/pa_prevalence_f.png") 
  pa_plot1 
  dev.off()
  
  png("figures/ep_prevalence.png") 
  ep_plot1 <-  plot_prevalence_facet (ep_summary, ylim.prim, ylim.sec, b, a)
  ep_plot2 <- plot_prevalence(ep_summary, ylim.prim, ylim.sec, b, a)
  ggpubr::ggarrange(ep_plot1,ep_plot2, widths = 1.8:1.2)
  dev.off()
  
  
  png("figures/ep_prevalence_f.png") 
  ep_plot1
  dev.off()
  
