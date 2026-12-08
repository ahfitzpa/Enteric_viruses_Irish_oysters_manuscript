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
clean <- read_csv("data/DL_clean.csv") %>% 
  mutate(status = as.logical(as.numeric(status))) %>% 
  mutate(variable= as.factor(variable))  %>% 
  mutate(date = zoo::as.yearmon(date)) %>%  
  mutate(treatment = ifelse(treatment  == 0, 'PA', 'EP')) %>%
  mutate(treatment = as.factor(treatment)) 

# First load dataset grouped by prevalence, date and variable =virus
library(zoo)

monthly_prev <- clean %>%
  dplyr::group_by(date,variable,positive,treatment) %>%
  summarise (n.samples= n()) %>%
  mutate(freq = n.samples / sum(n.samples)) %>%  
  filter(positive == 1 )%>% 
  ungroup() %>%  
  mutate(date = zoo::as.yearmon(date)) %>% 
  mutate(treatment = as.factor(treatment)) %>% 
  mutate(variable= as.factor(variable))  

# save monthly prevalence results and insert zero value rows for months with no positive results, 
# update this to do it in R, right now too lazy to figure it out
# library(xlsx)
# write.xlsx(monthly_prev,'results/monthly_prev.xlsx')
# sink()

# now load updated monthly prevalence file
library(xlsx)
monthly_prev <- read.xlsx('results/monthly_prev.xlsx', sheetIndex = 1, stringsAsFactor = F) %>% 
  mutate(date = zoo::as.yearmon(date)) 
                
# check LCL and UCL for mean every month
# need to work with EvnStats modelled dataset
# recreate monthly but group by date and variable =virus and treatment
library(reshape2)
monthly_desc <- clean %>% 
  split(list( .$variable, .$treatment, .$date)) %>%
  lapply( ., descp_stats) %>%
    dplyr::bind_rows( .id = "source") %>%
    separate(.,source, into = c( "variable", "treatment","date"), sep = "\\.", remove =T) %>%  
    ungroup() %>%  
    mutate(date = zoo::as.yearmon(date)) %>% 
    mutate(treatment = as.factor(treatment)) %>% 
    mutate(variable= as.factor(variable))  
  
  # need to combine monthly prevalence data with monthly descriptive parameters
  overall_summary_df <- inner_join(monthly_desc, monthly_prev, by = c("date", "variable", "treatment"),
             copy = FALSE) %>% mutate(date = as.Date(date)) %>%
    select(-any_of(c("NA.", "positive", "n.samples", "stringsAsFactor")))

  overall_summary <- overall_summary_df %>%
    split(., list(.$variable, .$treatment)) %>%
    lapply(., select, -c(variable, treatment)) %>%
    lapply(., t)
  
  # Write to two different sheets in the same Excel file
  library(xlsx)
  options(digits = 3)
  map(names(overall_summary),
  function(x) write.xlsx(overall_summary[[x]], 'results/overall_summary.xlsx', 
                         sheet = x, append = T, row.names = T, col.names = F))
  
  # Set the limits of each axis manually:
  ylim.prim <- c(0, 1)   # in this example, prevalence 1- 100 percent
  ylim.sec <- c(0, 8000)    # in this example, virus gc/g
  b <- diff(ylim.prim)/diff(ylim.sec)
  a <- b*(ylim.prim[1] - ylim.sec[1])

  library(ggsci)
  pa_summary <- overall_summary_df %>% filter(treatment == 'PA') 
  ep_summary <- overall_summary_df %>% filter(treatment == 'EP') 
  write.xlsx(pa_summary, 'results/pasummary.xlsx', row.names = F)
  write.xlsx(ep_summary, 'results/epsummary.xlsx', row.names = F)

  # Plot results of production area and end production, using mean and maximum values
  # Against a backdrop of prevalence for each virus
  library(ggpubr)
  png("figures/pa_prevalence.png") 
  pa_plot2 <-  plot_prevalence(pa_summary, ylim.prim, ylim.sec, b, a)
  pa_plot2
  dev.off()
  
  png("figures/ep_prevalence.png") 
  ep_plot2 <- plot_prevalence(ep_summary, ylim.prim, ylim.sec, b, a)
  ep_plot2
  dev.off()
  
  png("figures/prevalence.png") 
  pa_plot1 <- plot_prevalence_facet(overall_summary_df, ylim.prim, ylim.sec, b, a)
  pa_plot1 
  dev.off()

