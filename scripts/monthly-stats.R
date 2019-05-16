# Descriptive and Summary statistics

# Calculate monthly prevalence and summary statitistics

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

# First load dataset grouped by prevalence, date and variable =virus
library(zoo)
monthly_prev <- clean %>%
  mutate(treatment = as.character(treatment))%>%
  mutate(date = zoo::as.yearmon(date))   %>%
  dplyr::group_by(date,variable,positive,treatment) %>%
  summarise (n = n()) %>%
  mutate(freq = n / sum(n)) 

# check geometric mean, mean,median every month
# need to work with NADA modelled dataset
# recreate monthly but group by date and variable =virus and treatment
  
# apply function to ros_month to make dataframe containing modeled data for each month
monthly <- clean %>%
  mutate(treatment = as.character(treatment))%>%
  mutate(date = zoo::as.yearmon(date))%>%
  split(list(.$treatment,  .$variable, .$date))  %>%
  map(dplyr::select, right, status) %>%
  map(ros_month) %>% 
  map(descp_stats) %>% 
  dplyr::bind_rows( .id = "source")  %>%
  janitor::clean_names()  %>%
  separate(source, into = c("treatment", "variable", "date"), sep = "\\.", remove =T) 

# need to combine monthly prevalence data with monthly descriptive parameters
overall_summary <-  full_join (monthly_prev, monthly)

# Set the limits of each axis manually:
ylim.prim <- c(0, 1)   # in this example, prevalence 1- 100 percent
ylim.sec <- c(0, 1300)    # in this example, virus gc/g
b <- diff(ylim.prim)/diff(ylim.sec)
a <- b*(ylim.prim[1] - ylim.sec[1])

library(ggsci)
pa_summary <- overall_summary %>% filter(treatment == '0') %>% filter(positive == 1)
ep_summary <- overall_summary %>% filter(treatment == '1')  %>% filter(positive == 1)

xaxisbreak <- unique(overall_summary$date)

plot_prevalence <- function(df, ylim.prim, ylim.sec, b, a){ 
ggplot() +
  geom_bar(data= df,  aes(x = date, y = freq, alpha = variable, width = 0.1) , stat ="identity", position ="dodge")+
  geom_line(data= df, linetype="dashed",
            size = 1.5, aes(x = date, y = a+maximum*b,colour=variable)) +
  geom_line(data= df, size = 1.5,aes(x = date, y = a+geom_mean*b,colour=variable)) +
  scale_color_nejm()  + 
  scale_fill_npg()+
  scale_y_continuous("prevalence", sec.axis = sec_axis(~ (. - a)/b, name = "geom_mean")) +
  scale_x_date() +
theme(axis.text.x = element_text(angle = 45),legend.position="bottom") +
  theme_minimal()
}