# Compare and plot summary statistics using various substituion methods

# load necessary libraries to read excel files and analyse statistics
library(readxl)
library(magrittr)
library(dplyr)
library(purrr)

# source user defined functions
source('scripts/custom_functions.R')

# Load files generated in files EnvStats, NADA and traditional substitution for summary statistics
MLEpa_Envstats <- readxl::read_excel("results/MLEpa_EnvStats_summary.xlsx", sheet = 1)
KMpa_Envstats <- readxl::read_excel("results/KMpa_EnvStats_summary.xlsx", sheet = 1)
rROSpa_Envstats <- readxl::read_excel("results/rROSpa_EnvStats_summary.xlsx", sheet = 1)
KMpa_NADA <- readxl::read_excel("results/KMpa_NADA_summary.xlsx", sheet = 1)
ROSpa_NADA <- readxl::read_excel("results/ROSpa_NADA_summary.xlsx", sheet = 1)
MLEpa_NADA <- readxl::read_excel("results/MLEpa_NADA_summary.xlsx", sheet = 1)
DL <- readxl::read_excel("results/tsDL_summary.xlsx", sheet = 1)
Random <- readxl::read_excel("results/tsrandom_summary.xlsx", sheet = 1)
Half <- readxl::read_excel("results/tshalf_summary.xlsx", sheet = 1)

# rename first column names as virus for envstats and nada objects
colnames(MLEpa_Envstats)[colnames(MLEpa_Envstats) == "...1"]  <- 'virus'
colnames(KMpa_Envstats)[colnames(KMpa_Envstats) == "...1"]  <- 'virus'
colnames(rROSpa_Envstats)[colnames(rROSpa_Envstats) == "...1"]  <- 'virus'
colnames(ROSpa_NADA) [colnames(ROSpa_NADA) == "...1"]  <- 'virus' 

# remove columns not of interest. 
# Looking at virus, n, perc-cens, mean, cv, mean UCL, mean LCL, q10, q90
# Rename columns in all datasets so characteristics have the exaxt same and notation in each table
MLEpa_Envstats <- MLEpa_Envstats %>% janitor::clean_names() %>%
dplyr::select(group, mean, cv, b_ca_lcl, b_ca_ucl, quantile_value_10th, quantile_value_90th) %>%
dplyr::rename(virus =group,mean_lcl= b_ca_lcl, mean_ucl= b_ca_ucl, q10 =quantile_value_10th, q90=quantile_value_90th)

KMpa_Envstats <- KMpa_Envstats %>% janitor::clean_names() %>%
dplyr::select(group, mean, cv, b_ca_lcl, b_ca_ucl, quantile_value_10th, quantile_value_90th)%>%
  dplyr::rename(virus =group,mean_lcl= b_ca_lcl, mean_ucl= b_ca_ucl, q10 =quantile_value_10th, q90=quantile_value_90th)

rROSpa_Envstats <- rROSpa_Envstats %>% janitor::clean_names() %>%
dplyr::select(group, mean,cv, b_ca_lcl, b_ca_ucl, quantile_value_10th, quantile_value_90th)%>%
dplyr::rename(virus =group,mean_lcl= b_ca_lcl, mean_ucl= b_ca_ucl, q10 =quantile_value_10th, q90=quantile_value_90th)

KMpa_NADA <- KMpa_NADA %>%janitor::clean_names() %>%
dplyr::select(x1, mean_mean,cv, mean_0_95lcl, mean_0_95ucl,q10_10, q90_90)%>%
dplyr::rename(virus =x1, mean=mean_mean,  mean_lcl= mean_0_95lcl, mean_ucl= mean_0_95ucl, q10=q10_10, q90=q90_90)

ROSpa_NADA <- ROSpa_NADA  %>% janitor::clean_names() %>%
dplyr::select(virus, mean, cv, lcl_mean, ucl_mean,q10_10_percent,q90_90_percent)%>%
  dplyr::rename(mean_lcl= lcl_mean, mean_ucl= ucl_mean, q10=q10_10_percent, q90=q90_90_percent)

MLEpa_NADA <- MLEpa_NADA %>% janitor::clean_names() %>%
dplyr::select(x1, mean_mean,cv, mean_0_95lcl, mean_0_95ucl,q10_10, q90_90)%>%
dplyr::rename(virus =x1, mean=mean_mean, mean_lcl= mean_0_95lcl, mean_ucl= mean_0_95ucl, q10=q10_10, q90=q90_90)

# remove first column for traditional substituion methods
DL <- DL %>% janitor::clean_names() %>%
  dplyr::select(group, mean,cv_est,q10_10, q90_90)%>%
  dplyr::rename(virus =group, cv=cv_est,mean=mean,q10=q10_10, q90=q90_90)

Random <- Random %>% janitor::clean_names() %>%
  dplyr::select(group, mean,cv_est,q10_10, q90_90)%>%
  dplyr::rename(virus =group, cv=cv_est,mean=mean,q10=q10_10, q90=q90_90)

Half <- Half %>% janitor::clean_names() %>%
  dplyr::select(group, mean,cv_est,q10_10, q90_90)%>%
  dplyr::rename(virus =group, cv=cv_est,mean=mean,q10=q10_10, q90=q90_90)
  
# In what way are outputs similar and dissimilar, what can actually be compared
colnames(MLEpa_Envstats)
colnames(KMpa_Envstats)
colnames(rROSpa_Envstats)
colnames(KMpa_NADA)
colnames(ROSpa_NADA)
colnames(MLEpa_NADA)

# Make table for each virus
library(reshape2)
# first combine all datasets and then slit by virus name
all_envstats <- list(MLE =MLEpa_Envstats,KM= KMpa_Envstats, ROS =rROSpa_Envstats) %>%
 dplyr::bind_rows(., .id ='method')
split(all_envstats, paste0(all_envstats$virus, "_envstats")) %>%
  map( ~.x %>%
        melt() )  %>%
  list2env(., envir = .GlobalEnv)
melt_envstats <-all_envstats %>% melt()

all_nada <-  list(MLE = MLEpa_NADA,KM= KMpa_NADA, ROS =ROSpa_NADA) %>%
  dplyr::bind_rows(., .id ='method')
split(all_nada, paste0(all_nada$virus, "_nada")) %>%
  map( ~.x %>%
         melt() )  %>%
  list2env(., envir = .GlobalEnv)
melt_nada <-all_nada %>% melt()

all_ts <-  list(DL = DL ,Random= Random, Half =Half) %>%
  dplyr::bind_rows(., .id ='method')%>%
  mutate(virus=gsub("_pa", "",virus))

split(all_ts, paste0(all_ts$virus, "_ts")) %>%
  map( ~.x %>%
         melt() %>%
       select(virus='SaV')) %>%

  list2env(., envir = .GlobalEnv)
melt_ts <-all_ts %>% melt()

all_method <- list(nada=melt_nada, envstats=melt_envstats) %>%
  dplyr::bind_rows(., .id ='package')%>%
  mutate(virus=gsub("_pa", "",virus))

all <- list(nada=melt_nada, envstats=melt_envstats, traditional_substitution =melt_ts) %>%
  dplyr::bind_rows(., .id ='package')%>%
  mutate(virus=gsub("_pa", "",virus))%>%
  filter(!variable %in% c('mean_ucl', 'mean_lcl'))


# First looking at EnvStats and NADA using various methods
library(ggplot2)
library(ggsci)
library(scales)

all_method$method <- as.factor(all_method$method)
all_method$virus <- as.factor(all_method$virus)
all_plot <- ggplot(all_method, aes(x=method, y=value, group=virus)) +
  geom_point(aes(color =virus, shape =method), size=3, position= position_dodge(0.4)) +
  guides(shape=FALSE)+
  geom_line(position = position_dodge(0.4)) +
  theme_bw() +
  theme(plot.title=element_text(face="bold", size=15, hjust=0.5),
        legend.text = element_text(size=12.5),
        legend.title=element_text(face="bold", size=12.5),
        axis.title = element_text(size=12.5),
        axis.text.x = element_text(size=12.5, angle = 40),
        axis.text.y = element_text(size=12.5),
        legend.position = "bottom",
        aspect = 1)+
  scale_fill_nejm() +
  scale_color_nejm()+
  facet_grid(package~ variable)
all_plot
ggsave(file="figures/estimation_box.png", height=5, dpi=300)

# SaV EnvStats and NADA and TS
all$method <- as.factor(all$method)
all$virus <- as.factor(all$virus)
methods <- ggplot(all, aes(x=method, y=value, group=virus)) +
  geom_point(aes(color =virus, shape=package), size=3, position= position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4)) +
  theme_bw() +
  theme(plot.title=element_text(face="bold", size=15, hjust=0.5),
        legend.text = element_text(size=12.5),
        legend.title=element_text(face="bold", size=12.5),
        axis.title = element_text(size=12.5),
        axis.text.x = element_text(size=10, angle = 50),
        axis.text.y = element_text(size=10),
        legend.position = "bottom",
        aspect = 1) +
  guides(color=FALSE)+
  scale_fill_nejm() +
  scale_color_nejm()+
  facet_grid(virus~variable)
methods 
ggsave(file="figures/all_estimation.png", height=5, dpi=300)
