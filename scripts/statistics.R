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
clean <- read_csv("data/DL_clean.csv") %>% 
  mutate(status = as.logical(as.numeric(status))) %>% 
  mutate(variable= as.factor(variable))  %>% 
  mutate(treatment = ifelse(treatment  == 0, 'PA', 'EP')) %>%
  mutate(treatment = as.factor(treatment))  %>%
  mutate(organisation = as.numeric(as.factor(organisation)))  %>%
  mutate(organisation = as.factor(organisation))

clean %>% split(list( .$treatment))%>%
  list2env(., envir = .GlobalEnv)

clean %>% split(list( .$variable))%>%
  list2env(., envir = .GlobalEnv)

clean %>% split(list(.$variable, .$treatment))%>%
  list2env(., envir = .GlobalEnv)

library(ggplot2)
library(ggsci)
# Look at yearly trend for all viral levels in treatment groups
# Area plot
ggplot(clean, aes(x = date, y = right)) + 
  geom_area(aes(color = treatment, fill = treatment), 
            alpha = 0.5, position = position_dodge(0.8)) +
  ggsci::scale_color_nejm()  + 
  ggsci::scale_fill_nejm()+ 
  theme_minimal()+
  facet_grid(variable~., scales = 'free')
ggsave('figures/trendsvirus.png')
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #  # # # # # # # # # # # # # # # # # # # # 
# # # # # # # # # # # # # # Significant Differences # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# compare production area and end product for three viruses. 
library("ggpubr")
ggboxplot(clean, x = "treatment", y = "right", 
          color = "treatment", 
          ylab = "genome copies/g", xlab = "treatment") + 
  ggsci::scale_color_nejm()  + 
  ggsci::scale_fill_nejm()+
  theme_minimal()+
  stat_compare_means (group.by = 'treatment', method= 'wilcox.test',
                      paired =FALSE, label= 'p.signif')+
  facet_grid(~variable, scales = 'free')
ggsave('figures/EPPA.png', width=4, height=4)

# Are there signficant differences production area vs end product
# NoV GI PA vs EP, significantly different
# The Wilcoxon statistic is actually the number of times that gc/g from B is less than gc/g from A.
GI_wilcox_treatment <- wilcox.test(NoV_GI.PA$right, NoV_GI.EP$right,
            alternative = "two.sided")
# NoV GII PA vs EP, significantly different
GII_wilcox_treatment <- wilcox.test(NoV_GII.PA$right, NoV_GII.EP$right,
            alternative = "two.sided")
# SaV PA vs EP, significantly different
SaV_wilcox_treatment <- wilcox.test(SaV.PA$right, SaV.EP$right,
            alternative = "two.sided")

options(scipen = 1)
options(digits = 2)

sink('results/wilcox_treatment_results.csv')
data.frame(variable =c('NoV_GI', 'NoV_GII','SaV'),
        Wilcoxon_statistic=c(GI_wilcox_treatment$statistic[[1]],GII_wilcox_treatment$statistic[[1]], SaV_wilcox_treatment$statistic[[1]]),
        p_value=c(GI_wilcox_treatment$p.value,GII_wilcox_treatment$p.value,SaV_wilcox_treatment$p.value))
sink()

# compare organisation and virus. 
# Are there signficant differences
ggboxplot(clean, x = "organisation", y = "right", 
          color ="organisation", 
          ylab = "genome copies/g", xlab = "shellfisheries") + 
  ggsci::scale_color_nejm()  + 
  ggsci::scale_fill_nejm()+
  theme_minimal()+
  theme(legend.position = 'none')+
  facet_grid(variable~treatment, scales = 'free')+
  
ggsave('figures/organisationtrends.png')

# Production area organisations. Are viral levels sig dif at each production area
# Krushal wallis test, non parametric, multiple groups
# Kruskal-Wallis chi-squared is the statistic
# Question: Are the viral concentrations sd across organisation, by virus/treatment
library(broom)
sink('results/krushal_treatment_variable.csv')
clean %>% group_by(variable, treatment) %>% 
           do(tidy(kruskal.test(x =.$right, g =.$organisation)))
sink()
# YES sd for NoV GI and GII, NO for SaV

# Are there significant seasonal differences in viral concentrations 
# Prepare data
clean_seasonal <- clean %>%
  dplyr::mutate(date= lubridate::as_date(date))%>%
  dplyr::mutate(year = lubridate::year(date), 
                month = lubridate::month(date), 
                day = lubridate::day(date))%>%
  dplyr::mutate(season = ifelse(month %in% 11:12, 4, 
                          ifelse(month %in% 2:4,1, 
                          ifelse(month %in% 5:7,2, 
                          ifelse(month %in% 8:10,3, 4)))))%>%
  dplyr::mutate(variable =as.factor(variable))

# compare seasonal impact on  three viruses in a boxplot
ggboxplot(clean_seasonal, x = "season", y = 'right', 
          color = "season", 
          ylab = "genome copies/g", xlab = "season") + 
  ggsci::scale_color_nejm()  + 
  ggsci::scale_fill_nejm()+
  theme_minimal()+
  stat_compare_means (group.by = 'season', method= 'kruskal.test',
                      paired =FALSE, label= 'p.signif')+
  facet_grid(~treatment~ variable, scales = 'free')
ggsave('figures/seasonaltrend.png')

#  Are viral levels sig dif during season, for production areas
#  Krushal wallis test, non parametric, multiple groups
# Kruskal-Wallis chi-squared is the statistic
# Question: Are the viral concentrations sd across season, by virus/treatment
sink('results/krushal_season.csv')
clean_seasonal %>% group_by(variable, treatment) %>% 
  do(tidy(kruskal.test(x =.$right, g =.$season)))
sink()
# Yes all seasons are significantly different across treatment/virus groups

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #  # # # # # # # # # # # # # # # # # # # # 
# # # # # # # # # # # # # # RANK PROPORTION TESTS # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# Prepare data for analysis proportion tests
EPtested <- 230
PAtested <- 198
listnames <- c("NoV_GI" , "NoV_GII" ,"SaV"  )
library(reshape2)
library(purrr)

clean_prop <- clean_seasonal%>%
  select(lab_number,treatment, variable, positive)%>%
  spread(.,'treatment', 'positive', fill=NA) %>%
  group_split(variable)%>%
  lapply(., column_to_rownames, 'lab_number')%>%
  purrr::set_names(listnames)

# Use table outputs for input into rank formulas below
clean_prop_PA <-  lapply(clean_prop,count,PA, sort = TRUE )
clean_prop_EP <-  lapply(clean_prop,count, EP, sort = TRUE )

# Prepare dataset to compare difference in number of samples detected above 250 gc/g
clean_prop_250 <- clean_seasonal%>%
  select(lab_number,treatment, variable, right)%>%
  spread(.,'treatment', 'right', fill=NA) %>%
  group_split(variable)%>%
  lapply(., column_to_rownames, 'lab_number')%>%
  purrr::set_names(listnames)%>%
  lapply(., count,PA>250,EP>250, sort = TRUE )

# Prepare dataset to compare difference in number of samples detected above 500 gc/g
clean_prop_500 <- clean_seasonal%>%
  select(lab_number,treatment, variable, right)%>%
  spread(.,'treatment', 'right', fill=NA) %>%
  group_split(variable)%>%
  lapply(., column_to_rownames, 'lab_number')%>%
  purrr::set_names(listnames)%>%
  lapply(., count,PA>500,EP>500, sort = TRUE )

# Two proportion z test
# Fisher exact probability test non parametric technique comparing proportions, independent samples
# x: a vector of counts of successes
# n: a vector of count trials

# OVERALL PREVALENCE RATE
# SaV observed proportion of positive samples PA is greater than the than EP
SaV_fisher <- prop.test(x=c(90, 50),  n =c(198, 230), alternative = "greater")
# GI observed proportion of positive samples PA is greater than the than EP
GI_fisher <- prop.test(x=c(144, 131),  n =c(198, 230),   alternative = "greater")
# GII observed proportion of positive samples PA is greater than the than EP
GII_fisher <- prop.test(x=c( 136, 85),  n =c(198, 230),   alternative = "greater")

# >250 gc/g
# SaV observed proportion of positive samples >250 gc/g PA is greater than the than EP
SaV_fisher_250 <- prop.test(x=c(35,12),  n =c(198, 230), alternative = "greater")
# GI observed proportion of positive samples >250 gc/g PA is greater than the than EP
GI_fisher_250 <- prop.test(x=c(59,11),  n =c(198, 230),   alternative = "greater")
# GII observed proportion of positive samples >250 gc/g is greater than the than EP
GII_fisher_250 <- prop.test(x=c( 35, 12),  n =c(198, 230),   alternative = "greater")

# >500 gc/g
# SaV observed proportion of positive samples >500 gc/g PA is greater than the than EP
SaV_fisher_500 <- prop.test(x=c(14, 4),  n =c(198, 230), alternative = "greater")
# GI observed proportion of positive samples >500 gc/g PA is greater than the than EP
GI_fisher_500 <- prop.test(x=c(17,4),  n =c(198, 230),   alternative = "greater")
# GII observed proportion of positive samples >500 gc/g PA is greater than the than EP
GII_fisher_500 <- prop.test(x=c(35,3),  n =c(198, 230),   alternative = "greater")

#save results to file
sink('results/fisher_prevalence_treatment.csv')
data.frame(virus=c('SaV', 'SaV', 'SaV', 'NoV GI','NoV GI','NoV GI', 'NoV GII', 'NoV GII', 'NoV GII' ) ,
           limit=c('prevalence','>250 gc/g', '>500 gc/g','prevalence','>250 gc/g', '>500 gc/g','prevalence','>250 gc/g', '>500 gc/g'), 
           statistic=c(SaV_fisher$statistic, SaV_fisher_250$statistic, SaV_fisher_500$statistic,GI_fisher$statistic,GI_fisher_250$statistic,GI_fisher_500$statistic,GII_fisher$statistic, GII_fisher_250$statistic, GII_fisher_500$statistic), 
           p_value=c(SaV_fisher$p.value, SaV_fisher_250$p.value, SaV_fisher_500$p.value,GI_fisher$p.value,GI_fisher_250$p.value,GI_fisher_500$p.value,GII_fisher$p.value, GII_fisher_250$p.value, GII_fisher_500$p.value) 
)
sink()

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #  # # # # # # # # # # # # # # # # # # # # 
# # # # # # # # # # # # # # CORRELATIONS # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# correlation between viral levels in a sample
# Set up dataframes for correlation analysis, between A viruses, B organisations, C treatment
#A
cor_virus <- clean %>%
  select(lab_number,organisation, variable, right)     %>%  
  pivot_wider(names_from = variable, values_from = right)  %>%  
  select(NoV_GI,NoV_GII, SaV )
#B
cor_organisation <- clean %>%
  select(lab_number,organisation, treatment, variable, right)     %>%  
  pivot_wider(names_from = variable, values_from = right)  %>%  
  select(organisation,NoV_GI,NoV_GII, SaV )%>%
  mutate(organisation = as.numeric(organisation))
#C
cor_treatment <- clean %>%
  select(lab_number, treatment, variable, right) %>%  
  mutate(treatment = ifelse(treatment == 'EP', 1, 0)) %>%   
  pivot_wider(lab_number, names_from = variable:treatment, values_from = right) %>% 
  select(-lab_number)
  
# Shapiro-Wilk normality test for wt. Data are not normally distributed
shapiro.test(cor_virus$NoV_GI) 
shapiro.test(cor_virus$NoV_GII) 
shapiro.test(cor_virus$SaV) 

# Check for the normality of "viruses" plot
ggqqplot(cor_virus$NoV_GI, ylab = "NoV_GI") 
ggqqplot(cor_virus$NoV_GII, ylab = "NoV_GII") 
ggqqplot(cor_virus$SaV, ylab = "SaV") 

# Use correlation function, kendall for nonnormal datasets to output tables
library(corrr)
#A
sink('results/correlate_virus.csv')
correlate_virus <- correlate(cor_virus, method = "kendall")
correlate_virus
sink()
#B
sink('results/correlate_organisation.csv')
correlate_organisation <- correlate(cor_organisation, method = "kendall")
correlate_organisation
sink()
#C
sink('results/correlate_treatment.csv')
correlate_treatment <- cor_treatment %>%
  group_map(~ correlate(.x, method = "kendall",diagonal = 1))
correlate_treatment
sink()

# Residuals for virual correlation and plot of residuals
rs <- correlate(cor_virus, method = "kendall", diagonal = 1)
rs %>% 
    select(NoV_GI:SaV) %>% 
    gather() %>% 
    ggplot(aes(value)) +
    geom_histogram() +
    facet_wrap(~key)

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #  # # # # # # # # # # # # # # # # # # # # 
# # # # # # # # # # # # # # # #  K mode Cluster Analysis # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
library(cluster)    # clustering algorithms
library(Rtsne)
library(tibble)
library(FactoMineR)
library(factoextra) # clustering algorithms & visualization
# https://uc-r.github.io/kmeans_clustering
# https://dabblingwithdata.wordpress.com/2016/10/10/clustering-categorical-data-with-r/

clean_cluster <-  clean_seasonal %>%
  dplyr::select(lab_number, organisation,treatment, variable, right, season) %>%
  tidyr::spread(key='variable', value='right')%>%
  column_to_rownames(., var = "lab_number") %>%
  mutate(season= ifelse(season== 1, 'spring',
                    ifelse(season== 2, 'summer', 
                    ifelse(season==3, 'autumn', 'winter'))))%>%
  mutate(season=  as.factor(season))

# k-mode clustering, each cluster is represented by its center (i.e, centroid) 
# which corresponds to the mean of points assigned to the cluster
# Compute FAMD
# Factor analysis for mixed data, PCA for quantitative data and MCA for qualtiative data
# Tales incto account both quantitative and qualtiative variables
# https://rpkgs.datanovia.com/factoextra/reference/fviz_famd.html

# Compute Gower distance
df <- clean_cluster
gower_dist <- daisy(df, metric = "gower")
gower_mat <- as.matrix(gower_dist)
tsne_obj <- Rtsne(gower_dist, is_distance = TRUE)

# Most similar and dissimilar clients according to Gower distance:
# Print most similar clients
df[which(gower_mat == min(gower_mat[gower_mat != min(gower_mat)]), arr.ind = TRUE)[1, ], ]
# Print most dissimilar clients
df[which(gower_mat == max(gower_mat[gower_mat != max(gower_mat)]), arr.ind = TRUE)[1, ], ]

# number of clusters both meaningful and easy to remember,
sil_width <- c(NA)
for(i in 2:8){  
  pam_fit <- pam(gower_dist, diss = TRUE, k = i)  
  sil_width[i] <- pam_fit$silinfo$avg.width  
}
plot(1:8, sil_width,
      xlab = "Number of clusters",
      ylab = "Silhouette Width")
lines(1:8, sil_width)
# 7 clusters has highest has the highest silhouette width

k2_pam_fit <- pam(gower_dist, diss = TRUE, 2)
k3_pam_fit <- pam(gower_dist, diss = TRUE, 3)
k4_pam_fit <- pam(gower_dist, diss = TRUE, 4)
k5_pam_fit <- pam(gower_dist, diss = TRUE, 5)
k6_pam_fit <- pam(gower_dist, diss = TRUE, 6)
k7_pam_fit <- pam(gower_dist, diss = TRUE, 7)
listk <- list(k2_pam_fit ,k3_pam_fit,k4_pam_fit,k5_pam_fit,k6_pam_fit,k7_pam_fit)

results_pam <-function(k){
  df <- df %>%
    mutate(cluster = k$clustering) %>%
    group_by(cluster) %>%
    do(the_summary = summary(.))
    df[[2]]
}
visualise_tsne_obj <- function(k){
  #prepare data
  tsne_data <- tsne_obj$Y %>%
    data.frame() %>%
    setNames(c("X", "Y")) %>%
    mutate(cluster = factor(k$clustering))
  #Visualization in a lower dimensional space
 p2 <-  ggplot(tsne_data, aes(x = X, y = Y, color = cluster, fill = cluster))+
    geom_point(size = 4, shape = 21)+
    theme_bw()+
    ggsci::scale_color_nejm()+
    ggsci::scale_fill_nejm()
  p2
}

pam <- lapply(listk,results_pam)
plots_clusters <- lapply(listk, visualise_tsne_obj)
library(cowplot)
ggarrange(plots_clusters[[6]],  plots_clusters[[5]], plots_clusters[[4]],
          plots_clusters[[3]],plots_clusters[[2]],plots_clusters[[1]],
          common.legend = TRUE, legend = 'bottom')

#save cluster of 7 as recommnded from checking optimum clustering
kmode7 <- visualise_tsne_obj(k7_pam_fit)
kmodeoutput<-  readxl::read_excel('results/kmode-edited.xlsx')
tablekmode <-   ggtexttable(kmodeoutput, rows = NULL, theme =  ttheme('classic'))
ggarrange(tablekmode, kmode7,ncol=1, nrow = 2, heights = c(0.2, 0.8))
ggsave('figures/kmode.png')

name_vector  <- c('c1','c2', 'c3', 'c4', 'c5', 'c6', 'c7')
kmoderesults  <-results_pam(k7_pam_fit)
names(kmoderesults )<-name_vector  
check<- kmoderesults %>% lapply(.,as_tibble, .name_repair = ~ .)%>% lapply(.,melt) 

map(names(kmoderesults),
function(x) write.xlsx(check[[x]],'results/kmoderesults.xlsx', 
                       sheet=x, append = T))

res.famd <- FAMD(clean_cluster, graph = FALSE)
# Eigenvalues/variances of dimensions
fviz_screeplot(res.famd)
# Graph of variables
fviz_famd_var(res.famd)
# Quantitative variables
fviz_famd_var(res.famd, "quanti.var", repel = TRUE,col.var ='contrib',gradient.cols='nejm')
# Qualitative variables
fviz_famd_var(res.famd, "quali.var", col.var ='contrib',gradient.cols='nejm')
# Graph of individuals colored by cos2
library(ggsci)
fviz_famd_ind(res.famd, col.ind = "cos2",
              gradient.cols = 'nejm',geom='point',  addEllipses= T,
              repel = TRUE)
fviz_mfa_ind(res.famd,palette = 'nejm',habillage =  'treatment' ,
             addEllipses = TRUE,
             repel = TRUE, geom='point')
ggsave('figures/FAMD.png')

library(RColorBrewer)
# Define the number of colors you want
nb.cols <- 13
mycolours <- colorRampPalette(brewer.pal(10,  "Spectral"))(nb.cols)
fviz_ellipses(res.famd,c('treatment', 'organisation', 'season'),
              palette =mycolours, geom = "point", repel = TRUE, 
              addEllipses = TRUE, ellipse.type = "convex"
)
ggsave('figures/FAMD_compare.png')
