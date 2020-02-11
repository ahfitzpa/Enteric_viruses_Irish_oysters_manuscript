  # censored analysis applied to clean.csv using NADA from Hesel et al, 2006
  
  # load relevant library 
  library(NADA) # https://cran.r-project.org/web/packages/NADA/NADA.pdf
  library(magrittr) # for piping
  library(tidyverse) # for readxl, dplyr functionality
  library(purrr) # for mapping iteratively 
  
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

  # split each virus by treatment group aka, production area or end product for KM
  library(rlist)
  SaV_list <-  setNames(split(SaV, SaV$treatment), paste0("SaV", unique(SaV$treatment))) %>% 
    rlist::list.append(SaV) %>% 
    set_names( c('SaV_ep', 'SaV_pa','SaV_t'))
  NoV_GI_list <- setNames(split(NoV_GI, NoV_GI$treatment), paste0("NoV_GI", unique(NoV_GI$treatment))) %>% 
    rlist::list.append(NoV_GI) %>% 
    set_names( c('NoV_GI_ep', 'NoV_GI_pa','NoV_GI_t'))
  NoV_GII_list <- setNames(split(NoV_GII, NoV_GII$treatment), paste0("NoV_GII", unique(NoV_GII$treatment))) %>% 
    rlist::list.append(NoV_GII) %>% 
    set_names( c('NoV_GII_ep', 'NoV_GII_pa','NoV_GII_t'))
  
  # TRUE= left censored
  # FALSE = event or detected value

############################################################################################################  
  # Apply robust regression on order statistics fit
  # no groups available for ROS so must split variables by variable
  SaV_ROS <- SaV_list %>% lapply(nada_ros)
  NoV_GI_ROS <- NoV_GI_list %>% lapply(nada_ros) 
  NoV_GII_ROS <- NoV_GII_list %>% lapply(nada_ros) 
  
  # Using results of ROS to calculate the geometric mean, median and maximum for all products
  library(tidyr)
  # simplify arguement important to output list of dataframes
  ros_sum_results <- mapply(nada_comb_results_alt, SaV_ROS, NoV_GI_ROS, NoV_GII_ROS, SIMPLIFY = F)%>%
    map( ~.x %>%
      t() ) 
  
  # Only ouput production area, as censor is below 80
  PA_sum_ROS <-  ros_sum_results %>% 
    set_names( c('EP', 'PA','T')) %>% 
    .$PA
 
  # Boostrapping required for confidence intervals of the mean. Fuck you Hesel 
  # Data are passed through the robust ROS procedure, and a resulting mean is computed
  #  Enter number of non-censored data required for generating ROS estimates. 
  #  The Minimum is 3, enter a number greater if desired. 
  nGreq  <- 3;
  #  Enter number of bootstrap iterations 
  Nrep   <- 1000;
  #  Enter percent confidence interval for CI (e.g., CI<-80 for 80% CI)
  CI     <- 95                # confidence interval
  
  #********* Load all packages needed *********************************************
  library("NADA"); 
  library("gdata"); 
  library("boot"); 
  library("survival"); 
  
  #*********  Compute quantiles based on confidence interval (CI) ****************
  #    
  D_LCI  <-.025; # quantile for lower confidence limit
  D_MED  <- 0.5;              # median 
  D_UCI  <- 0.975;          # quantile for upper confidence limit
  
  #****************************************************************************************#
  # split PA by variable aka,for ROS bootstrapping of production area only samples
  PA_list <-  setNames(split(PA, PA$variable), paste0("PA", unique(PA$variable))) %>% 
    set_names( c('NoV_GI', 'NoV_GII','SaV'))
  boot_results <- lapply(PA_list,censoredbootstrap)
  
  # Store results of the quantiles of the bootsrapped mean for each sample in table
  library(reshape2)
  quantile_results <- lapply(boot_results, quantiles_boot)%>% 
    do.call(rbind,.)
  
  # combine summmary results and quantiles of mean
  ROS_results <-   do.call(cbind,list( PA_sum_ROS, quantile_results))
  
  # Create a sheet in that workbook to contain the ROS descp stats
  library(rJava)
  library(xlsx)
  template_wb <-createWorkbook(type="xlsx")
  template_wb <- write.xlsx(file = "results/ROSpa_NADA_summary.xlsx")
  sheet1 <- createSheet(template_wb, sheetName = "ros_sum")
  # Add table : add a data frame
  xlsx::addDataFrame(ROS_results, sheet1)
  
  # save the workbook to an Excel file
  saveWorkbook(template_wb, 'results/ROSpa_NADA_summary.xlsx')
  
  #****************************************************************************************#
  # Apply MLE censor fit, 
  # Data is flippd internally inside function and output is Surv object
  SaV_mle<- SaV_list %>% lapply(nada_mle)
  NoV_GI_mle <- NoV_GI_list %>% lapply(nada_mle) 
  NoV_GII_mle <- NoV_GII_list %>% lapply(nada_mle) 
  
  library(psych)
  library(reshape2)
  # simplify arguement important to output list of dataframes
  # Only ouput production area, as censor is below 80
  # also output mean value, and lcl and ucl and cv
  MLE_sum_results <- mapply(nada_comb_mle_alt,SaV_mle,NoV_GI_mle, NoV_GII_mle, SIMPLIFY = F)%>% 
    lapply(.,t)

  # Create a sheet in that workbook to contain the KM descp stats
  library(rJava)
  library(xlsx)
  template_wb <-createWorkbook(type="xlsx")
  template_wb <- write.xlsx(file = "results/MLEpa_NADA_summary.xlsx")
  sheet1 <- createSheet(template_wb, sheetName = "mle_sum")
  # Add table : add a data frame
  xlsx::addDataFrame(MLE_sum_results$SaV_pa, sheet1)
  
  # save the workbook to an Excel file
  saveWorkbook(template_wb, 'results/MLEpa_NADA_summary.xlsx')
  
  #****************************************************************************************#
  # Apply kaplan meier censor fit, 
  # Data is flippd internally inside function and output is Surv object
  SaV_KM <- SaV_list %>% lapply(nada_cenfit)
  NoV_GI_KM <- NoV_GI_list %>% lapply(nada_cenfit) 
  NoV_GII_KM <- NoV_GII_list %>% lapply(nada_cenfit) 
  
  library(psych)
  # simplify arguement important to output list of dataframes
  # Only ouput production area, as censor is below 80
  # also output mean value, and lcl and ucl
  KM_sum_results <- mapply(nada_comb_mle_alt,SaV_KM, NoV_GI_KM, NoV_GII_KM, SIMPLIFY = F)%>%
    map( ~.x %>%
           t() ) 
  
  # Create a sheet in that workbook to contain the KM descp stats
  library(rJava)
  library(xlsx)
  template_wb <-createWorkbook(type="xlsx")
  template_wb <- write.xlsx(file = "results/KMpa_NADA_summary.xlsx")
  sheet1 <- createSheet(template_wb, sheetName = "km_sum")

  # Add table : add a data frame
  xlsx::addDataFrame(KM_sum_results$SaV_pa, sheet1)
  
  # save the workbook to an Excel file
  saveWorkbook(template_wb, 'results/KMpa_NADA_summary.xlsx')
  
       