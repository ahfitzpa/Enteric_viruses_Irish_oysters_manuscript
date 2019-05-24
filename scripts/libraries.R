# function to install and/or load list of required libraries
inst_packages_project <- function(Required_Packages)
{
  Remaining_Packages <- Required_Packages[!(Required_Packages %in% installed.packages()[,"Package"])];
  
  if(length(Remaining_Packages)) 
  {
    install.packages(Remaining_Packages)
  }
 
}

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("Icens")

# This is the list of the required packages to operate the script
Required_Packages <- c("BiocManager", "boot", 'broom',"cowplot", "data.table","devtools", "dplyr",       
"fitdistrplus", "formattable", "ggsci", "ggfortify", "ggplot2", 'ggpubr', "icenReg",     
"icenReg", "Icens", "interval", "interval", "janitor","kableExtra", 
"KMsurv","lubridate", "magrittr", "NADA","nlme", "pastecs",     
"psych", "purrr", "ranger", "reshape", "rJava","readxl", 'redoc', "scales", "ssdtools",
"survival", "survminer", "tidyr", "tidyverse", "varhandle", "xlsx",        
"xlsxjars",  "zoo")


#BiocManager::install("Icens", version = "3.8")
# Call the Function Install_And_Load
inst_packages_project(Required_Packages)
