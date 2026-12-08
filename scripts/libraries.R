# function to install and/or load list of required libraries
inst_packages_project <- function(Required_Packages)
{
  Remaining_Packages <- Required_Packages[!(Required_Packages %in% installed.packages()[,"Package"])];
  
  if(length(Remaining_Packages)) 
  {
    install.packages(Remaining_Packages)
  }
 
}

# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# BiocManager::install("Icens")

# to output editable paper in docx format from r studio 
# remotes::install_github("noamross/redoc")

# This is the list of the required packages to operate the script
packages <- c("bibtex", "BiocManager", "boot", "broom", "cluster", "citr", "corrr", "cowplot",
              "devtools", "dplyr", "data.table", "fitdistrplus", "formattable", "FactoMineR", "factoextra",
              "ggsci", "ggfortify", "ggplot2", "ggpubr", "icenReg", "Icens",
              "interval", "janitor", "kableExtra", "KMsurv", "lubridate", "magrittr",
              "NADA", "nlme", "pastecs", "psych", "purrr",
              "ranger", "RColorBrewer", "reshape", "Rtsne", "rJava", "readxl", "redoc", "rowr",
              "scales", "ssdtools", "survival", "survminer", "tidyr", "tidyverse", "varhandle",
              "xlsx", "xlsxjars", "zoo")

# Call the Function Install_And_Load
inst_packages_project(packages)

# Load packages
invisible(lapply(packages, library, character.only = TRUE))

# get the packages version 
packages_versions <- function(p) {
  paste(packageDescription(p)$Package, packageDescription(p)$Version, sep = " ")
}
