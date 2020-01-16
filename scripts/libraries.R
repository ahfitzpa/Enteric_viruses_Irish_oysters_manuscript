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
packages <- c("BiocManager", "boot", 'broom',"citr", "cowplot", "data.table","devtools", "dplyr",       
"fitdistrplus", "formattable", "ggsci", "ggfortify", "ggplot2", 'ggpubr', "icenReg",     
"icenReg", "Icens", "interval", "interval", "janitor","kableExtra", 
"KMsurv","lubridate", "magrittr", "NADA","nlme", "pastecs",     
"psych", "purrr", "ranger", "reshape", "rJava","readxl", 'redoc', 'rowr',"scales", "ssdtools",
"survival", "survminer", "tidyr", "tidyverse", "varhandle", "xlsx",        
"xlsxjars",  "zoo")

#BiocManager::install("Icens", version = "3.8")
# Call the Function Install_And_Load
inst_packages_project(packages)

# all your necessary packages
packages <- c("bibtex", "BiocManager", "boot", 'broom',"cowplot", "data.table","devtools", "dplyr",
              "fitdistrplus", "formattable", "ggsci", "ggfortify", "ggplot2", 'ggpubr', "icenReg",     
              "icenReg", "Icens", "interval", "interval", "janitor","kableExtra", 
              "KMsurv","lubridate", "magrittr", "NADA","nlme", "pastecs",     
              "psych", "purrr", "ranger", "reshape", "rJava","readxl", 'redoc', "scales", "ssdtools",
              "survival", "survminer", "tidyr", "tidyverse", "varhandle", "xlsx",        
              "xlsxjars",  "zoo")

# Add references to zotero library 
invisible(lapply(packages, library, character.only = TRUE))

# get the packages version 
packages_versions <- function(p) {
  paste(packageDescription(p)$Package, packageDescription(p)$Version, sep = " ")
}

# Get the packages references
write.bib(packages, "bibliography/packages.bib")

# merge the zotero references and the packages references
cat(paste("% Automatically generated", Sys.time()), "\n% DO NOT EDIT",
    { readLines("bibliography/references.bib") %>% 
        paste(collapse = "\n") },
    { readLines("bibliography/packages.bib") %>% 
        paste(collapse = "\n") },
    file = "bibliography/references.bib",
    sep = "\n")


# Some packages reference keys must be modified
# (their key is not the package name)
# check in packages.bib
packages_keys <- packages %>% 
  enframe() %>% 
  mutate(value = case_when(value == "knitr" ~ "@knitr1",
                           #value == "boot" ~ "@boot1",
                           TRUE ~ paste0("@", value)))
