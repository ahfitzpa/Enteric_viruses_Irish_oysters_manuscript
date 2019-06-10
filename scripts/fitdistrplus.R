# fitdistrplus applied to clean.csv

#load relevant library 
library(fitdistrplus) # for distribution fitting
library(ssdtools) # for distribution fitting 
# https://bcgov.github.io/ssdtools/articles/ssdtools-manual.html
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality
library(purrr) # for mapping iteratively 
Sys.setenv(R_GSCMD = "/usr/local/bin/gs")

# source user defined functions
source('scripts/custom_functions.R')

#load cleaned dataset
clean <- read_csv("data/clean.csv") 

# Here we want to examine the distributions that best describe SaV in production area and end product shellfish
SaV <- clean %>% 
  filter(variable == "SaV")%>%
  as.data.frame()

# split or nest by treatment group
nest_SaV <- nest(SaV, -treatment)   

# apply censored distribution fitting methods
nest_SaV <- mutate(nest_SaV, 
                      Fit = map(data, ssdtools::ssd_fit_dists, left = "left", right = "right"),
                      Prediction = purrr::map(Fit, predict)) 
names(nest_SaV$Fit) <- c("end_product", "production_area")

# store prediction results based on distribution fits
prediction <- nest_SaV$Prediction

#plot of the distribution fits
library(ggplot2)
plots <-  purrr::map(nest_SaV$Fit, ~list(cdfcompcens(., plotstyle = "ggplot"),qqcompcens(., plotstyle = "ggplot"), 
                                 ppcompcens(., plotstyle = "ggplot")), na.rm = T)
# save plots
ggsave("figures/dist-ep.png", gridExtra::arrangeGrob(grobs = plots[[1]]))
ggsave("figures/dist-pa.png", gridExtra::arrangeGrob(grobs = plots[[2]]))

# how well does each distribution fit the data?
# load packages to format table output
library(knitr) # for knitting tables in latex
library(tinytex) # for latex to pdf
(kableExtra.auto_format = FALSE) 
library(kableExtra) # for table formatting
library(magick) # for kableextra
str(magick::magick_config())
library(webshot) # for kableextra
# webshot::install_phantomjs()
Sys.setenv("PATH"=sprintf("%s;C:\\Users\\amyfitzpatrick\\Documents\\Packages\\TinyTeX\\bin\\x86_64-darwin",Sys.getenv("PATH")))

fit_summary <- purrr::map(nest_SaV$Fit, ssdtools::ssd_gof)

GOFdist_pa <-  as.data.frame(fit_summary[[1]]) 
GOFdist_ep <- as.data.frame(fit_summary[[2]])  
capture.output(GOFdist_ep, file= 'results/GOFdist_ep.csv')
capture.output(GOFdist_pa, file= 'results/GOFdist_pa.csv')
# both ep and pa demonstrate that gamma has the best fit, though the difference between all fitted distributions is minimal
# save shape parameters of log normal distribution

shape_results <- lapply(nest_SaV$Fit, LN_fits)
LN_fits_ep <-  as.data.frame(shape_results[[1]]) 
LN_fits_pa <-  as.data.frame(shape_results[[2]]) 
capture.output(LN_fits_pa, file= 'results/LN_fits_pa.csv')
capture.output(LN_fits_ep, file= 'results/LN_fits_ep.csv')
