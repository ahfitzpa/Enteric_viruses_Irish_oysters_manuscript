# fitdistrplus applied to clean.csv

#load relevant library 
library(fitdistrplus) # for distribution fitting
library(ssdtools) # for distribution fitting 
# https://bcgov.github.io/ssdtools/articles/ssdtools-manual.html
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality
library(purrr) # for mapping iteratively 
Sys.setenv(R_GSCMD = "/usr/local/bin/gs")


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
#set formating function for table outputs
tbl_format <- function (x) {
               x %>% 
               kable(format = "latex", booktabs = T) %>%
               kable_styling(latex_options = c( "hold_position"),
                position = "float_right", full_width = F) %>%
               add_header_above(c("Goodness of fit for each distribution" =6))%>% 
    kableExtra::kable_as_image(save_kable("./tables/gof.pdf"))
            
}

fit_summary <- purrr::map(nest_SaV$Fit, ssdtools::ssd_gof) %>% lapply(tbl_format) 

# create function to output dataframe of shape parameters for log normal distrbution
LN_fits <- function(list) {
  data.frame(virus= c("SaV"),
             sdlog= c(list[[1]][[1]][[2]]), 
             meanlog= c(list[[1]][[1]][[1]]))
}

# save shape parameters of log normal distribution
shape_results <- lapply(nest_SaV$Fit, LN_fits) %>% lapply(tbl_format) %>%
                  save_kable("tables/ln_shape.pdf")
