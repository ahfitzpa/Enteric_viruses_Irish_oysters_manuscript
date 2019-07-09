# MICE APPROACH
library(mice)
library(dplyr)
library(naniar)

# source user defined functions
source('scripts/custom_functions.R')

############################################################################################################
#load cleaned dataset
clean <- read_csv("data/clean.csv") %>% 
  as_tibble() %>% 
  naniar::replace_with_na(replace = list(right = c(163, 100))) %>% 
  dplyr::mutate(status = as.logical(as.numeric(status))) %>% 
  dplyr::mutate(variable= as.factor(variable))  %>%
  dplyr::mutate(variable= as.factor(variable))  %>% 
  dplyr::mutate(treatment = ifelse(treatment  == 0, 'PA', 'EP'))  %>% 
  dplyr::mutate(treatment =as.factor(treatment))  %>% 
  dplyr::mutate(depurated= as.factor(depurated)) %>% 
  dplyr::mutate(organisation= as.factor(organisation)) %>%                
  select(-left, -detected, -positive, -status, -product_type, -lab_number)

# split variables by variable groups
list2env(split(clean, clean$variable), envir = .GlobalEnv)
list2env(split(clean, clean$treatment), envir = .GlobalEnv)


# split each virus by treatment group aka, production area or end product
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

explanatory = c("date", "organisation", 
                "depurated", "treatment",  
                "variable")
dependent = "right"

SaV_list$SaV_pa %>% 
  missing_pairs(dependent, explanatory)

# check where data is missing
md.pattern(SaV_list$SaV_pa)
lapply(NoV_GI_list, md.pattern)
lapply(NoV_GII_list, md.pattern)
lapply(SaV_list, md.pattern)

# Form a regression model where virus concentration is predicted by date
fit <- with(SaV_list$SaV_pa, lm(right ~ date))
summary(fit)

#Impute the missing data in the dataset with mean imputation
imp <- mice(SaV_list$SaV_pa, method = "mean", m = 1, maxit = 1)
complete(imp)
fit <- with(imp, lm(right ~ date))
summary(fit)
densityplot(clean$right)
densityplot(imp$data$right)

# Impute the missing data in the nhanes dataset with regression imputation.
library(randomForest)
summary(SaV_list$SaV_pa)
histogram(SaV_list$SaV_pa$right)
R <- is.na(SaV_list$SaV_pa$right) 
R
histogram(~date|R, data=SaV_list$SaV_pa)

ini <- mice(SaV_list$SaV_pa, maxit=0, print=F)
pred <- ini$pred
pred
pred[ ,"right"] <- 0
pred
imp <- mice(SaV_list$SaV_pa, pred=pred, method- method = 'rf', m = 5)
imp$pred
plot(imp)
imp$meth
imp40 <- mice.mids(imp, maxit=35, print=F)
plot(imp40)
stripplot(imp, right~.imp, pch=20, cex=2)

#Loading the following package for looking at the missing values
library(VIM)
library(lattice)
missing_plot <- function(df) {
  aggr(df, col=mdc(1:2), numbers=TRUE, sortVars=TRUE, labels=names(df), 
       cex.axis=.7, gap=3, ylab=c("Proportion of missingness","Missingness Pattern"))
}

lapply(NoV_GI_list, missing_plot)
lapply(NoV_GII_list, missing_plot)
lapply(SaV_list, missing_plot)

#Drawing margin plot
margin_plot <- function(df) {
  marginplot(df[, c("organisation","right")], col = mdc(1:2), cex.numbers = 1.2, pch = 19)
}

lapply(NoV_GI_list, margin_plot )
lapply(NoV_GII_list, margin_plot )
lapply(SaV_list, margin_plot )

#Imputing missing values using mice
mice_imputes <- function(df) {
  mice_imputes = mice(df, m=5, maxit = 40)
}

lapply(NoV_GI_list, mice_imputes)
lapply(NoV_GII_list,mice_imputes)
lapply(SaV_list, mice_imputes)


# specify which predictors can be used for each incomplete variable.
imp <- mice(NoV_GI_list$NoV_GI_pa, print = FALSE)
imp$predictorMatrix

#  multiply impute the missing values in our dataset.
#  convergence, the different streams should be freely intermingled with one another, without showing any definite trends
imp <- mice(NoV_GI_list$NoV_GI_pa, print = FALSE, maxit = 10, seed = 24415) #10 iterations
plot(imp) 

ini <- mice(clean, maxit = 0)
ini$nmis
fx <- fluxplot(clean)
