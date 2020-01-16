# censored analysis applied to clean.csv using ICENreg for sav data
# https://cran.r-project.org/web/packages/icenReg/vignettes/icenReg.pdf

# load relevant library 
library(icenReg) # https://cran.r-project.org/web/packages/icenReg/index.html
library(Icens) # dependency package for icenReg 
library(interval)  # to run ictest functions on non parametric test
library(survival) # for plotting survival curves of icenreg output
library(magrittr) # for piping
library(tidyverse) # for readxl, dplyr functionality
library(purrr) # for mapping iteratively 

#load cleaned dataset
clean <- read_csv("data/clean.csv") 

# no groups available for ROS so must split variables by variabel
list2env(split(clean, clean$variable), envir = .GlobalEnv)

# TRUE= left censored
# FALSE = event or detected value
ic_par(cbind(left, right)~product_type,data = SaV, model = "po", dist = "gamma")
SaV_intva <- with(SaV, Surv(left,right,type="interval2"))
fit<-interval::icfit(SaV_intva  ~ treatment,data=SaV, conf.int=T )

#Cumulative distribution function
png( "figures/cumdist_sav.png") 
  fit %>% 
  plot(conf.int = F, COL = c("deeppink2","dodgerblue3"), 
       main = 'SaV Cumulative distribution end products vs production area') %>% 
  abline(h=0.5, col="gold3") 
dev.off()

# non parameteric tests
test_suns_sav <-ictest(SaV_intva ~treatment, data=SaV) #logrank: Sun's scores
test_finkelstein_sav<-ictest(SaV_intva~treatment, data=SaV,scores= "logrank2") #logrank: Finkelstein's scores
test_wilcoxon_sav <-ictest(SaV_intva~treatment, data=SaV, scores="wmw") # Wilcoxon-type tests
test_mc_sav <-ictest(SaV_intva~treatment, data=SaV, scores="wmw", exact=T) # Wilcoxon-type tests, exact Monte Carlo

#  make data frame with score statistic, z and p value from each method applied
#  evaluating differences beteen end product and production area samples
results <- data.frame(
scores = c('score statistic 1', 'score statistic 0', 'p value', 'z statistics'),
logrank = c(test_suns_sav$U[[1]], test_suns_sav$U[[2]], 
          test_suns_sav$p.values[[1]], test_suns_sav$statistic[[1]] ),
Finkelstein = c(test_finkelstein_sav$U[[1]],test_finkelstein_sav$U[[2]], 
              test_finkelstein_sav$p.values[[1]],test_finkelstein_sav$statistic[[1]] ),
wilcoxon = c(test_wilcoxon_sav$U[[1]], test_wilcoxon_sav$U[[2]], 
            test_wilcoxon_sav$p.values[[1]], test_wilcoxon_sav$statistic[[1]] ),
exact_mc = c(test_mc_sav$U[[1]], test_mc_sav$U[[2]], 
            test_mc_sav$p.values[[1]], NA)
)
stargazer(results, summary=TRUE, rownames=FALSE, 
          title="non parametric tests IcenReg", digits=2, out="tables/non_para_sav.txt")

# Fits a parametric regression model for interval censored data. 
#  Can fit a proportional hazards, proportional odds or accelerated failure time model
# ran an accelerated failure time model
test_lnorm_sav <- summary(ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "lnorm"))
test_gamma_sav <- summary(ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "gamma"))
test_exp_sav <- summary(ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "exponential"))
test_weibull_sav <- summary(ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "weibull"))

#  make data frame with estimate, std error, z stat and p value
#  evaluating differences beteen end product and production area samples 
library(stargazer) #  to save tables to txt files
stargazer(test_gamma_sav$summaryParameters, summary=F, rownames=FALSE, 
          title="SaV icenreg gamma pa vs ep", digits=2, out="tables/icens_sav_gamma.txt")
stargazer(test_lnorm_sav$summaryParameters, summary=F, rownames=FALSE,  
          title="SaV icenreg lnorm pa vs ep", digits=2, out="tables/icens_sav_lnorm.txt")
stargazer(test_exp_sav$summaryParameters, summary=F, rownames=FALSE, 
          title="SaV icenreg exp pa vs ep", digits=2, out="tables/icens_sav_exp.txt")
stargazer(test_weibull_sav$summaryParameters, summary=F, rownames=FALSE, 
          title="SaV icenreg weibull pa vs ep", digits=2, out="tables/icens_sav_weibull.txt")

newdata<-data.frame(treatment=levels(as.factor(SaV$treatment)))
rownames(newdata) <- c("Production area", "End Product")

# confidence intervals 
CI_fifty <- survCIs(ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "gamma"), p=0.5,newdata = newdata) #Median estimates
CI_ninefive <- survCIs(ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "gamma"), p=0.95, newdata = newdata) #95th centiles estimates

png("figures/lnorm_ICENReg_sav.png") 
ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "lnorm") %>%  
  plot(newdata= newdata, fun = "cdf", main ="SaV Parametric lnorm aft fit IcenReg") %>%  
  abline(h=0.5, col="gold3")
dev.off()

png("figures/gamma_ICENReg_sav.png") 
ic_par(SaV_intva ~ treatment, data=SaV, model = "aft", dist = "gamma") %>%  
  plot(newdata= newdata, fun = "cdf", main ="SaV Parametric gamma aft fit IcenReg") %>%  
  abline(h=0.5, col="gold3")
dev.off()

