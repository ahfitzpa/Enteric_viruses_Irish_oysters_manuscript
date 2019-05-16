# censored analysis applied to clean.csv using ICENreg NoV GII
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

# try to rerite script iteriatively using tidyverse piping and purrr
# TRUE= left censored
# FALSE = event or detected value
GII_intva <- with(NoV_GII, Surv(left,right,type="interval2"))
fit<-interval::icfit(GII_intva   ~ treatment,data=NoV_GII, conf.int=T )

#Cumulative distribution function
png( "figures/cumdist_GII.png") 
fit %>% 
  plot(conf.int = F, COL = c("deeppink2","dodgerblue3"), 
       main = 'NoV GII Cumulative distribution end products vs production area') %>% 
  abline(h=0.5, col="gold3") 
dev.off()

# non parameteric tests
test_suns_GII <-ictest(GII_intva ~treatment, data=NoV_GII) #logrank: Sun's scores
test_finkelstein_GII <-ictest(GII_intva~treatment, data=NoV_GII,scores= "logrank2") #logrank: Finkelstein's scores
test_wilcoxon_GII <-ictest(GII_intva~treatment, data=NoV_GII, scores="wmw") # Wilcoxon-type tests
test_mc_GII <-ictest(GII_intva~treatment, data=NoV_GII, scores="wmw", exact=T) # Wilcoxon-type tests, exact Monte Carlo

#  make data frame with score statistic, z and p value from each method applied
#  evaluating differences beteen end product and production area samples
results <- data.frame(
  scores = c('score statistic 1', 'score statistic 0', 'p value', 'z statistics'),
  logrank = c(test_suns_GII$U[[1]], test_suns_GII$U[[2]], 
              test_suns_GII$p.values[[1]], test_suns_GII$statistic[[1]] ),
  Finkelstein = c(test_finkelstein_GII$U[[1]],test_finkelstein_GII$U[[2]], 
                  test_finkelstein_GII$p.values[[1]],test_finkelstein_GII$statistic[[1]] ),
  wilcoxon = c(test_wilcoxon_GII$U[[1]], test_wilcoxon_GII$U[[2]], 
               test_wilcoxon_GII$p.values[[1]], test_wilcoxon_GII$statistic[[1]] ),
  exact_mc = c(test_mc_GII$U[[1]], test_mc_GII$U[[2]], 
               test_mc_GII$p.values[[1]], NA)
)
stargazer(results, summary=TRUE, rownames=FALSE, 
          title="NoV GII non parametric tests IcenReg", digits=2, out="tables/non_para_GII.txt")

# Fits a parametric regression model for interval censored data. 
#  Can fit a proportional hazards, proportional odds or accelerated failure time model
# ran an accelerated failure time model
test_lnorm_GII <- summary(ic_par(GII_intva ~ treatment, data=NoV_GII, model = "aft", dist = "lnorm"))
test_llog_GII <- summary(ic_par(GII_intva ~ treatment, data=NoV_GII, model = "aft", dist = "loglogistic"))
test_exp_GII <- summary(ic_par(GII_intva ~ treatment, data=NoV_GII, model = "aft", dist = "exponential"))
test_weibull_GII <- summary(ic_par(GII_intva ~ treatment, data=NoV_GII, model = "aft", dist = "weibull"))

#  make data frame with estimate, std error, z stat and p value
#  evaluating differences beteen end product and production area samples 
library(stargazer) #  to save tables to txt files
stargazer(test_llog_GII$summaryParameters, summary=F, rownames=FALSE, 
          title="NoV GII icenreg llog pa vs ep", digits=2, out="tables/icens_GII_llog.txt")
stargazer(test_lnorm_GII$summaryParameters, summary=F, rownames=FALSE,  
          title="NoV GII icenreg lnorm pa vs ep", digits=2, out="tables/icens_GII_lnorm.txt")
stargazer(test_exp_GII$summaryParameters, summary=F, rownames=FALSE, 
          title="NoV GII icenreg exp pa vs ep", digits=2, out="tables/icens_GII_exp.txt")
stargazer(test_weibull_GII$summaryParameters, summary=F, rownames=FALSE, 
          title="NoV GII icenreg weibull pa vs ep", digits=2, out="tables/icens_GII_weibull.txt")


newdata<-data.frame(treatment=levels(as.factor(NoV_GII$treatment)))
rownames(newdata) <- c("Production area", "End Product")

png("figures/lnorm_ICENReg_GII.png") 
ic_par(GII_intva ~ treatment, data=NoV_GII, model = "aft", dist = "lnorm") %>%  
  plot(newdata= newdata, fun = "cdf", main ="NoV GII Parametric lnorm aft fit IcenReg") %>%  
  abline(h=0.5, col="gold3")
dev.off()

png("figures/llog_ICENReg_GII.png") 
ic_par(GII_intva ~ treatment, data=NoV_GII, model = "aft", dist = "loglogistic") %>%  
  plot(newdata= newdata, fun = "cdf", main ="NoV GII Parametric llog aft fit IcenReg") %>%  
  abline(h=0.5, col="gold3")
dev.off()
