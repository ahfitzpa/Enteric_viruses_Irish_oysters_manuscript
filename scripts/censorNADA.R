  # censored analysis applied to clean.csv using NADA from Hesel et al, 2006
  
  # load relevant library 
  library(NADA) # https://cran.r-project.org/web/packages/NADA/NADA.pdf
  library(magrittr) # for piping
  library(tidyverse) # for readxl, dplyr functionality
  library(purrr) # for mapping iteratively 
  
  #load cleaned dataset
  clean <- read_csv("data/clean.csv") 
  
  # TRUE= left censored
  # FALSE = event or detected value
  clean <- clean %>% 
    mutate(status = as.logical(status))  %>% 
    mutate(treatment = as.factor(treatment)) %>% 
    mutate(variable = as.factor(variable)) 

  # create censor groups
  # use right column, as left censor means any value less than stated value
  nada <- Cen(clean$right, clean$status, type = "left")
  
  # Plot censored datasets, using groups comaparing both variable virus and treatment group
  variable_boxplot <- cenboxplot(clean$right, cen = clean$status, group = clean$variable ,
                            range= 1, log = T)
  variable_bp <- ggplot(variable_boxplot, aes(x=group, y=ros.model)) + 
    geom_boxplot(fill="gray")+
    labs(title="ROS model SaV",x="virus", y = "gc/g")+
    theme_classic()

  treatment_boxplot <- cenboxplot(clean$right, cen = clean$status, group = clean$treatment ,
                                 range= 1, log = T)
  treatment_bp <- ggplot(treatment_boxplot, aes(x=group, y=ros.model)) + 
    geom_boxplot(fill="gray")+
    labs(title="ROS model SaV",x="Treatment", y = "gc/g")+
    theme_classic()  
  
  # Fit MLE lognormal regression models to censored datasets
  treatment_Ln <-with(clean,cenmle(clean$right, cen = clean$status, groups = clean$treatment),dist="lognormal")
  variable_Ln <-with(clean,cenmle(clean$right, cen = clean$status, groups = clean$variable),dist="lognormal")
  t_summary <- summary(treatment_Ln)
  v_summary <- summary(variable_Ln)
  
  # Apply kaplan meier censor fit, 
  # Data is flippd internally inside function and output is Surv object
  t_KM <- cenfit(nada ~ clean$treatment)
  v_KM <- cenfit(nada ~ clean$variable)
  
  # Apply robust regression on order statistics fit
  # no groups available for ROS so must split variables by variabel
  list2env(split(clean, clean$variable), envir = .GlobalEnv)
  SaV_ROS <- cenros(SaV$right, cen = SaV$status)
  NoV_GI_ROS <- cenros(NoV_GI$right, cen = NoV_GI$status)
  NoV_GII_ROS <- cenros(NoV_GII$right, cen = NoV_GII$status)
  
  # Statistic of interest
  #  confidence interval correspond to the 2.5th and 97.5 th percentiles of the values obtained for the 500 bootstrap samples.
  mean.ros <- function(dat){
    mean(NADA::ros(dat$right,dat$status))
  }
  
  library(boot)
  data <- data.frame(SaV$right, SaV$status)
  names(data)=c("right","status")
  res <- censboot(data,mean.ros,R=1000)
  lq_sav <- quantile(res$t,.025) 
  hq_sav <-quantile(res$t,.975)
  
  ## confidence interval for the 75th percentile, 500 bootstrap samples
  quan.ros <- function(dat,p=.75){
    quantile(ros(dat$right,dat$status),p)
  }
  
  res.quan = censboot(data,quan.ros,R=1000) 
  sp_lq_sav <- quantile(res.quan$t,.025)
  sp_hq_sav <- quantile(res.quan$t,.975)
  
  # Store KM, ROS and MLE subsitution methods for each virus
  library(formattable)
  sav_cen_sum <- formattable(round(censtats(SaV$right, cen =  SaV$status),2))
  novgi_cen_sum <- formattable(round(censtats(NoV_GI$right, cen = NoV_GI$status),2))
  novgii_cen_sum <- formattable(round(censtats(NoV_GII$right, cen = NoV_GII$status),2))
  
  #obtain a 95% confidence interval on the mean difference between groups on the log scale
  DiffCI=function(cenobj,conf.level=0.95,ngroups=2){
    #This function requires as its argument a cenmle object
    #it is also possible to request confidence level desired
    #and the number of groups that have differences where
    #intervals are needed
    results=summary(cenobj) #they need to pass the fn a cenmle object
    variance=results[8]
    v2=unlist(variance)
    v3=matrix(data=v2,ncol=ngroups+1,nrow=ngroups+1)
    coef=unlist(results[7])
    diffs=coef[2:ngroups]
    vars1=diag(v3)
    ses=sqrt(vars1[2:ngroups])
    #remember this is essentially based on a z distribution
    critical1=(1-conf.level)/2
    critical2=abs(qnorm(critical1))
    width=critical2*ses
    163
    #need to get the value of the difference to put in the middle!!
    lls=diffs-width
    uls=diffs+width
    interval=cbind(lls,uls)
    colnames(interval)=c("lower","upper")
    return(interval)
  }#ends DiffCI
  
  # difference in the means of the log distributions associated with the p-value
  # non parametric comparison for more than two groups
  contrasts(clean$variable)<- contr.treatment(3)
  clean$variable <- ordered(clean$variable, c("SaV", "NoV_GI", "NoV_GII"))
  fitcenmle<- with(clean,NADA::cenmle(obs=right,censored=status,group=variable ,dist="lognormal", conf.int = 0.95))
  summary(fitcenmle)
  DiffCI(cenobj=fitcenmle,conf.level=0.95,ngroups=3)
  #  p value indicates tha NoV GI is not significantly different to GII  or SaV
  
  # MANN Whitney rank test, must choose one CL, cannot Work on more than one group, did not use
  
  # Peto Prentice, or generalized Wilcoxon test
  virus.Wilcox<-cendiff(obs=clean$right,censored=clean$status,groups=clean$variable,rho=1)
  # low p value implies that the information in the data that can be attributed to the arrangement of observations below LOQ/LOD are relatively AS important as the information found in the number of observations below and above LOQ/LOD
  
  # now compare NoV GI and NoV GII and SaV separately 
  # no difference between GI and GII
  virus2G <- clean[clean$variable=="NoV_GII" | clean$variable== "SaV", ]
  virus.nonparfit2G <- with(virus2G, cendiff(obs= right, censored = status, groups = variable))
  #  p value indicates tha NoV GII and GI are significantly different to SaV
  
  # now compare treatment groups separately 
  treatment2G <- clean[clean$treatment=="0" | clean$treatment== "1", ]
  treatment.nonparfit2G <- with(treatment2G, cendiff(obs= right, censored = status, groups = treatment))
  #  p value indicates tha treatment groups are significantly different  p= <2e-16 for all viruses
  
  # compare treatment group for each virus 
  # sav
  treatment_sav <- SaV[SaV$treatment=="0" | SaV$treatment== "1", ]
  treatment.nonparfit_sav <- with(treatment_sav, cendiff(obs= right, censored = status, groups = treatment))
  #  p value indicates tha treatment groups are significantly different  p= 4e-05 
  
  # novgi
  treatment_NoV_GI <- NoV_GI[NoV_GI$treatment=="0" | NoV_GI$treatment== "1", ]
  treatment.nonparfit_NoV_GI <- with(treatment_NoV_GI, cendiff(obs= right, censored = status, groups = treatment))
  #  p value indicates tha treatment groups are significantly different   p= 2e-08 
  
  # novgii
  treatment_NoV_GII <- NoV_GII[NoV_GII$treatment=="0" | NoV_GII$treatment== "1", ]
  treatment.nonparfit_NoV_GII <- with(treatment_NoV_GII, cendiff(obs= right, censored = status, groups = treatment))
  #  p value indicates tha treatment groups are significantly different   p= 5e-14  
  
  