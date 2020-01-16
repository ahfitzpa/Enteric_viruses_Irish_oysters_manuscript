############################################################################################################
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
# low p value implies that the information in the data that can be attributed to the arrangement of observations below LOQ/LOD 
# are relatively AS important as the information found in the number of observations below and above LOQ/LOD

# now compare NoV GI and NoV GII and SaV separately 
# no difference between GI and GII
virus2G <- clean[clean$variable=="NoV_GII" | clean$variable== "SaV", ]
virus.nonparfit2G <- with(virus2G, cendiff(obs= right, censored = status, groups = variable))
# compare NADA outputs to test for significant differents

#  p value indicates tha NoV GII and GI are significantly different to SaV

# now compare treatment groups separately 
treatment2G <- clean[clean$treatment=="0" | clean$treatment== "1", ]
treatment.nonparfit2G <- with(treatment2G, cendiff(obs= right, censored = status, groups = treatment))
#  p value indicates tha treatment groups are significantly different  p= <2e-16 for all viruses

############################################################################################################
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
