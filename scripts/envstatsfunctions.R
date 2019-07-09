
library(EnvStats)
# function to apply MLE gamma fit for sav
sav_envstats_mle <-  function(df)
{
  
 with(df,
      EnvStats::egammaAltCensored(right, status, 
                      censoring.side = "left",
                      method = "mle",
                      ci =TRUE))

}

# function to apply MLE lnorm fit for NoV
nov_envstats_mle <-  function(df)
{
  
  with(df,
       EnvStats::elnormAltCensored(right, status, 
                         censoring.side = "left",
                         method = "mle",
                         ci =TRUE))
  
}

#  apply MLE lognormal or gamma for each virus group 
SaV_MLE <- SaV_list %>% lapply(sav_envstats_mle)
GI_MLE <- NoV_GI_list %>% lapply(nov_envstats_mle)
GII_MLE <-  NoV_GII_list %>% lapply(nov_envstats_mle)

# Using results of MLE  to calculate the mean
mle_results_envstats <- function(listestimateCensored) {
  output <- list()
  
  for(i in seq_along(listestimateCensored)){ 
    output[i] <- listestimateCensored[[i]][[6]][[1]]
  }
  output
}

# parameter estiamtes for MLE models and PA, total datasets summary results
#  RESULTS order end product, production area and total
SaV_mle_results <- mle_results_envstats(SaV_MLE) %>% rbind()
GI_mle_results <- mle_results_envstats(GI_MLE) %>% rbind()
GII_mle_results <-  mle_results_envstats(GII_MLE) %>% rbind()

# Are SaV production and NoV GI different, p value = 0.09757143
twoSampleLinearRankTestCensored(SaV_list$SaV_pa$right,SaV_list$SaV_pa$status, 
   NoV_GI_list$NoV_GI_pa$right,NoV_GI_list$NoV_GI_pa$status, 
   censoring.side = "left", test =  "peto-peto"
   )

# Are SaV production and NoV GII different, p value = 0.00013
twoSampleLinearRankTestCensored(SaV_list$SaV_pa$right,SaV_list$SaV_pa$status, 
                          NoV_GII_list$NoV_GII_pa$right,NoV_GII_list$NoV_GII_pa$status, 
                          censoring.side = "left", test =  "peto-peto"
)

# Are NoV GI production and NoV GII different, p value = 0.1466445
twoSampleLinearRankTestCensored( NoV_GI_list$NoV_GI_pa$right,NoV_GI_list$NoV_GI_pa$status, 
                                NoV_GII_list$NoV_GII_pa$right,NoV_GII_list$NoV_GII_pa$status,
                                censoring.side = "left", test =  "peto-peto"
)

# Are NoV GI production and NoV GI end product different, p value =  2.317846e-08
twoSampleLinearRankTestCensored( NoV_GI_list$NoV_GI_pa$right,NoV_GI_list$NoV_GI_pa$status, 
                                 NoV_GI_list$NoV_GI_ep$right,NoV_GI_list$NoV_GI_ep$status,
                                 censoring.side = "left" , test =  "peto-peto"
)

# Are nov NoV GII production and NoV GII end product different, p value =  5.12923e-14
twoSampleLinearRankTestCensored( NoV_GII_list$NoV_GII_pa$right,NoV_GII_list$NoV_GII_pa$status, 
                                 NoV_GII_list$NoV_GII_ep$right,NoV_GII_list$NoV_GII_ep$status,
                                 censoring.side = "left" , test =  "peto-peto"
)

