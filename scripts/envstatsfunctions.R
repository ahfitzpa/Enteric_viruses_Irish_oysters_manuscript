
library(EnvStats)
# function to apply MLE gamma  fit
envstats_mle <-  function(df)
{
  
 with(df,
     egammaAltCensored(right, status, 
                      censoring.side = "left",
                      method = "mle",
                      ci =TRUE))

  }


#  apply MLE lognormal for each virus group and parametric test between variables in treatment groups
SaV_MLE <- SaV_list %>% lapply(envstats_mle)
GI_MLE <- NoV_GI_list %>% lapply(envstats_mle)
GII_MLE <-  NoV_GII_list %>% lapply(envstats_mle)

# are sav production and nov gi different, p value = 0.09757143
twoSampleLinearRankTestCensored(SaV_list$SaV_pa$right,SaV_list$SaV_pa$status, 
   NoV_GI_list$NoV_GI_pa$right,NoV_GI_list$NoV_GI_pa$status, 
   censoring.side = "left", test =  "peto-peto"
   )

# are sav production and nov gii different, p value = 0.00013
twoSampleLinearRankTestCensored(SaV_list$SaV_pa$right,SaV_list$SaV_pa$status, 
                          NoV_GII_list$NoV_GII_pa$right,NoV_GII_list$NoV_GII_pa$status, 
                          censoring.side = "left", test =  "peto-peto"
)

# are nov gi production and nov gii different, p value = 0.1466445
twoSampleLinearRankTestCensored( NoV_GI_list$NoV_GI_pa$right,NoV_GI_list$NoV_GI_pa$status, 
                                NoV_GII_list$NoV_GII_pa$right,NoV_GII_list$NoV_GII_pa$status,
                                censoring.side = "left", test =  "peto-peto"
)

# are nov gi production and nov gi end product different, p value =  2.317846e-08
twoSampleLinearRankTestCensored( NoV_GI_list$NoV_GI_pa$right,NoV_GI_list$NoV_GI_pa$status, 
                                 NoV_GI_list$NoV_GI_ep$right,NoV_GI_list$NoV_GI_ep$status,
                                 censoring.side = "left" , test =  "peto-peto"
)

# are nov gii production and nov gii end product different, p value =  5.12923e-14
twoSampleLinearRankTestCensored( NoV_GII_list$NoV_GII_pa$right,NoV_GII_list$NoV_GII_pa$status, 
                                 NoV_GII_list$NoV_GII_ep$right,NoV_GII_list$NoV_GII_ep$status,
                                 censoring.side = "left" , test =  "peto-peto"
)

# Using results of MLE  to calculate the mean, median and maximum, sd and quantiles for all products
mle_results_envstats <- function(listestimateCensored) {
  output <- list()

 for(i in seq_along(listestimateCensored)){ 
 output[i] <- listestimateCensored[[i]][[6]]
 }
  output
}


# parameter estiamtes for MLE models and PA, total datasets summary results
SaV_mle_results <- mle_results_envstats(SaV_MLE) %>% as_tibble(rownames = NA)
GI_mle_results <- lapply(GI_MLE, mle_results_envstats)
GII_mle_results <-  lapply(GII_MLE, mle_results_envstats)