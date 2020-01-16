# mcmc on datasets based on results from sum-stats
library(PoweR)
library(rjags)
library(rstan)
library(gdata)
library(bayesplot)

# source custom functions
source('scripts/custom_functions.R')

# start with production area SaV
# load results from sum-stats, where parameters of distributed estimated with MLE from EnvStats
source('scripts/sum-stats.R')
m <-  GII_MLE$NoV_GII_pa$parameters[[1]]
s <-  GII_MLE$NoV_GII_pa$parameters[[2]]

modelString = "
  model {
    for (i in 1:6) {
      x[i] ~ lnorm(mu, 1)      # uncensored data
    } 
    for (i in 7:9) {
      x[i] ~ lnorm(mu, 1)C(143,) # censored data
    }

    mu ~ dunif(0, 100)
  }
"

my.data.cn[my.data.cn==8] <- NA # convert 8 to NA

data.list = list(
  x = my.data.cn
)

run.model(modelString, samples=c("mu", "x[7]"), data=data.list, chainLength=10000)