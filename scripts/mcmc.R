# mcmc on datasets based on results from sum-stats
library(PoweR)
library(rjags)
library(rstan)
# source custom functions
source('scripts/custom_functions.R')

# start with production area SaV
# load results from sum-stats, where parameters of distributed estimated with MLE from EnvStats
source('scripts/sum-stats.R')
m <-  GII_MLE$NoV_GII_pa$parameters[[1]]
s <-  GII_MLE$NoV_GII_pa$parameters[[2]]
set.seed(1)
samples <- rlnorm(10000, m,s)
mean(samples)
summary(replicate(1000, mean(rlnorm(10000, m, s))))
cummean <- function(x)
  cumsum(x) / seq_along(x)

plot(cummean(samples), type="l", xlab="Sample", ylab="Cumulative mean",
     panel.first=abline(h=0, col="red"), las=1)

# Transforming the x axis onto a log scale and showing another 30 random approaches:
set.seed(1)
plot(cummean(samples), type="l", xlab="Sample", ylab="Cumulative mean",
     panel.first=abline(h=0, col="red"), las=1, log="x")
for (i in seq_len(30))
  lines(cummean(rlnorm(10000, m, s)),
        col=rgb(runif(1), runif(1), runif(1), .5))
