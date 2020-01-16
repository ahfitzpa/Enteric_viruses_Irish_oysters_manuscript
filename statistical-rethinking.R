# Grid approximation
# define grid
p_grid <- seq( from=0 , to=1 , length.out=20 )
# define prior
# prior <- rep( 1 , 20 )
# choose one of prior options to see how plot and posterior changes
# prior <- ifelse( p_grid < 0.5 , 0 , 1 )
prior <- exp( -5*abs( p_grid - 0.5 ) )
# compute likelihood at each value in grid
likelihood <- dbinom( 6 , size=9 , prob=p_grid )
# compute product of likelihood and prior
unstd.posterior <- likelihood * prior
# standardize the posterior, so it sums to 1
posterior <- unstd.posterior / sum(unstd.posterior)

plot( p_grid , posterior , type="b" ,
      xlab="probability of water" , ylab="posterior probability" )
mtext( "20 points" )

#  Quadratic approximation
library(rethinking)
globe.qa <- map(
  alist(
    w ~ dbinom(9,p) ,  # binomial likelihood
    p ~ dunif(0,1)     # uniform prior
  ), data=list(w=6) )
# display summary of quadratic approximation
precis( globe.qa )

# analytical calculation
w <- 6
n <- 9
curve( dbeta( x , w+1 , n-w+1 ) , from=0 , to=1 )
# quadratic approximation
curve( dnorm( x , 0.67 , 0.16 ) , lty=2 , add=TRUE )

# 2M1, 2M2
# define grid
data <- c('W','W', 'W')
data <- c('W','W', 'W', 'L')
data <- c('L','W', 'W', 'L', 'W', 'W', 'W')

n = length(data)
w = sum(data=='W')

p_grid <- seq(0, 1, length.out = 25)
ng = length(p_grid)

prior <- rep(1, ng)
#prior <- ifelse(p_grid<0.5, 0, 1)

likelihood <- dbinom(w, n, p_grid)

posterior <- likelihood * prior
posterior <- posterior / sum(posterior)
library(dplyr)
df <- data.frame(param=c(p_grid,p_grid),
                 prob=c(prior,posterior),
                 ptype=c(rep('prior',ng), rep('posterior',ng)))
x <- ggplot(df %>% filter(ptype=='posterior'), 
            aes(x=param, y=prob, group=ptype, color=ptype)) +
  geom_line() + geom_point()
print(x)

## 2M3
# p(Earth|Land) = P(Land|Earth)*P(Earth)/ (P(Land|Earth)*P(Earth)+P(Land|Mars)*P(Mars))
p_e_l = (1-0.7)*0.5 / ((1-0.7)*0.5 + 1.*0.5)
print(p_e_l)

## 2M4
#card1 2, p 1 
#card2 1, p 0.5
#card3 0, p 0
# by counting
card.bb.likelihood <- 2
card.wb.likelihood <- 1
card.ww.likelihood <- 0
likelihood <- c(card.bb.likelihood, card.wb.likelihood, card.ww.likelihood)
prior <- c(1,1,1)
posterior <- prior * likelihood
posterior <- posterior/sum(posterior)
posterior[1] == 2/3

# 2M5
# by counting
# by counting
card.bb.likelihood <- 2
card.wb.likelihood <- 1
card.ww.likelihood <- 0
card.bb2.likelihood <- 2
likelihood <- c(card.bb.likelihood, card.wb.likelihood, card.ww.likelihood, card.bb2.likelihood)
prior <- c(1,1,1,1)
posterior <- prior * likelihood
posterior <- posterior/sum(posterior)
# the result is sum of probabilities to draw card 1 or 4
posterior[1]+posterior[4]

# 2M6
# by counting
card.bb.likelihood <- 2
card.wb.likelihood <- 1
card.ww.likelihood <- 0
likelihood <- c(card.bb.likelihood, card.wb.likelihood, card.ww.likelihood)
prior <- c(1,2,3)
posterior <- prior * likelihood
posterior <- posterior/sum(posterior)
posterior[1] == 0.5

# 2M7
card.bb.likelihood <- 2*3 #2 blacks choices, for each there are 3 option = ww->2 + wb->1
card.wb.likelihood <- 1*2 
card.ww.likelihood <- 0
likelihood <- c(card.bb.likelihood, card.wb.likelihood, card.ww.likelihood)
prior <- c(1,1,1)
posterior <- prior * likelihood
posterior <- posterior/sum(posterior)
posterior[1] == 0.75

## Hard ####
## 2H1
# find posterior for plausibility of each pandas species following the first birth of twins
species.1.likelihood <- .1
species.2.likelihood <- .2
likelihood <- c(species.1.likelihood, species.2.likelihood)
prior <- c(1, 1)
unstandardized.posterior <- likelihood * prior
posterior <- unstandardized.posterior / sum(unstandardized.posterior)

# probability next birth is set of twins
posterior[1] * .1 + posterior[2] * .2

## 2H2
species.1.likelihood <- .1
species.2.likelihood <- .2
likelihood <- c(species.1.likelihood, species.2.likelihood)
prior <- c(1, 1)
unstandardized.posterior <- likelihood * prior
posterior <- unstandardized.posterior / sum(unstandardized.posterior)

# probability pandas is from species 1
posterior[1]

# 2H3
p_twins_A <- 0.1
p_twins_B <- 0.2
# first Bayesian update
likelihood_twins <- c(p_twins_A, p_twins_B)
prior <- c(1, 1)
posterior <- prior * likelihood_twins
posterior <- posterior/sum(posterior)

# second Bayesian update
likelihood_single <- c(1-p_twins_A, 1-p_twins_B)
prior <- posterior
posterior <- prior * likelihood_single
posterior <- posterior/sum(posterior)

posterior[1] #0.36

# alternatively it could be implemented with single update
p_twins_A <- 0.1
p_twins_B <- 0.2
# likelihood of two events (p(twins_step1 & single_step2|species=X))
likelihood_twins_single <- c(p_twins_A*(1-p_twins_A), 
                             p_twins_B*(1-p_twins_B))
prior <- c(1, 1)
posterior <- prior * likelihood_twins_single
posterior <- posterior/sum(posterior)

posterior[1] #0.36

# 2H4
#p1
likelihood_test <- c(0.8, 1-0.65)
prior <- c(1, 1)
posterior_vet <- prior * likelihood_test
posterior_vet <- posterior_vet/sum(posterior_vet)

posterior_vet[1] #0.6956522
#p2
p_twins_A <- 0.1
p_twins_B <- 0.2
likelihood_twins <- c(p_twins_A, p_twins_B)
prior <- posterior_vet
posterior <- prior * likelihood_twins
posterior <- posterior/sum(posterior)

posterior[1] #0.5333333

#R code 3.2
p_grid <- seq( from=0 , to=1 , length.out=1000 )
prior <- rep( 1 , 1000 )
likelihood <- dbinom( 6 , size=9 , prob=p_grid )
posterior <- likelihood * prior
posterior <- posterior / sum(posterior)
samples <- sample( p_grid , prob=posterior , size=1e4 , replace=TRUE )
plot( samples )
library(rethinking)
dens( samples )

# add up posterior probability where p < 0.5
sum( posterior[ p_grid < 0.5 ] )
sum( samples < 0.5 ) / 1e4
sum( samples > 0.5 & samples < 0.75 ) / 1e4
quantile( samples , 0.8 )
quantile( samples , c( 0.1 , 0.9 ) )

# 3.11
p_grid <- seq( from=0 , to=1 , length.out=1000 )
prior <- rep(1,1000)
likelihood <- dbinom( 3 , size=3 , prob=p_grid )
posterior <- likelihood * prior
posterior <- posterior / sum(posterior)
samples <- sample( p_grid , size=1e4 , replace=TRUE , prob=posterior )
PI( samples , prob=0.5 )
# The HPDI is the narrowest interval containing the specified probability mass
HPDI( samples , prob=0.5 )
p_grid[ which.max(posterior) ]
chainmode( samples , adj=0.01 )
mean( samples )
median( samples )

#  A loss function is a rule that tells you the cost associated with using any particular point estimate
sum( posterior*abs( 0.5 - p_grid ) )
loss <- sapply( p_grid , function(d) sum( posterior*abs( d - p_grid ) ) )
p_grid[ which.min(loss) ]
# this is actually the posterior median, the parameter value that splits the posterior density such
# that half of the mass is above it and half below it.

#  3.5. Practice
p_grid <- seq( from=0 , to=1 , length.out=1000 )
prior <- rep( 1 , 1000 )
likelihood <- dbinom( 6 , size=9 , prob=p_grid )
posterior <- likelihood * prior
posterior <- posterior / sum(posterior)
set.seed(100)
samples <- sample( p_grid , prob=posterior , size=1e4 , replace=TRUE )

# 3e1
mean(samples<0.2) #5e-04
mean(samples>0.8) #0.1117
mean(samples>0.2 & samples<0.8) #0.8878

# 3e4 3e5
# 20% of the posterior probability lies below which value of p?
quantile(samples, c(0.2, 0.8))

# 3E6. Which values of p contain the narrowest interval equal to 66% of the posterior probability?
HPDI( samples , prob=0.66)

# 3E7. Which values of p contain 66% of the posterior probability, assuming equal posterior probability both below and above the interval?
PI( samples , prob=0.66)  

## Medium ####
# 3m1
#Suppose the globe tossing data had turned out to be 8 water in 15 tosses.
#Construct the posterior distribution, using grid approximation. 
# Use the same flat prior as before.
p_grid <- seq( from=0 , to=1 , length.out=1000 )
prior <- rep( 1 , 1000 )
likelihood <- dbinom( 8 , size=15 , prob=p_grid )
posterior <- posterior / sum(posterior)
set.seed(100)
samples <- sample( p_grid , prob=posterior , size=1e4 , replace=TRUE )
posterior <- likelihood * prior
plot(p_grid, posterior, type='l')
p_grid[ which.max(posterior) ] #0.5335335

# 3m2
# Draw 10,000 samples from the grid approximation from above. Then use the samples to cal-
# culate the 90% HPDI for p.
set.seed(123)
samples <- sample(p_grid, prob = posterior, replace = TRUE, size = 1e+4)
hist(samples)
HPDI(samples, prob = .9) #0.3543544 0.7437437
mean(samples) #0.5295707
median(samples) #0.5305305

#3M3. 
# Construct a posterior predictive check for this model and data. 
# This means simulate the distribution of samples, averaging over the posterior uncertainty in p. 
# What is the probability of observing 8 water in 15 tosses?
n = 15
dumdata <- rbinom(10000, size=n, prob=samples)
simplehist(dumdata)
mean(dumdata==8) #0.1445

# 3m4
# Using the posterior distribution constructed from the new(8/15)data,
# now calculate the probability of observing 6 water in 9 tosses.
likelihood_6of9 <- dbinom( 6 , size=9 , prob=p_grid )
prior_6of9 <- posterior
(p_6of9 <- sum(likelihood_6of9*prior_6of9)) #0.1763898

#3M5.
# Start over at 3M1, but now use a prior that is zero below p = 0.5 and a constant above p = 0.5. 
# This corresponds to prior information that a majority of the Earth’s surface is water. 
# Repeat each problem above and compare the inferences. 
# What difference does the better prior make? 
# If it helps, compare inferences (using both priors) to the true value p = 0.7.
p_grid <- seq( from=0 , to=1 , length.out=1000 ) 
prior <- ifelse(p_grid<0.5, 0, 0.5)
likelihood <- dbinom( 8 , size=15 , prob=p_grid )
posterior <- likelihood * prior
posterior <- posterior / sum(posterior)
plot(p_grid, posterior, type='l')
p_grid[ which.max(posterior) ] # 0.5335335

# 3H1
# Using grid approximation, compute the posterior distribution for the probability of a birth being a boy. 
# Assume a uniform prior probability. 
# Which parameter value maximizes the posterior probability?
data(homeworkch3)
n_boys = sum(c(birth1, birth2))
n_ttl = length(birth1) + length(birth2)
n_pgrid = 1000
p_grid = seq(0, 1, length.out = n_pgrid)
prior = rep(1, n_pgrid)
likelihood = dbinom(n_boys, size=n_ttl, prob = p_grid)
posterior = likelihood * prior
posterior = posterior / sum(posterior)
plot(p_grid, posterior, type='l')
p_grid[which.max(posterior)] #0.5545546

# 3H2
# Using the sample function, draw 10,000 random parameter values from the posterior distribution you calculated above. 
# Use these samples to estimate the 50%, 89%, and 97% highest posterior density intervals.
n_ptrials = 1e4
p_samples = sample(p_grid,size = n_ptrials, prob = posterior, replace = TRUE)
(hpi_50 = HPDI(samples, .5))
(hpi_89 = HPDI(samples, .89))
(hpi_97 = HPDI(samples, .97))
for(w in c(.5, .89, .97)){
  hpi = HPDI(samples, w)
  print(sprintf("HPDI %d%% [%f, %f]",w*100, hpi[1], hpi[2]))
}
mean(p_samples)
median(p_samples)

# 3H3
#Use rbinom to simulate 10,000 replicates of 200 births.
#You should end up with 10,000 numbers, each one a count of boys out of 200 births.
#Compare the distribution of predicted numbers of boys to the actual count in the data (111 boys out of 200 births).
#There are many good ways to visualize the simulations, but the dens command (part of the rethinking package) is probably the easiest way in this case. 
#Does it look like the model fits the data well? 
#That is, does the distribution of predictions include the actual observation as a central, likely outcome?
n_btrials = 1e4 #birth observations
b_sample = rbinom(n_btrials, size=n_ttl, prob=p_samples)
simplehist(b_sample)
mean(b_sample) #110.9
median(b_sample) #111
dens(b_sample)
abline(v = n_boys, col = "red")

# 3H4
# Now compare 10,000 counts of boys from 100 simulated first borns only to the number of boys in the first births, birth1. 
# How does the model look in this light?
n_boys_b1 = sum(birth1)
n_ttl_b1 = length(birth1)
n_btrials = 1e4 #birth observations
b_sample = rbinom(n_btrials, size=n_ttl_b1, prob=p_samples)
simplehist(b_sample)
abline(v = n_boys_b1, col = "red")
mean(b_sample) #55.39
median(b_sample) #55
dens(b_sample)
abline(v = n_boys_b1, col = "red")
# model overestimates number of boys for the first child

# 3H5
#The model assumes that sex of first and second births are independent. 
#To check this assump- tion, focus now on second births that followed female first borns. 
#Compare 10,000 simulated counts of boys to only those second births that followed girls. 
#To do this correctly, you need to count the number of first borns who were girls and simulate that many births, 10,000 times. 
#Compare the counts of boys in your simulations to the actual observed count of boys following girls. 
#How does the model look in this light? 
#Any guesses what is going on in these data?
n_ttl_g1 = sum(birth1==0)
n_ttl_g1b2 = sum(birth2[birth1==0])
print(sprintf("there were %d boys born after first girl. There were ttl %d cases",n_ttl_g1b2,n_ttl_g1))

n_btrials = 1e4 #birth observations
b_sample = rbinom(n_btrials, size=n_ttl_g1, prob=p_samples)
mean(b_sample) #27
median(b_sample) #27
#dens(b_sample)
simplehist(b_sample)
abline(v = n_ttl_g1b2, col = "red")
# model underestimates number of boys for the second child after the first girl

# conclusion - gender of the second child is not independent from the first one