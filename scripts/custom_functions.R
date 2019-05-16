# all user defined functions used in the FoVIRA project

# create functions to measure % prevalence 
check_pos <- function (x) {
    x  %>%
    group_by(positive) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure sav % prevalence below LOQ
sav_pos_LOQ <- function (x) {
    x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 163 & detected > 0) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure nov % prevalence below LOQ
nov_pos_LOQ <- function (x) {
    x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 100 & detected > 0) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure sav % prevalence below LOD
sav_pos_LOD <- function (x) {
    x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 143 & detected > 0) %>%
    summarise((n()/ nrow(.))*100) 
}

# create functions to measure nov % prevalence below LOD
nov_pos_LOD <- function (x) {
    x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 20 & detected > 0) %>%
    summarise((n()/ nrow(.))*100)
}

# Make sure to call dplyr library when using rename as rename also exists in reshape package

# function to create dataframe of sav prevalence results
sav_prevalence <- function(x) {
  dplyr::bind_cols(check_pos(x), sav_pos_LOQ(x), sav_pos_LOD(x)) %>%
    janitor::clean_names() %>%
    dplyr::rename(prevalence=n_nrow_100, less.loq = n_nrow_1001, less.lod =n_nrow_1002) %>%
    dplyr::select(positive, prevalence, less.loq, less.lod)
}

# function to create dataframe of nov prevalence results
nov_prevalence <- function(x) {
  dplyr::bind_cols(check_pos(x), nov_pos_LOQ(x), nov_pos_LOD(x)) %>%
    janitor::clean_names() %>%
    dplyr::rename(prevalence=n_nrow_100, less.loq = n_nrow_1001, less.lod =n_nrow_1002) %>%
    dplyr::select(positive, prevalence, less.loq, less.lod)
}

# GGsurv plot with table indicating level of censoring
plot_surv <- function(x,y) {
  ggsurvplot(
    x,                     # survfit object with calculated statistics.
    data = y,             # data used to fit survival curves.
    risk.table = TRUE,       # show risk table.
    pval = TRUE,             # show p-value of log-rank test.
    conf.int = TRUE,         # show confidence intervals for 
    # point estimates of survival curves.
    palette = c("#E7B800", "#2E9FDF"),
    xlim = c(0,1800),         # present narrower X axis, but not affect
    # survival estimates.
    xlab = "gc/g of DT",   # customize X axis label.
    break.time.by = 200,     # break X axis in time intervals by 500.
    ggtheme = theme_light(), # customize plot and risk table with a theme.
    risk.table.y.text.col = T,# colour risk table text annotations.
    risk.table.height = 0.25, # the height of the risk table
    risk.table.y.text = FALSE,# show bars instead of names in text annotations
    # in legend of risk table.
    ncensor.plot = TRUE,      # plot the number of censored subjects at time t
    ncensor.plot.height = 0.25,
    conf.int.style = "step",  # customize style of confidence intervals
    surv.median.line = "hv",  # add the median survival pointer.
    legend.labs = c("Production area", "End Product")   # change legend labels.
  )
}

#  confidence interval correspond to the 2.5th and 97.5 th percentiles of the values obtained for the 500 bootstrap samples.
mean.ros <- function(dat){
  mean(NADA::ros(dat$right,dat$status))
}

## confidence interval for the 75th percentile, 500 bootstrap samples
quan.ros <- function(dat,p=.75){
  quantile(ros(dat$right,dat$status),p)
}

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

#set formating function for table outputs
tbl_format <- function (x) {
  x %>% 
    kable(format = "latex", booktabs = T) %>%
    kable_styling(latex_options = c( "hold_position"),
                  position = "float_right", full_width = F) %>%
    add_header_above(c("Goodness of fit for each distribution" =6))%>% 
    kableExtra::kable_as_image(save_kable("./tables/gof.pdf"))
  
}

# create function to output dataframe of shape parameters for log normal distrbution
LN_fits <- function(list) {
  data.frame(virus= c("SaV"),
             sdlog= c(list[[1]][[1]][[2]]), 
             meanlog= c(list[[1]][[1]][[1]]))
}

# calculate ros
ros_month <-  function(df){
  censor <- length(which(df$status == TRUE))
  length_cens <- length(df$status)
  rate <- (censor/ length_cens)
  
  # cannot calculate ros if all values are censored, so remove months where all values are censored
  #  some data frames are empty as there were no oysters sampled for that specific on that day 
  if (is.na(df)) {
    output <- data.frame(obs = c(rep_len(NA,length.out=1)),
                         censored = c(rep_len(NA,length.out=1)),
                         pp = c(rep_len(NA,length.out=1)),
                         modeled = c(rep_len(NA,length.out=1)))
    } else if (length(df$status == TRUE) == length(df$status)) { 
      output <- data.frame(obs = c(df$right),
                           censored =c(df$status),
                           pp = c(rep_len(NA, length.out= length_cens)),
                           modeled = c(rep_len(NA, length.out=length_cens)))
    } else if (rate > 0.99 ){
      output <- data.frame(obs = c(df$right),
                           censored =c(df$status),
                           pp = c(rep_len(NA, length.out= length_cens)),
                           modeled = c(rep_len(NA, length.out=length_cens)))
    } else {
      # apply ROS to each monthly subset
      output <- NADA::cenros(df$right, df$status)
       }
    }

# Using results of ROS to calculate the geometric mean, median and maximum for production area
descp_stats <- function(x) {
  df <- x
  # if all items are censored
  censor <- length(which(df$censored == TRUE)) == length(df$censored)
  #could not model ros for all month
if (censor == T) { # if all items are censored
            
          output <- data.frame(geom_mean =c(ifelse(df$obs== 143, 81.5, 20)),
                                median =c(ifelse(df$obs== 143, 81.5, 20)),
                                mean =c(ifelse(df$obs== 143, 81.5, 20)),
                                sd =c(rep_len(NA, length.out= length(df$obs))),
                                maximum =c(rep_len(df$obs[[1]], length.out= length(df$obs)))
            )
          } else {
    output <- data.frame(geom_mean =c(psych::geometric.mean(df$modeled)),
                           median = c(median(df$modeled)),
                           mean = c(mean(df$modeled)),
                           sd = c(sd(df$modeled)),
                           maximum = c(max(df$modeled))
                         )
          }
  }

if(is.null(df)) { # if dataframe is empty
  output <- data.frame(geom_mean =c(ifelse(df$obs== 143, 81.5, 20)),
                       median =c(ifelse(df$obs== 143, 81.5, 20)),
                       mean =c(ifelse(df$obs== 143, 81.5, 20)),
                       sd =c(rep_len(NA, length.out= length(df$obs))),
                       maximum =c(rep_len(df$obs[[1]], length.out= length(df$obs)))
  )}

# function to apply robust regression on order statistics fit
nada_ros <-  function(x)
{
  cenros( x$right, cen = x$status)
}

#  create function to create nada datasets
nada_cen <-  function(x)
{
  Cen(x$right, x$status, type = "left")
  
}

# Using results of ROS to calculate the geometric mean, median and maximum for all products
ROS_comb_results <- function(virus1, virus2, virus3) 
{
  library(psych)
  df  <-  data.frame(paremeter = c("geometric medan", "median", "mean", "sd","maximum"),
                     SaV = c(geometric.mean(virus1$modeled), median(virus1$modeled),mean(virus1$modeled), sd(virus1$modeled), max(virus1$modeled)),
                     GI = c(geometric.mean(virus2$modeled), median(virus2$modeled),mean(virus2$modeled), sd(virus2$modeled), max(virus2$modeled)), 
                     GII = c(geometric.mean(virus3$modeled), median(virus3$modeled),mean(virus3$modeled), sd(virus3$modeled), max(virus3$modeled)))
  return(df)
}
