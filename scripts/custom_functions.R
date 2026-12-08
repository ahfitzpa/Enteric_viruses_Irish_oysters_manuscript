# all user defined functions used in the FoVIRA project

# create functions to measure % prevalence 
check_pos <- function (x) {
    x  %>%
    group_by(positive) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure nov degree of censoring
nov_censor <- function (x) {
  x  %>%
    group_by(detected < 100 ) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure nov degree of censoring
sav_censor <- function (x) {
  x  %>%
    group_by(detected < 163 ) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure nov % prevalence below LOQ 
sav_pos_LOQ <- function (x) {
     x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 163 & detected > 0) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure sav % prevalence below LOQ and above LOD
sav_pos_LOQ_LOD <- function (x) {
    x  %>%
    modify_if(is.character, as.factor) %>%
    filter(positive == TRUE) %>%
    dplyr::group_by(detected < 163 & detected > 143, .drop=FALSE)  %>%    #.drop=FALSE is essential for dealing with cases with zero values
    summarise((n()/ nrow(.))*100)
}

# create functions to measure nov % prevalence below LOQ 
nov_pos_LOQ <- function (x) {
  x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 100 & detected > 0) %>%
    summarise((n()/ nrow(.))*100)
}

# create functions to measure nov % prevalence below LOQ
nov_pos_LOQ_LOD <- function (x) {
    x  %>%
    filter(positive == TRUE) %>%
    group_by(detected < 100 & detected > 20) %>%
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
  rowr::cbind.fill(check_pos(x), sav_pos_LOQ(x),sav_pos_LOQ_LOD(x), sav_pos_LOD(x), sav_censor(x)) %>%
    janitor::clean_names() %>%
    dplyr::rename(prevalence=x_n_nrow_100, less.loq = x_n_nrow_100_2,loq.lod =x_n_nrow_100_3,
                  less.lod =x_n_nrow_100_4, censored= x_n_nrow_100_5) %>%
    dplyr::select(positive, prevalence, less.loq,loq.lod, less.lod, censored)%>%
    dplyr::filter(positive == TRUE)
}

# function to create dataframe of nov prevalence results
nov_prevalence <- function(x) {
    bind_cols(check_pos(x), nov_pos_LOQ(x), nov_pos_LOQ_LOD(x),nov_pos_LOD(x),nov_censor(x)) %>%
    janitor::clean_names() %>%
    dplyr::rename(prevalence=n_nrow_100, less.loq = n_nrow_1001,loq.lod =n_nrow_1002,
                  less.lod =n_nrow_1003, censored=n_nrow_1004) %>%
    dplyr::select(positive, prevalence, less.loq,loq.lod, less.lod,censored)%>%
    dplyr::filter(positive == TRUE)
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

# Using results of ROS to calculate the geometric mean, median and maximum for production area
descp_stats <- function(x) {
  df <- x
   output <- data.frame(median = c(median(df[['right']])),
                        mean = c(mean(df[['right']])),
                        sd = c(sd(df[['right']])), 
                        maximum = c(max(df[['right']])), 
                        IQR =c(IQR(df[['right']])), 
                        q10=c(quantile(df[['right']], .1)),
                        q90=c(quantile(df[['right']], .9))
   )
  return(output)
}

# plot prevalence including mean line chart and maximum levels 
library(directlabels)
plot_prevalence  <- function(df, ylim.prim, ylim.sec, b, a, UCL = NULL, LCL = NULL){ 
  ggplot2::ggplot() +
    ggplot2::geom_bar(data= df,  aes(x = date, y = freq, fill = variable), stat = "identity",
              position = ggplot2::position_dodge(width = 20,preserve = "single")) +
    ggplot2::geom_line(data= df, linetype="dashed",
              size = 1.5, aes(x = date, y = a+ df$mean *b,colour=variable),
              alpha=0.7) +
    ggplot2::geom_line(data= df, size = 1.5,aes(x = date, y = a+ df$maximum*b,colour=variable),
              alpha=0.7) +
    ggsci::scale_color_nejm()  + 
    ggplot2::scale_fill_grey(start = 0.2, end = 0.6)+
    scale_y_continuous("prevalence", limits =c(0, 1), sec.axis = sec_axis(~ (. - a)/b, name = "genome copies/g")) +
    scale_x_date(date_labels = "%m-%y", date_breaks = "1 month" )  +
    theme(axis.text.x = element_text(angle = 45),legend.position="bottom")  
}

# plot prevalence including mean line chart and maximum levels, includes facet for virus
plot_prevalence_facet  <- function(df, ylim.prim, ylim.sec, b, a, UCL = NULL, LCL = NULL){ 
  ggplot() +
    ggplot2::geom_bar(data= df,  aes(x = date, y = freq, fill = variable), stat = "identity",
     position = position_dodge(width = 20,preserve = "single"))  +
    ggplot2::geom_line(data= df, linetype="dashed",
              size = 1.5, aes(x = date, y = a+df$mean*b,colour=variable),
              alpha=0.7) +
    ggplot2::geom_line(data= df, size = 1.5,aes(x = date, y = a+df$maximum*b,colour=variable),
              alpha=0.7) +
    ggsci::scale_color_nejm() + 
    scale_fill_grey(start = 0.2, end = 0.6)+
    scale_y_continuous("prevalence",limits =c(0, 1), sec.axis = sec_axis(~ (. - a)/b, name = "genome copies/g")) +
    scale_x_date(date_labels = "%m-%y" )  +
    theme(axis.text.x = element_text(angle = 45),legend.position="bottom")  +
    facet_wrap( ~ treatment, nrow = 1) 
}

# function to apply robust regression on order statistics fit
nada_ros <-  function(x)
{
  cenros( x$right, cen = x$status, forwardT='log', reverseT='exp')
}

#statistic function to use inside censboot ROS
mean.ros <- function(GG){
  V <- GG$right;
  B <- GG$status;
  x <- try(mean(ros(V,B)))
  return(x)} 

censoredbootstrap <- function(GG){
  try(censboot(GG, mean.ros, R=Nrep))
}

# function to apply MLE gamma  fit
nada_mle <-  function(x)
{
 cenmle(x$right, cen = x$status,  conf.int=0.95,dist='lognormal')
}

#  create function to create nada datasets
nada_cen <-  function(x)
{
  Cen(x$right, x$status, type = "left")
  
}

#  create function to create nada datasets
nada_cenfit <-  function(x)
{
  cenfit(obs=x$right, censored=x$status, conf.int=0.95)
  
}

# Using results of ROS to calculate the geometric mean, median and maximum for all products
library(cvcqv)
nada_comb_results_alt <- function(virus1, virus2, virus3) 
{
  df  <-  data.frame(
        SaV = c(median=median(virus1), mean=mean(virus1),sd= sd(virus1), 
        cv = (cv_versatile(virus1$fitted.values,na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]], 
        q10=  quantile(virus1,0.1),q90 =quantile(virus1,.9)),
        NoV_GI = c(median=median(virus2),mean=mean(virus2), sd= sd(virus2),
        cv = (cv_versatile(virus2$fitted.values,na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]],
        q10= quantile(virus2,0.1),q90 =quantile(virus1,.9)), 
        NoV_GII = c(median=median(virus3),mean=mean(virus3), sd= sd(virus3), 
        cv =(cv_versatile(virus3$fitted.values,na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]],
        q10=quantile(virus3, .1),q90 =quantile(virus1,.9))
        )
  return(df)
}

nada_comb_mle_alt <- function(virus1, virus2, virus3) 
{
  df  <-  data.frame(
    SaV = c(median=median(virus1), mean=mean(virus1),sd= sd(virus1), 
            cv = (cv_versatile(mean(virus1),na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]], 
            q10=  quantile(virus1,0.1),q90 =quantile(virus1,.9)),
    NoV_GI = c(median=median(virus2),mean=mean(virus2), sd= sd(virus2),
           cv = (cv_versatile(mean(virus2),na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]],
           q10= quantile(virus2,0.1),q90 =quantile(virus1,.9)), 
    NoV_GII = c(median=median(virus3),mean=mean(virus3), sd= sd(virus3), 
            cv =(cv_versatile(mean(virus3),na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]],
            q10=quantile(virus3, .1),q90 =quantile(virus1,.9))
  )
  return(df)
}

nada_comb_mle <- function(virus1, virus2, virus3) 
{
  library(psych)
  df  <-  data.frame(paremeter = c("mean",'mean_se','mean_0.95LCL','mean_0.95UCL', "sd", 'q10','q90'),
                     SaV = c(mean(virus1), sd(virus1), quantile(virus1,0.1),quantile(virus1,.9)),
                     GI = c(mean(virus2), sd(virus2), quantile(virus2,0.1),quantile(virus1,.9)), 
                     GII = c(mean(virus3), sd(virus3), quantile(virus3, .1),quantile(virus1,.9)))
  return(df)
}
# Pull together quantile results of mean from boostrapping from ROS data
quantiles_boot <- function(boot_data)
{ 
  data.frame(
    'LCL_mean'=quantile(boot_data$t,D_LCI,na.rm=TRUE),
    'Q50_mean'= quantile(boot_data$t,D_MED,na.rm=TRUE),
    'UCL_mean'= quantile(boot_data$t,D_UCI,na.rm=TRUE),
    'original_mean'= c(boot_data$t0),
    'se_mean'=sd(boot_data$t)
  )
} 

# Using results of envstats estimateCensored (MLE, rROS, KM) to output the LCL and UCL for mean
results_envstats <- function(listestimateCensored) {
  output <- list()
  for(i in seq_along(listestimateCensored)){ 
    output[i] <- data.frame(c(listestimateCensored[[i]]$sample.size,
                              listestimateCensored[[i]]$percent.censored,
                              listestimateCensored[[i]]$parameters,
                              listestimateCensored[[i]]$interval$limits), 
                            stringsAsFactors = FALSE)
  }
  output
}

km_envstats <- function(listestimateCensored) {
  output <- list()
  for(i in seq_along(listestimateCensored)){ 
    output[i] <- data.frame(c(listestimateCensored[[i]]$sample.size,
         listestimateCensored[[i]]$percent.censored,
         listestimateCensored[[i]]$parameters,
         (cv_versatile(listestimateCensored[[i]]$parameters,na.rm = TRUE, digits = 3, method = "kelley", correction = TRUE, alpha = 0.05))[[2]][[1]], 
         listestimateCensored[[i]]$interval$limits), 
                            stringsAsFactors = FALSE)
  }
  output
}

# Output cenfit object to table format for sinking file to csv or excel
cenfit_table<- function(cenfit)
{ 
  read.table(text = capture.output(print(cenfit)),
             stringsAsFactors = FALSE,header = TRUE)
}

# Using results of MLE  to calculate the mean, median and maximum, sd and quantiles for all products
mle_results <- function(list) 
{
  mean = lapply(list, mean, na.rm = T)
  median = lapply(list, median, na.rm = T)
  sd = lapply(list, sd, na.rm = T)
  quantile = lapply(list, quantile, na.rm = T)
  return(list(mean, median, sd, quantile))
}

library(EnvStats)
# function to apply MLE gamma fit for sav using EnvStats generate mean and cv/se
sav_envstats_mle_alt <-  function(df)
{
  
  with(df,
       EnvStats::egammaAltCensored(right, status, 
                                censoring.side = "left",
                                method = "mle",
                                ci =TRUE, ci.method = 'bootstrap', n.bootstraps = 1000))
  
}
# function to apply MLE lnorm fit for NoV using EnvStats generate mean and cv/se
nov_envstats_mle_alt <-  function(df)
{
  
  with(df,
       EnvStats::elnormAltCensored(right, status, 
                                censoring.side = "left",
                                method = "mle",
                                ci =TRUE, ci.method = 'bootstrap', n.bootstraps = 1000))
  
}

# Traditional substituion descriptive statistics
trad_subs_random <- function(list) {
  output <- list()
  for(i in seq_along(list)){ 
    output[[i]] <- as.data.frame(
      c('mean'= mean(list[[i]]$random_conc),
                   'cv'=(cv_versatile(list[[i]]$random_conc,
                                           na.rm = TRUE, 
                                           digits = 3, 
                                           method = "kelley", 
                                           correction = TRUE, 
                                           alpha = 0.05
                              ))[[2]],
                   'q10'=quantile(list[[i]]$random_conc, probs =c(0.1)), 
                   'q90'=quantile(list[[i]]$random_conc, probs =c(0.9)))
    )
  }
  output
}
trad_subs_half <- function(list) {
  output <- list()
  for(i in seq_along(list)){ 
    output[[i]] <- as.data.frame(
      c('mean'= mean(list[[i]]$Half_conc),
        'cv'=(cv_versatile(list[[i]]$Half_conc,
                           na.rm = TRUE, 
                           digits = 3, 
                           method = "kelley", 
                           correction = TRUE, 
                           alpha = 0.05
        ))[[2]],
        'q10'=quantile(list[[i]]$Half_conc, probs =c(0.1)), 
        'q90'=quantile(list[[i]]$Half_conc, probs =c(0.9)))
    )
  }
  output
}
trad_subs_DL <- function(list) {
  output <- list()
  for(i in seq_along(list)){ 
    output[[i]] <- as.data.frame(
      c('mean'= mean(list[[i]]$DL_conc),
        'cv'=(cv_versatile(list[[i]]$DL_conc,
                           na.rm = TRUE, 
                           digits = 3, 
                           method = "kelley", 
                           correction = TRUE, 
                           alpha = 0.05
        ))[[2]],
        'q10'=quantile(list[[i]]$DL_conc, probs =c(0.1)), 
        'q90'=quantile(list[[i]]$DL_conc, probs =c(0.9)))
    )
  }
  output
}

library(EnvStats)
# function to apply MLE lnorm fit using EnvStats generate generate quantiles. No gamma option
env_q10_mle <-  function(df)
{
  
  with(df,
       EnvStats::eqlnormCensored(right, status, 
                                 censoring.side = "left",
                                 method = "mle",
                                 p=0.1,
                                 ci =TRUE))
  
}
env_q90_mle <-  function(df)
{
  
  with(df,
       EnvStats::eqlnormCensored(right, status, 
                                 censoring.side = "left",
                                 method = "mle",
                                 p=0.9,
                                 ci =TRUE))
  
}

quantiles_env_mle <-function(listdf, env_q1,env_q2 ){
 lower <- lapply(listdf, env_q1)
 l_output <- list()
 for(i in seq_along(lower)){ 
   l_output[[i]] <- c('10th_quantile' =lower[[i]]$quantiles,
                  '10th'=  lower[[i]]$interval$limits[1],
                  '10thl'= lower[[i]]$interval$limits[2])
 }
 names(l_output) <- c('ep', 'pa', 't')
 upper  <- lapply(listdf,env_q2)
 u_output <- list()
 for(i in seq_along(upper)){ 
  u_output[[i]] <- c('90th_quantile' =upper[[i]]$quantiles,
                '90th'= upper[[i]]$interval$limits[1],
                '90th'=  upper[[i]]$interval$limits[2])
 }
 names(u_output) <- c('ep', 'pa', 't')
 total <- do.call(c, list('10th' =l_output, '90th'=u_output))
 do.call(rbind, total) %>% as.data.frame() %>% janitor::clean_names()%>%
   `colnames<-`(c("quantile_value", "LCL", "UCL"))
}

# Imputation with Q-Q Regression (rROS) function EnvStats
# Cannot use under gamma distribution
# The lower bound imputed limt (lb.impute) sets the minimum assigned value for non-detects.
# The upper bound imputed limt (ub.impute) sets the maximum assigned value for non-detects. 
nov_envstats_ros <-  function(df)
{
  
  with(df,
       EnvStats::elnormAltCensored(right, status, 
                                   censoring.side = "left",
                                   method = "rROS",
                                   ci =TRUE,ci.method = 'bootstrap',
                                   lb.impute = 0,
                                   ub.impute = 100))
  
}
sav_envstats_ros <-  function(df)
{
  
  with(df,
       EnvStats::elnormAltCensored(right, status, 
                                   censoring.side = "left",
                                   method = "rROS",
                                   ci =TRUE,ci.method = 'bootstrap',
                                   lb.impute = 0,
                                   ub.impute = 163))
  
}

# EnvStats KM non parametric method 
envstats_km <-  function(df)
{
  
  with(df,
       EnvStats::enparCensored(right, status, 
                                   censoring.side = "left",
                                   ci =TRUE,ci.method = 'bootstrap'
                               ))
  
}
env_q10_km <-  function(df)
{
  
  with(df,
       EnvStats::eqnpar(detected,
                             p=0.1,
                               ci =TRUE
       ))
  
}
env_q90_km <-  function(df)
{
  
  with(df,
       EnvStats::eqnpar(detected,
                        p=0.9,
                        ci =TRUE
       ))
  
}
# EnvStats KM non parametric method for outputting quantiles
envstats_km <-  function(df)
{
  
  with(df,
       EnvStats::enparCensored(right, status, 
                               censoring.side = "left",
                               ci =TRUE,ci.method = 'bootstrap'
       ))
  

}
# function to apply rROS lnorm fit using EnvStats generate generate quantiles. No gamma option
env_q10_rROS <-  function(df)
{
  
  with(df,
       EnvStats::eqlnormCensored(right, status, 
                                 censoring.side = "left",
                                 method = "rROS",
                                 p=0.1,
                                 ci =TRUE))
  
}
env_q90_rROS <-  function(df)
{
  
  with(df,
       EnvStats::eqlnormCensored(right, status, 
                                 censoring.side = "left",
                                method = "rROS",
                                 p=0.9,
                                 ci =TRUE))
  
}

#  add mle results to csv or excel file
mle_to_xls <- function(list, filename) {
for (i in c(1:3)){
  write.xlsx(list[i], file=paste0(filename), sheetName=paste(i), append=T)
    }
}

# calculate mle for monthly data
mle_month <-  function(df){

  if( ((length(which(df$status == FALSE)))/(length(df$status))) > 0.35 ) { 
    
    # apply cenle gamma  to each monthly subset
    output1 <- with(df,cenmle(df$right, cen = df$status,dist='weibull',conf.int=0.95)) 
    output <- data.frame(
      n = c(output1@n), 
      n.cen = c(output1@n.cen), 
      median= c(median(output1)), 
      mean= c(mean(output1)), 
      sd= c(sd(output1)), 
      max = c(max(output1@y)))
    
  } else if (df$right == 163)  { 
    output <- data.frame(
      n = c(length(df$status)),
      n.cen = c(length(df$status)),
      median =c(81.5),
      mean =c(81.5),
      sd =c(NA),
      max = c(max(df$right))
    )
    
  }  else { 
    output <- data.frame(
      n = c(length(df$status)),
      n.cen = c(length(df$status)),
      median =c(50),
      mean =c(50),
      sd =c(NA),
      max = c(max(df$right))
      )
    
    }
    return(output)
  }

# calculate mle for monthly data
mle_month_envstats <-  function(df){
  
  #  is SaV variable must be gamma distribution
  if (df$variable == 'SaV'){ 
    # must be at least two non censored values
    if( ((length(which(df$status == FALSE)))/(length(df$status))) > 0.15 ) { 
      
      # apply cenle gamma  to each monthly subset
      output1 <- with(df,
                      EnvStats::egammaCensored(right, status, 
                                               censoring.side = "left",
                                               method = "mle",
                                               ci =TRUE)) 
      output <-   data.frame(mean = c('LCL', 'UCL'), value =c (output1[[12]][[3]][[1]], output1[[12]][[3]][[2]]))
      
      # if they are all censored SaV just take LOQ
    } else {
      output <-data_frame(mean = c('LCL', 'UCL'), value= c(0, 163))
    }
    
  } else if(   ((length(which(df$status == FALSE)))/(length(df$status))) > 0.15 ){
    output1 <- with(df,
                    EnvStats::elnormCensored(right, status, 
                                             censoring.side = "left",
                                             method = "mle",
                                             ci =TRUE))
    output2 <- output1[[12]][[3]] %>% exp()
    
    output <- data.frame(mean = c('LCL', 'UCL'), value = c (output2[[1]], output2[[2]]))
  } else {
    
    output <- data_frame(mean = c('LCL', 'UCL'),value= c(0, 100))
  }
  return(output)
}

# calculate ros
ros_month <-  function(x){
  
  df <- x
  # cannot calculate ros if all values are censored, so remove months where all values are censored
  #  some data frames are empty as there were no oysters sampled for that specific on that day 
  
  if(  ((length(which(df[['status']] == FALSE)))/(length(df[['status']]))) > 0.01 ) { 
    
    # apply ROS to each monthly subset
    output <- NADA::cenros(df[['right']], df[['status']]) %>% as_tibble()
    
  } else if ( (length(df[['status']] == TRUE)) == (length(df[['status']])) ) { 
    output <- data.frame(obs = c(df[['right']]),
                         censored =c(df[['status']]),
                         pp = c(rep_len(NA, length.out=  length(df[['status']]))),
                         modeled = c(rep_len(NA, length.out= length(df[['status']]))))
    
  } else { ( ((length(which(df[['status']] == TRUE)))/(length(df[['status']]))) > 0.99 ) 
    output <- data.frame(obs = c(df[['right']]),
                         censored =c(df[['status']]),
                         pp = c(rep_len(NA, length.out= length(df[['status']]))),
                         modeled = c(rep_len(NA, length.out= length(df[['status']]))))
    
  }
  return(output)
}

# Sav 1/2 substitution method
sav_sub_half <- function(censored_df)
{
  censored_df$Half_conc<-
    ifelse((censored_df$detected < 163 & censored_df$detected> 143) ==TRUE, 
           81.5,
           if_else((censored_df$detected < 143 & censored_df$detected> 0)==TRUE, 
                   72,
                   censored_df$detected))
  return(censored_df)
}

# NoV 1/2 substitution method
nov_sub_half <- function(censored_df)
{
  censored_df$Half_conc<-
    ifelse((censored_df$detected < 100 & censored_df$detected> 49) ==TRUE, 
          50,
           if_else((censored_df$detected < 50 & censored_df$detected> 0)==TRUE, 
                   25,
                   censored_df$detected))
  return(censored_df)
}

# Sav random substitution method
sav_sub_random <- function(censored_df)
{
  censored_df$random_conc<-
    ifelse((censored_df$detected < 163 & censored_df$detected> 143) ==TRUE, 
           runif(1, 143, 163),
           if_else((censored_df$detected < 143 & censored_df$detected> 0)==TRUE, 
                   runif(1, 1, 142),
                   censored_df$detected))
  return(censored_df)
}

# NoV random substitution method
nov_sub_random <- function(censored_df)
{
  censored_df$random_conc<-
    ifelse((censored_df$detected < 100 & censored_df$detected> 49) ==TRUE, 
           runif(1, 50, 99),
           if_else((censored_df$detected < 50 & censored_df$detected> 0)==TRUE, 
                   runif(1, 1, 49),
                   censored_df$detected))
  return(censored_df)
}

# Sav DL substitution method
sav_sub_dl <- function(censored_df)
{
  censored_df$DL_conc<-
    ifelse((censored_df$detected < 163 & censored_df$detected> 143) ==TRUE, 
          163,
           if_else((censored_df$detected < 143 & censored_df$detected> 0)==TRUE, 
                  143,
                   censored_df$detected))
  return(censored_df)
}

# NoV DL substitution method
nov_sub_dl <- function(censored_df)
{
  censored_df$DL_conc<-
    ifelse((censored_df$detected < 100 & censored_df$detected> 49) ==TRUE, 
           100,
           if_else((censored_df$detected < 50 & censored_df$detected> 0)==TRUE, 
                   50 ,
                   censored_df$detected))
  return(censored_df)
}

# Use first row as column names
header.true <- function(df) {
  names(df) <- as.character(unlist(df[1,]))
  df[-1,]
}
