setwd("\\\\mkvx341/homeshares3$/Amy.Fitzpatrick/Poster_Paper preparation/SaV")

Install_And_Load <- function(Required_Packages)
{
  Remaining_Packages <- Required_Packages[!(Required_Packages %in% installed.packages()[,"Package"])];
  
  if(length(Remaining_Packages)) 
  {
    install.packages(Remaining_Packages);
  }
  for(package_name in Required_Packages)
  {
    library(package_name,character.only=TRUE,quietly=TRUE);
  }
}

# This is the list of the required packages to operate the script
Required_Packages <- c("lubridate", "zoo", "ggplot2", "scales", "wesanderson", "magrittr", "dplyr",
                       "tidyverse", "xlsx", "xlsx", "rJava", "data.table", "reshape","purrr", "varhandle",
                       "hablar", "devtools", "ggcorrplot", "r2excel")

# Call the Function Install_And_Load
Install_And_Load(Required_Packages)

# r2Excel must be downloaded directly from github as current version cannot run with current R statistics version
install_github("kassambara/r2excel")

if(!require(devtools)) install.packages("devtools")
devtools::install_github("kassambara/ggcorrplot")
library(ggcorrplot)

options(StringsAsFactors=F)

#load virus rawdata
virus <- read.xlsx("./rawdata020419.xlsx", sheetIndex = 1)

# keep only necessary columns of virus data
virus<- virus[,c(1,3,7,11,12,17,20,22,25,28,29,33)]

# set names for lists
organisation <- c("Achill", "Carlingford", "Dungarvan", "Haven", "IPO", "Kellys", "WildAtlantic")

#rename date.sampled to date
names(virus)[names(virus)=="Date.sampled"] <- "date"

#remove end product samples
product_type <- split(virus, virus$Product.type)
production <- product_type$`Production area`

# split by organisation
#virus_organisation <- split(virus, virus$Organisation)
virus_organisation <- split(production, production$Organisation)

# Load rainfall data from met eireann. 
Achill_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 1)
Carlingford_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 2)
Dungarvan_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 3)
Haven_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 4)
IPO_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 5)
Kellys_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 6)
WildAtlantic_rain <- read.xlsx("./Environmental_data/precipitation_met.xlsx", sheetIndex = 7)

# Fix Haven rainfall to numeric
Haven_rain <- Haven_rain %>%
          convert(num(rain))

rain_list <-list(Achill_rain, Carlingford_rain, Dungarvan_rain, Haven_rain, IPO_rain, Kellys_rain, WildAtlantic_rain)

# Merge all rainfall data by date
all_rain <- Reduce(function(x,y) merge(x,y, all=TRUE), list(Achill_rain, Carlingford_rain,Dungarvan_rain, Haven_rain, 
                                                            IPO_rain, Kellys_rain, WildAtlantic_rain))

# Introduce columns calculating cumulative rainfall every 4 days, every 7 days and average monthly rain
# insert reference to paper using culumlative weather data
options(digits=2)

# Function to add columns documenting rain 4,7 and 14 days previous to sampling data. 
rainfall_fun <- function(dataframe){
  dataframe %>%
  mutate(Rain_4 =rollsumr(rain, k = 4, fill = NA)) %>%
  mutate(Rain_mean_4 = rollmeanr(rain, k = 4, fill = NA))%>%
  mutate(Rain_14 =rollsumr(rain, k = 14, fill = NA))%>%
  mutate(Rain_mean_14 =rollmeanr(rain, k = 14, fill = NA))
}

# Apply rainfall_fun to all dataframes in all_rain
rainfall <- lapply(rain_list, rainfall_fun)

# assing names to lists
rain <- setNames(rainfall, organisation)
virus <-  setNames(virus_organisation, organisation)
       
# merge virus and rainfall data for each organisation 
merged_files <- lapply(unique(c(names(rain), names(virus))), function(x) merge(rain[[x]], virus[[x]], by ="date", all =T))
merged_files <- setNames(merged_files, organisation)

#plot virus and precipitation across the study period. 
## action loop this to create outputs through function 
library(RColorBrewer)
pal <- c('#ffffd9','#edf8b1','#c7e9b4','#7fcdbb','#41b6c4','#1d91c0','#225ea8','#253494','#081d58')


# reset virus or rain data in x and y aes if you want to look at different correlations
plot_virus_rain <- function(organisation, col1,col2,name){
  rain_param <- organisation[[col1]]
  virus_param <- organisation[[col2]]
  yaxis2 <- paste0(col2)
  Virus_rain <- organisation %>% ggplot()+
             geom_area(mapping = aes(x=date, y =  rain_param),fill = '#c7e9b4') +
              geom_jitter(mapping = aes(x = date, y =   virus_param),  colour = "#081d58",size = 2)+
              scale_x_date(labels = date_format("%b/%y"))+
              scale_y_continuous(sec.axis = sec_axis(~.*21, name= yaxis2), 
                         limits = c(0,70))+
              ggtitle(name)
    
  ggsave(paste0(name, "_virus_rain", sep= " "), path = "./plots/",dpi=72, device= "png")
  
}

#  names for lists
organisation_N <- c("Achill", "Carlingford", "Dungarvan", "Haven", "IPO", "Kellys", "WildAtlantic")
name <- names(merged_files)

# create plot for each 
Map(f = plot_virus_rain, merged_files, "Rain_4","SaV.copies.g", name)

#plot correlation between virus and precipitation 
## action loop this to create outputs through function 
cor_virus_rain <- function(myList,name){
 newList <- lapply(myList, function(x) x[(names(x) %in% c("rain", "Rain_4", "Rain_mean_4", "Rain_14", "Rain_mean_14",
                                            "NoV.GI.copies.g.or..100.ml", "NoV.GII..copies.g.or..100.ml", "Sav.copies.g"))])
 complete_List <- lapply(newList, na.omit)
 M <- lapply(complete_List, cor_pmat)
 plots <- lapply(M, ggcorrplot, hc.order = TRUE, outline.col = "white")

lapply(plots, ggsave, paste0(name, "cor", sep= " "), path = "./plots/",dpi=72, device= "png")
}

newList <- merged_files$Dungarvan[(names(merged_files$Dungarvan) %in% c("rain", "Rain_4", "Rain_mean_4", "Rain_14", "Rain_mean_14",
                                                         "NoV.GI.copies.g.or..100.ml", "NoV.GII..copies.g.or..100.ml", "Sav.copies.g"))]
complete_List <- na.omit(newList)
M <- cor_pmat(complete_List)
plots <-ggcorrplot(M, hc.order = TRUE, outline.col = "white")
ggsave(plots, paste0("Dungarvan_cor", sep= " "), path = "./plots/",dpi=72, device= "png")
lapply(plots, ggsave, paste0(name, "cor", sep= " "), path = "./plots/",dpi=72, device= "png")

# create plot for each 
cor_virus_rain(merged_files,name)


# linear regression plot between significant factors in correlation matrix
## action loop this to create outputs through function 
linear_reg <- function(myList, col1, col2,name){
  
  plot_lm <- function(df, col1, col2){
  rain_param <- df[[col1]]
  virus_param <- df[[col2]]
  df %>%  ggplot(mapping =aes(x= rain_param, y= virus_param))+
      geom_smooth(span = 0.3,method = lm, se = FALSE)+
    geom_point() 
  }
plots <- lapply(myList, plot_lm,col1, col2)
lapply(plots, ggsave, paste0(name, "lm", sep= " "), path = "./plots/",dpi=72, device= "png")
}
plot_lm <- function(df, col1, col2){
  rain_param <- df[[col1]]
  virus_param <- df[[col2]]
  df %>%  ggplot(mapping =aes(x= rain_param, y= virus_param))+
    geom_smooth(span = 0.3, se = FALSE)+
    geom_point() 
}
plot_lm(merged_files$Carlingford, "Rain_4","NoV.GI.copies.g.or..100.ml" )
plot_lm(merged_files$Dungarvan, "Rain_4","NoV.GI.copies.g.or..100.ml" )
fit1 <- function(myList, col1, col2){
  
      fit<- function(df, col1, col2){
        rain_param <- df[[col1]]
        virus_param <- df[[col2]]
        lm(rain_param ~  virus_param)
      }
lapply(myList, fit,col1, col2)
}

fit1(merged_files, "Rain_4","NoV.GI.copies.g.or..100.ml")
linear_reg(merged_files, col1 ="Rain_4",col2 ="NoV.GI.copies.g.or..100.ml",name)
