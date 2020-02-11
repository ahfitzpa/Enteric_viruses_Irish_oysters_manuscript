#load virus rawdata
FoVIRA <- readxl::read_excel("data/rawdata/rawdata020419.xlsx") 

# Load relevant tidyverse libraries for piping
library(tidyverse)
library(readxl)
library(magrittr)
library(data.table)
library(zoo)

# BEWARE This is a long pipe 
# Here we prepare the dataset we wished we had received
# If this pipe does not produce results that you expected, break pipe up to inspect the location of error

# set LOQ and LOD parameters (NoV GI/GII and SaV) for filtering the gc/g data
LOQN <- 100
LODN <- 20
LOQS <- 163
LODS <- 143

# Consider all values below the LOQ and LOD to be censored under multiple limits
# KM, MLE and ROS accept multiple limits of detection 


clean_FoVIRA1 <- FoVIRA %>%
           janitor::clean_names()  %>% #  clean names to remove white sapces and non programming characters
  
           dplyr::select('lab_number', 'date_sampled', 'organisation', 'product_type', 'depurated',
                  'no_v_gi', 'no_v_gi_copies_g_or_100_ml', "no_v_gii" ,"no_v_gii_copies_g_or_100_ml",
                  "sa_v", "sa_v_copies_g")  %>% # remove unnecesary columns
  
           dplyr::rename(date = 'date_sampled' ,NoV_GI = 'no_v_gi', NoV_GII = "no_v_gii",
                  NoV_GI_copies = 'no_v_gi_copies_g_or_100_ml', NoV_GII_copies =  "no_v_gii_copies_g_or_100_ml",  
                  SaV = "sa_v",  SaV_copies ="sa_v_copies_g")  %>% # review column names and rename for ease of later analysis
  
            # add logical columns to reflect if data is <lOD and/or <LOQ= LOD
            mutate(NoV_GI_loq = ifelse(NoV_GI_copies >= LODN & NoV_GI_copies <= LOQN
                                       &  NoV_GI_copies >= 0, TRUE, FALSE)) %>%
            mutate(NoV_GII_loq =ifelse( NoV_GII_copies >= LODN &  NoV_GII_copies <=  LOQN
                                       &  NoV_GII_copies >= 0,TRUE, FALSE)) %>%
            mutate(SaV_loq = ifelse(SaV_copies >= LODS & SaV_copies <= LOQS
                                    &  SaV_copies  >= 0, TRUE, FALSE)) %>%
            mutate(NoV_GI_lod = ifelse(NoV_GI_copies >= 0 & NoV_GI_copies <= LODN, TRUE, FALSE)) %>%
            mutate(NoV_GII_lod =ifelse( NoV_GII_copies  >= 0 &  NoV_GII_copies <= LODN,TRUE, FALSE)) %>%
            mutate(SaV_lod = ifelse(SaV_copies >= 0 & SaV_copies <= LODS  ,TRUE, FALSE)) %>%
  
            #Make left bound columns
            # A left censor value is lower limit
            # this is based on the logical factors stored in the virus_loq/virus_lod columns
            mutate(NoV_GI_left= ifelse(NoV_GI_loq== TRUE, LODN , ifelse(NoV_GI_lod== TRUE,0, NoV_GI_copies))) %>%
            mutate(NoV_GII_left = ifelse(NoV_GII_loq== TRUE, LODN , ifelse(NoV_GII_lod== TRUE, 0,NoV_GII_copies))) %>%
            mutate(SaV_left = ifelse(SaV_loq== TRUE, LODS ,ifelse(SaV_lod== TRUE, 0,SaV_copies)))  %>%
            
            # Make right bound columns
            # A left censored value is one that is known only to be less than some value, so right column is upper limit
            mutate(NoV_GI_right= ifelse(NoV_GI_loq== TRUE, LOQN,ifelse(NoV_GI_lod== TRUE, LODN  , NoV_GI_copies))) %>% 
            mutate(NoV_GII_right = ifelse(NoV_GII_loq== TRUE, LOQN,ifelse(NoV_GII_lod== TRUE, LODN , NoV_GII_copies))) %>%
            mutate(SaV_right = ifelse(SaV_loq== TRUE, LOQS, ifelse(SaV_lod== TRUE, LODS, SaV_copies))) %>%
            
            #Add column to indicate if value censored or not
            # All values <=100 are censored
            mutate(censored_GI= ifelse(NoV_GI_right >= 0 & NoV_GI_right <=100  , TRUE,FALSE))%>%
            mutate(censored_GII= ifelse( NoV_GII_right >= 0 & NoV_GII_right <=100 , TRUE,FALSE))%>%
            mutate(censored_SaV= ifelse(SaV_right <=163 & SaV_right >= 0,TRUE,FALSE)) %>%
  
            #Add column covariate to indicate end product or production area, 1,0
            mutate(treatment= ifelse(product_type ==  "End product", 1,0)) %>%
            
          # combine all viruses into variable column, all copies/concentration data into detected column 
          gather(variable, value, -c(lab_number,date, organisation,product_type, depurated,
                                              treatment)) %>%

          # expand melted data table with specific column for detected virus, left/right censor and indicator for whether value was censored
          # add in columns
          # don't use paste for adding in values as it will paste as character not numeric
          mutate(status=  if_else(variable %like% "censored",value , 'NA')) %>%
          mutate(left = if_else((variable  %like% "_left"), value,'NA')) %>%
          mutate(right = if_else((variable  %like% "_right"), value, 'NA')) %>%
          mutate(detected = if_else((variable  %like% "copies"),value,'NA')) %>%
          mutate(positive = if_else(value  %like% "Positive","1", 
                            ifelse(value %like% "Negative","0", 'NA'))) %>%
      
  
          # rename all variables back to general virus, must account for string being either side of _/.
          mutate(variable= if_else(
          str_detect(variable,".*?GII(?:_|\\.)"), paste0("NoV_GII"), 
          if_else(str_detect(variable,"(?:_|\\.)GII"), paste0("NoV_GII"),      
          if_else(str_detect(variable, ".*?GI(?:_|\\.)"), paste0("NoV_GI"), 
          if_else(str_detect(variable,"(?:_|\\.)GI"), paste0("NoV_GI"),  
          if_else(str_detect(variable, ".*?SaV(?:_|\\.)"), paste0("SaV"), 
          if_else(str_detect(variable, "(?:_|\\.)SaV"), paste0("SaV"), 
          paste0(variable))))))))  %>%
  
          
          dplyr::select( -value) %>%
          # group by key volumns, lab number and variable unqiue combination
          group_by(lab_number, variable)  %>%
          mutate_at(c("right", "left", "detected", "positive"), ~as.numeric(., na.rm = TRUE)) %>%
          # combine rows by only keeping last row with value in set groups, na.locf function
          mutate_each(funs(na.locf(., na.rm = FALSE, fromLast = FALSE))) %>%
          filter(row_number()==n())   %>%
          ungroup() 
  
# alternatively consider all values below the LOD to be censored under one limit, for use in MLE methods 
# KM can only accept multiple limits of detection 

clean_FoVIRA <- FoVIRA %>%
  janitor::clean_names()  %>% #  clean names to remove white spaces and non programming characters
  
  dplyr::select('lab_number', 'date_sampled', 'organisation', 'product_type', 'depurated',
                'no_v_gi', 'no_v_gi_copies_g_or_100_ml', "no_v_gii" ,"no_v_gii_copies_g_or_100_ml",
                "sa_v", "sa_v_copies_g")  %>% # remove unnecesary columns
  
  dplyr::rename(date = 'date_sampled' ,NoV_GI = 'no_v_gi', NoV_GII = "no_v_gii",
                NoV_GI_copies = 'no_v_gi_copies_g_or_100_ml', NoV_GII_copies =  "no_v_gii_copies_g_or_100_ml",  
                SaV = "sa_v",  SaV_copies ="sa_v_copies_g")  %>% # review column names and rename for ease of later analysis
  
  # add logical columns to reflect if data is <lOD and/or <LOQ= LOD
  mutate(NoV_GI_loq = ifelse( NoV_GI_copies <= LOQN  &  NoV_GI_copies >= 0, TRUE, FALSE)) %>%
  mutate(NoV_GII_loq =ifelse(  NoV_GII_copies <=  LOQN &  NoV_GII_copies >= 0,TRUE, FALSE)) %>%
  mutate(SaV_loq = ifelse(SaV_copies <= LOQS &  SaV_copies  >= 0, TRUE, FALSE)) %>%

  #Make left bound columns
  # A left censor value is lower limit
  # this is based on the logical factors stored in the virus_loq/virus_lod columns
  mutate(NoV_GI_left= ifelse(NoV_GI_loq== TRUE, 0 , NoV_GI_copies)) %>%
  mutate(NoV_GII_left = ifelse(NoV_GII_loq== TRUE, 0, NoV_GII_copies)) %>%
  mutate(SaV_left = ifelse(SaV_loq== TRUE,0,SaV_copies))  %>%
  
  # Make right bound columns
  # A left censored value is one that is known only to be less than some value, so right column is upper limit
  mutate(NoV_GI_right= ifelse(NoV_GI_loq== TRUE, LOQN , NoV_GI_copies)) %>% 
  mutate(NoV_GII_right = ifelse(NoV_GII_loq== TRUE, LOQN,NoV_GII_copies)) %>%
  mutate(SaV_right = ifelse(SaV_loq== TRUE, LOQS, SaV_copies)) %>%
  
  #Add column to indicate if value censored or not
  # All values <=100 are censored
  mutate(censored_GI= ifelse(NoV_GI_right >= 0 & NoV_GI_right <=100  , TRUE,FALSE))%>%
  mutate(censored_GII= ifelse( NoV_GII_right >= 0 & NoV_GII_right <=100 , TRUE,FALSE))%>%
  mutate(censored_SaV= ifelse(SaV_right <=163 & SaV_right >= 0,TRUE,FALSE)) %>%
  
  #Add column covariate to indicate end product or production area, 1,0
  mutate(treatment= ifelse(product_type ==  "End product", 1,0)) %>%
  
  # combine all viruses into variable column, all copies/concentration data into detected column 
  gather(variable, value, -c(lab_number,date, organisation,product_type, depurated,
                             treatment)) %>%
  
  # expand melted data table with specific column for detected virus, left/right censor and indicator for whether value was censored
  # add in columns
  # don't use paste for adding in values as it will paste as character not numeric
  mutate(status=  if_else(variable %like% "censored",value , 'NA')) %>%
  mutate(left = if_else((variable  %like% "_left"), value,'NA')) %>%
  mutate(right = if_else((variable  %like% "_right"), value, 'NA')) %>%
  mutate(detected = if_else((variable  %like% "copies"),value,'NA')) %>%
  mutate(positive = if_else(value  %like% "Positive","1", 
                            ifelse(value %like% "Negative","0", 'NA'))) %>%
  
  
  # rename all variables back to general virus, must account for string being either side of _/.
  mutate(variable= if_else(
    str_detect(variable,".*?GII(?:_|\\.)"), paste0("NoV_GII"), 
    if_else(str_detect(variable,"(?:_|\\.)GII"), paste0("NoV_GII"),      
            if_else(str_detect(variable, ".*?GI(?:_|\\.)"), paste0("NoV_GI"), 
                    if_else(str_detect(variable,"(?:_|\\.)GI"), paste0("NoV_GI"),  
                            if_else(str_detect(variable, ".*?SaV(?:_|\\.)"), paste0("SaV"), 
                                    if_else(str_detect(variable, "(?:_|\\.)SaV"), paste0("SaV"), 
                                            paste0(variable))))))))  %>%
  
  
  dplyr::select( -value) %>%
  # group by key volumns, lab number and variable unqiue combination
  group_by(lab_number, variable)  %>%
  mutate_at(c("right", "left", "detected", "positive"), ~as.numeric(., na.rm = TRUE)) %>%
  # combine rows by only keeping last row with value in set groups, na.locf function
  mutate_each(funs(na.locf(., na.rm = FALSE, fromLast = FALSE))) %>%
  filter(row_number()==n())   %>%
  ungroup() 

          # save this dataset as clean dataset in csv file for use in other scripts, location should be within rproject folder
          write_csv(clean_FoVIRA, path = "data/clean.csv")
          
