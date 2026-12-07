###### Respo Code for TPC Light and Dark Runs ####### 
### Created by: Nyssa Silbiger
#### Last updated on: 2025-07-26 by Maya Powell

############## Introduction to code/script ####################
## this script will help us process the raw data gathered during respirometry runs. 
## need to change for specific project/experimental variables 

### Install Packages #####
## if these packages are not yet installed, install them 
## great for updates or new users 
if ("segmented" %in% rownames(installed.packages()) == 'FALSE') install.packages('segmented')
if ("plotrix" %in% rownames(installed.packages()) == 'FALSE') install.packages('plotrix')
if ("gridExtra" %in% rownames(installed.packages()) == 'FALSE') install.packages('gridExtra')
if ("remotes" %in% rownames(installed.packages()) == 'FALSE') install.packages('remotes')
if ("LoLinR" %in% rownames(installed.packages()) == 'FALSE') install_github('colin-olito/LoLinR')
if ("chron" %in% rownames(installed.packages()) == 'FALSE') install.packages('chron')
if ("tidyverse" %in% rownames(installed.packages()) == 'FALSE') install.packages('tidyverse')
if ("here" %in% rownames(installed.packages()) == 'FALSE') install.packages('here')
if ("patchwork" %in% rownames(installed.packages()) == 'FALSE') install.packages('patchwork')
if ("PNWColors" %in% rownames(installed.packages()) == 'FALSE') install.packages('PNWColors')
if ("nls.multstart" %in% rownames(installed.packages()) == 'FALSE') install.packages('nls.multstart')
if ("rTPC" %in% rownames(installed.packages()) == 'FALSE') install.packages('rTPC')

#Read in required libraries
##### Include Versions of libraries
library(segmented)
library(plotrix)
library(gridExtra)
library(LoLinR)
library(lubridate)
#library(chron)
library(patchwork)
library(tidyverse)
library(here)
library(ggrepel)
library(reshape2)
library(car)
library(future)
library(furrr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(minpack.lm)
library(car)

############# now it's time to code ############
################################################
# get the file path

#set the path to all of the raw oxygen datasheets
## these are saved onto the computer in whatever file path/naming scheme you saved things to 
path.p<-here("Data","RespoFiles","TPC","RawO2") #the location of all your respirometry files
#you can change to individual run folders if needed

# bring in all of the individual files
filenames_final<-basename(list.files(path = path.p, pattern = "csv$", recursive = TRUE)) #list all csv file names in the folder and subfolders

#basename above removes the subdirectory name from the file, re-name as file.names.full
file.names.full<-list.files(path = path.p, pattern = "csv$", recursive = TRUE) 

#empty chamber volume
ch.vol <- 475 #mL #of small chambers 

######### Load and tidy files ###############
############################################
#Load your respiration data file, with all the times, water volumes(mL), #not doing dry weight just SA
#RespoMeta <- read_csv(here("Data","RespoFiles","Respo_Metadata_SGDDilutions_Cabral_Varari.csv"))
BioData <- read_csv(here("Data","RespoFiles","TPC","Fragment_Measurements_TPC.csv"))

RespoMeta <- read_csv(here("Data","RespoFiles","TPC","TPC_meta.csv"))
#View(BioData)
#View(RespoMeta)

# species names
sp_names <- read_csv(here("Data", "species_names.csv"))

# join the data together
BioData <- BioData %>% 
  full_join(sp_names) %>%
  dplyr::select(-full_species, -species_ID)

RespoMeta <- RespoMeta %>% 
  dplyr::select(-notes)

Sample_Info <- left_join(RespoMeta, BioData, by = c("sample_ID", "frag_ID"))
#View(Sample_Info)

##### Make sure times are consistent ####
# make start and stop times real times, so that we can join the respo output and sample_info data frames
Sample_Info <- Sample_Info %>% 
  #drop_na(sample_ID) %>% 
  unite(date,start_time,col="start_time",remove=F, sep=" ") %>% 
  unite(date,stop_time,col="stop_time",remove=F, sep=" ") %>%
  mutate(start_time = mdy_hms(start_time)) %>% 
  mutate(stop_time = mdy_hms(stop_time)) %>% 
  mutate(date = mdy(date))

#View(Sample_Info)
write_csv(Sample_Info, here("Data","RespoFiles","TPC","Sample_Info.csv"))
Sample_Info <- read_csv(here("Data","RespoFiles","TPC","Sample_Info.csv"))

#generate a 4 column dataframe with specific column names
# data is in umol.L.sec

n_temp_levels<-9 # number of unique temperature levels

RespoR <- tibble(.rows =length(filenames_final)*n_temp_levels*2, # temp * 2 for light and dark runs
                 sample_ID = NA,
                 Intercept = NA,
                 umol.L.sec = NA,
                 Temp.C = NA,
                 temp_c_level = NA,
                 temp_c_value = NA,
                 run_block = NA,
                 light_dark = NA)

######### Create a for loop! ###############
############################################

###forloop##### 
for(i in 1:length(filenames_final)) {
  FRow <- as.numeric(which(Sample_Info$FileID_csv==filenames_final[i])) # stringsplit this renames our file
  
  Respo.Data1 <- read_csv(skip=1,file.path(path.p, paste0(file.names.full[i]))) %>% # reads in each file in list
    dplyr::select(Date, Time, Value, Temp) %>% # keep only what we need: Time stamp per 1sec, Raw O2 value per 1sec, in situ temp per 1sec
    unite(Date,Time,col="Time",remove=T, sep = " ") %>%
    drop_na() %>% 
    mutate(Time = mdy_hms(Time)) #%>% # convert time
    #mutate(help = i) ##if stuck in forloop with error from filter, can check RespoR and see at what row the forloop stopped working  
  
  ## cut the data by start and stop times from metadata
  #Use start time of each light step from the metadata to separate data by light stop
  
  oxy_subsets <- Sample_Info[FRow,] %>%
    pmap(function(temp_c_value, light_dark, start_time, stop_time, ...) {
      data <- Respo.Data1  %>%
        filter(Time >= start_time & Time <= stop_time) %>%
        arrange(Time) %>%
        mutate(t_sec = as.numeric(difftime(Time, first(Time), units = "secs"))) %>% #keep everything in seconds
        mutate(light_dark = light_dark,
               temp_c_value = temp_c_value) %>%
        filter(t_sec > 120) %>%                          # drop first 2 min (120 s)
        filter(row_number() %% 10 == 0)                  # keep every 10th row
      # now t_sec increments by ~20 s for your kept rows
      #   filter(Time >= start_time & Time <= stop_time) %>%
      #   mutate(sec = row_number()) %>%# add an id for each row to help remove the first few mins
      #   mutate(light_dark = light_dark,
      #          temp_c_value = temp_c_value,
      #          sec = sec) %>%
      #   filter(sec > 60)  %>%# delete the first 2 mins of data assuming freq of 2 Hz
      #   mutate(row_number = row_number()) %>%
      #   filter(row_number %% 10 == 0) %>%  # keep every 10th row only to thin the data
      #   dplyr::select(-row_number) %>%
      #   mutate(sec2 = row_number())  #update the row numbers
      # #return(subset)
    }) 
  
  
  # Combine into one long dataframe with ID labels
  combined_oxy <- bind_rows(oxy_subsets)
  
  # Get the filename without the .csv
  rename<- sub("_O2.csv","", filenames_final[i])
  
  ### plot and export the thinned data ####
  p1<- ggplot(combined_oxy, aes(x = sec, y = Value)) +
    geom_point(aes(color = light_dark)) +
    labs(
      x = 'Time (seconds)',
      y = expression(paste(' O'[2],' (',mu,'mol/L)')),
      title = "original"
    )+
    facet_wrap(~temp_c_value, scales = "free_y")
  
  
  ##Olito et al. 2017: It is running a bootstrapping technique and calculating the rate based on density
  #option to add multiple outputs method= c("z", "e "pc")
  
  # Define function for fitting LoLinR regressions to be applied to all intervals for all samples
  fit_reg <- function(data) {
    rankLocReg(xall = data$t_sec, yall = data$Value, #changed to secs in time instead of sec2 variable
               alpha = 0.2, method = "pc", verbose = FALSE)
  }
  
  # Setup for parallel processing
  future::plan(multisession)
  
  # Map LoLinR function onto all intervals of each sample's thinned dataset
  df <- combined_oxy %>%
    dplyr::select(t_sec, Value, temp_c_value, Temp, light_dark)%>%
    #mutate(sec2 = as.numeric(sec2))%>%
    nest_by(temp_c_value, light_dark) %>%
    ungroup()%>%
    mutate(regs = furrr::future_map(data, fit_reg), # run the LOLinR fit in parallel
           Temp.C = map_dbl(map(data, "Temp"), mean),# get the mean temperature
           RegStats =map(regs, function(x){ # extract the intercept and slope for the parameters
             x$allRegs %>%
               slice(1) %>%
               dplyr::select(Intercept = b0,
                      umol.L.sec = b1)
           }) )
  
  
  #  Plot regression diagnostics
  df <- df %>% 
    mutate(temp_light = paste(temp_c_value,light_dark))
  
  for(j in 1:length(df$temp_light)){
    pdf(paste0(here("Output","TPC"),"/",rename,"_",j,".pdf" ))
    plot(df$regs[[j]])
    dev.off() 
  }
  
  
  df<-df %>%
    dplyr::select(temp_c_value,Temp.C,light_dark,RegStats ) %>%
    unnest(RegStats) %>%
    mutate(sample_ID = rename) %>%
    left_join(Sample_Info[FRow,] %>%
                dplyr::select(sample_ID, temp_c_level, temp_c_value, run_block, light_dark))  # make sure the light value (or whatever other metadata you want) is in the final DF
  
  ################################
  # fill in all the O2 consumption and rate data
  
  RespoR[FRow,"Temp.C"]<-df$Temp.C
  RespoR[FRow, "light_dark"]<-df$light_dark
  RespoR[FRow,"sample_ID"]<-df$sample_ID
  RespoR[FRow,"Intercept"]<-df$Intercept
  RespoR[FRow,"umol.L.sec"]<-df$umol.L.sec
  RespoR[FRow,"temp_c_level"]<-df$temp_c_level
  RespoR[FRow,"temp_c_value"]<-df$temp_c_value
  RespoR[FRow,"run_block"]<-df$run_block
  
}  

#View(RespoR)
######### end of for loop - celebrate victory of getting through that ###############
############################################

#export raw data and read back in as a failsafe 
#this allows me to not have to run the for loop again !!!!!
write_csv(RespoR, here("Data","RespoFiles","TPC","Respo_R.csv"))  
#MP ran for TPC 1-6 (all) on Sept 29th 2025
##### 

######### Calculate Respiration rate ###############
############################################

RespoR <- read_csv(here("Data","RespoFiles","TPC","Respo_R.csv"))
Sample_Info <- read_csv(here("Data","RespoFiles","TPC","Sample_Info.csv"))
ch.vol <- 475 #mL #of small chambers 

RespoR2 <- RespoR %>%
  #drop_na(FileID_csv) %>% # drop NAs
  left_join(Sample_Info) %>% # Join the raw respo calculations with the metadata
  mutate(Ch.Volume.mL = ch.vol) %>% # measured volume of chambers with coral + stand + stirbar displacement
  mutate(Ch.Volume.L = Ch.Volume.mL * 0.001) %>% # mL to L conversion
  mutate(umol.sec = umol.L.sec*Ch.Volume.L) %>% #Account for chamber volume to convert from umol L-1 s-1 to umol s-1. This standardizes across water volumes (different because of coral size) and removes per Liter
  mutate_if(sapply(., is.character), as.factor)  #convert character columns to factors

#Account for blank rate by sample run Block (if we do at least one blank per block)

#View(RespoR)

####### normalize the respo rates to the blanks ##### 

RespoR_Normalized <- RespoR2 %>% 
  filter(blank == 1) %>% # grab the blanks
  group_by(temp_c_value, run_block,light_dark) %>%
  #dplyr::select(blank.rate = umol.sec) %>% ## rename the blank column 
  summarise(blank.rate = mean(umol.sec, na.rm = TRUE)) %>% # if you have multiple blanks per run take the average
  ungroup() %>% 
  #dplyr::select(Light_level, run_block, blank.rate, date) %>% # this is what I will use to join the blanks back with the raw data
  right_join(RespoR2) %>% # join blanks with the respo data
  mutate(umol.sec.corr = umol.sec - blank.rate, # subtract the blank rates from the raw rates   
         umol.cm2.hr = (umol.sec.corr*3600)/SA_cm2,
         umol.cm2.hr_uncorr = (umol.sec*3600)/SA_cm2) %>%
         #mmol.cm2.hr = 0.001*(umol.sec.corr*3600)/SA_cm2, # convert to mmol cm-2 hr-1
         #mmol.cm2.hr_uncorr = 0.001*(umol.sec*3600)/SA_cm2) %>% 
  filter(blank == 0) %>% # remove the Blank data
  #ungroup() %>%
  dplyr::select(date, species, sample_ID, frag_ID, light_dark, run_block, SA_cm2, run_block, umol.cm2.hr, chamber_channel, 
                Temp.C, umol.cm2.hr_uncorr, temp_c_level, temp_c_value) #keep only what we need

RespoR_PR <- RespoR_Normalized %>%
  dplyr::select(-umol.cm2.hr_uncorr, -Temp.C) %>% # remove to pivot
  pivot_wider(names_from = light_dark, values_from = umol.cm2.hr) %>% 
  rename(Respiration = DARK , NetPhoto = LIGHT) %>% # rename the columns
  mutate(Respiration = -1 * Respiration) %>%  # Make respiration positive
  mutate(GrossPhoto = Respiration + NetPhoto) %>% 
  pivot_longer(cols = Respiration:GrossPhoto, names_to = "PR", values_to = "Values") #values still in umol.cm2.hr


write_csv(RespoR_PR,here("Data","RespoFiles","TPC","PnR_rates.csv")) # export all the uptake rates
RespoR_PR <- read_csv(here("Data","RespoFiles","TPC","PnR_rates.csv"))

#dev.off() # may need if plot doesn't run?
PR_plot <- RespoR_PR %>% 
  ggplot(aes(x = temp_c_value, y = Values, group=frag_ID, color = species)) +
  geom_point() +
  geom_line() +
  facet_wrap(~PR*species, scales = "free") +
  theme_bw() +
  labs(x = "Temperature °C", y = "umol.cm2.hr")+
  theme(strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"))

ggsave(here("Output", "TPC", "Graphs","PR_boxplots.pdf"),
       device = "pdf", height = 8, width = 8, PR_plot)

GP_plot <- RespoR_PR %>% filter(PR == "GrossPhoto") %>%
  ggplot(aes(x = temp_c_value, y = Values, group=frag_ID, color = species, shape = run_block)) +
  geom_point() +
  geom_line() +
  facet_wrap(~species, scales = "free") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"))

NP_plot <- RespoR_PR %>% filter(PR == "NetPhoto") %>%
  ggplot(aes(x = temp_c_value, y = Values, group=frag_ID, color = species, shape = run_block)) +
  geom_point() +
  geom_line() +
  facet_wrap(~species, scales = "free") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"))

Resp_plot <- RespoR_PR %>% filter(PR == "Respiration") %>%
  ggplot(aes(x = temp_c_value, y = Values, group=frag_ID, color = species, shape = run_block)) +
  geom_point() +
  geom_line() +
  facet_wrap(~species, scales = "free") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"))

#######################
### making a df for just blank data for future use in plots ### 
Blank_only <- RespoR2 %>% 
  filter(blank == 1) %>% # grab the blanks
  group_by(temp_c_level, temp_c_value, run_block, light_dark) %>%
  #dplyr::select(blank.rate = umol.sec) %>% ## rename the blank column 
  summarise(blank.rate = mean(umol.sec, na.rm = TRUE))

#############################
write_csv(RespoR_Normalized , here("Data","RespoFiles","TPC","Respo_RNormalized_AllTPCRates.csv"))  
RespoR_Normalized <- read_csv(here("Data","RespoFiles","TPC","Respo_RNormalized_AllTPCRates.csv"))

## Plot the blanks across treatments to make sure nothing is funky
Blank_only %>%
  ggplot(aes(x = temp_c_value, blank.rate)) +
  geom_point()

#  basic plot of rates versus temp before you make the real TPC curve

RespoR_Normalized %>%
  ggplot(aes(x = temp_c_value, y = umol.cm2.hr, color = species))+
  geom_point() +
  facet_wrap(~light_dark)

#### Clean up data #####
# read in data
df <- read_csv(here("Data","RespoFiles","TPC","PnR_rates.csv"))
df <- df %>% 
  mutate(id_block = paste(sample_ID,run_block,PR)) %>%
  mutate(full_ID = paste(sample_ID,run_block,temp_c_value, PR))
#log_df <- df %>% mutate(logValues = log(Values))

#remove data that is not biologically possible
#and remove run 4
bad_ids <- c("A01_TPC RUN1 24.5 NetPhoto","A01_TPC RUN1 26 NetPhoto", "A01_TPC RUN1 34 NetPhoto",
             "F08_TPC RUN6 34 NetPhoto", "F08_TPC RUN6 28 NetPhoto","F08_TPC RUN6 28 GrossPhoto","F08_TPC RUN6 28 Respiration",
             "A08_TPC RUN6 24.5 Respiration", "A08_TPC RUN6 24.5 NetPhoto", "A08_TPC RUN6 24.5 GrossPhoto",
             "C08_TPC RUN6 24.5 Respiration", "C08_TPC RUN6 24.5 NetPhoto", "C08_TPC RUN6 24.5 GrossPhoto")
bad_block <- c("B08_TPC RUN6 NetPhoto","")
bad_run <- c("A06","B06","C06","G06","H06","I06","J06")

df_no4 <- df %>%
  mutate(outlier_run = frag_ID %in% bad_run) %>% #remove run 4 for most 
  mutate(outlier_block = id_block %in% bad_block) %>% #remove a couple frags Run6
  mutate(outlier_ids = full_ID %in% bad_ids) %>% #remove a couple individuals for NP
  mutate(outlier_any = outlier_run | outlier_block | outlier_ids) 

#check graph of values to remove
ggplot(df_no4, aes(temp_c_value, Values, color = outlier_any)) +
  geom_point() +
  facet_wrap(PR ~ species, scales = "free_y") +
  theme_bw()

#drop outliers
df_clean <- df_no4 %>% filter(!outlier_any)
clean_pr_plot <- df_clean %>% 
  ggplot(aes(x = temp_c_value, y = Values, group=frag_ID, color = run_block)) +
  geom_point() +
  geom_line() +
  facet_wrap(~PR*species, scales = "free") +
  theme_bw() +
  labs(x = "Temperature °C", y = "umol.cm2.hr")+
  theme(strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"))

write_csv(df_clean, here("Data","RespoFiles","TPC","PnR_clean_no4.csv"))
#removes 211 data points (makes sense, almost a whole run plus quite a few)
df_clean <- read_csv(here("Data","RespoFiles","TPC","PnR_clean_no4.csv"))

##########################################################
### run an nls model for TPC curves for each species ###

# sharpeschoolhigh_1981
# https://padpadpadpad.github.io/rTPC/articles/rTPC.html

# first run Topt by species, then if not working, do it by FragID
# is I get an error, starting values are off, so play around with starting values that would make sense

# load packages
library(rTPC)
library(nls.multstart)
library(broom)
library(tidyverse)
library(here)

##Read in data
df_clean <- read_csv(here("Data","RespoFiles","TPC","PnR_clean_no4.csv"))

#choose model for rTPC: 'sharpschoolhigh_1981'

#generate empty dataframes to fill in data for topt
topt_df <- tibble(rmax = as.numeric(),
                  topt = as.numeric(),
                  ctmin = as.numeric(),
                  ctmax = as.numeric(),
                  e = as.numeric(),
                  eh = as.numeric(),
                  q10 = as.numeric(),
                  thermal_safety_margin = as.numeric(),
                  thermal_tolerance = as.numeric(),
                  breadth = as.numeric(),
                  skewness = as.numeric(),
                  frag_ID = as.character(),
                  PR = as.character())

#and predicted data
preds_all <- tibble(
  PR = as.character(),
  species = as.character(),
  temp_c_value = as.numeric(),
  .fitted = numeric()
)

new_data <- tibble(temp_c_value = c(24.5, 26, 27, 28, 29, 30, 31, 32, 34))

for (j in unique(df_clean$PR)){
  pr = j
  PR_df <- df_clean %>%
    filter(PR == pr)
  
  for(i in unique(PR_df$species)){
    id = i
    my_df <- PR_df %>%
      filter(species == id)
    
    # get start vals
    start_vals <- get_start_vals(my_df$temp_c_value, my_df$Values, model_name = 'sharpeschoolhigh_1981')
    
    #issues with setting start values with some parameters
    #skip these
    if (anyNA(start_vals) || any(!is.finite(start_vals))) {
      message(sprintf("Skipping %s %s: could not set start values", id, pr))
      next
    }
    
    # get limits
    low_lims <- get_lower_lims(my_df$temp_c_value, my_df$Values, model_name = 'sharpeschoolhigh_1981')
    upper_lims <- get_upper_lims(my_df$temp_c_value, my_df$Values, model_name = 'sharpeschoolhigh_1981')
    
    # fit model
    fit <- nls_multstart(Values~sharpeschoolhigh_1981(temp = temp_c_value, r_tref,e,eh,th, tref = 27),
                         data = my_df,
                         iter = 500,
                         start_lower = start_vals - 10,
                         start_upper = start_vals + 10,
                         lower = low_lims,
                         upper = upper_lims,
                         supp_errors = 'Y')
    
    fit
    
    # calculate additional traits
    topt_params <- calc_params(fit) %>%
      # round for easy viewing
      mutate_all(round, 2) %>% 
      mutate(PR = pr,
             species = id)
    
    topt_df <- topt_df %>%
      rbind(topt_params)
    
    #generate predictions
    preds_id <- augment(fit, newdata = new_data) %>%
      transmute(PR = pr,
                species = id,
                temp_c_value = new_data$temp_c_value,
                .fitted = .fitted)
    
    preds_all <- bind_rows(preds_all, preds_id)
  }
}

###create predictions at the species level

preds_all_sp <- tibble(
  PR = as.character(),
  species = as.character(),
  temp_c_value = as.numeric(),
  .fitted = numeric(),
  conf_lower = numeric(),
  conf_upper = numeric()
)

#generate empty dataframes to fill in data for topt
topt_df_sp <- tibble(rmax = as.numeric(),
                  topt = as.numeric(),
                  ctmin = as.numeric(),
                  ctmax = as.numeric(),
                  e = as.numeric(),
                  eh = as.numeric(),
                  q10 = as.numeric(),
                  thermal_safety_margin = as.numeric(),
                  thermal_tolerance = as.numeric(),
                  breadth = as.numeric(),
                  skewness = as.numeric(),
                  species = as.character(),
                  PR = as.character())

new_data <- tibble(temp_c_value = c(24.5, 26, 27, 28, 29, 30, 31, 32, 34))

for (j in unique(df_clean$PR)){
  pr = j
  PR_df <- df_clean %>%
    filter(PR == pr)
  
  for(i in unique(PR_df$species)){
    id = i
    my_df <- PR_df %>%
      filter(species == id)
    
    start_vals <- get_start_vals(my_df$temp_c_value, my_df$Values, model_name = 'sharpeschoolhigh_1981')
    
    if (anyNA(start_vals) || any(!is.finite(start_vals))) {
      message(sprintf("Skipping %s %s: could not set start values", id, pr))
      next
    }
    
    low_lims <- get_lower_lims(my_df$temp_c_value, my_df$Values, model_name = 'sharpeschoolhigh_1981')
    upper_lims <- get_upper_lims(my_df$temp_c_value, my_df$Values, model_name = 'sharpeschoolhigh_1981')
    
    fit <- nls_multstart(Values~sharpeschoolhigh_1981(temp = temp_c_value, r_tref,e,eh,th, tref = 27),
                         data = my_df,
                         iter = 500,
                         start_lower = start_vals - 10,
                         start_upper = start_vals + 10,
                         lower = low_lims,
                         upper = upper_lims,
                         supp_errors = 'Y')
    
    topt_params <- calc_params(fit) %>%
      mutate_all(round, 2) %>%
      mutate(PR = pr, species = id)
    
    topt_df_sp <- topt_df_sp %>%
      rbind(topt_params)
    
    #refit with nlsLM (needed for car::Boot), use nls_multstart's coefficients as start values so it converges to the same solution
    fit_nlsLM <- tryCatch({
      minpack.lm::nlsLM(
        Values ~ sharpeschoolhigh_1981(temp = temp_c_value, r_tref, e, eh, th, tref = 27),
        data = my_df,
        start = coef(fit),
        lower = low_lims,
        upper = upper_lims,
        weights = rep(1, nrow(my_df))
      )
    }, error = function(e) NULL)
    
    #bootstrap via residual resampling
    boot_ci <- NULL
    if (!is.null(fit_nlsLM)) {
      boot_fit <- tryCatch(
        car::Boot(fit_nlsLM, method = "residual", R = 200),
        error = function(e) NULL
      )
      
      if (!is.null(boot_fit)) {
        boot_preds <- boot_fit$t %>%
          as.data.frame() %>%
          drop_na() %>%
          mutate(iter = 1:n()) %>%
          group_by_all() %>%
          do(data.frame(temp_c_value = new_data$temp_c_value)) %>%
          ungroup() %>%
          mutate(pred = sharpeschoolhigh_1981(temp_c_value, r_tref, e, eh, th, tref = 27))
        
        boot_ci <- boot_preds %>%
          group_by(temp_c_value) %>%
          summarise(conf_lower = quantile(pred, 0.025),
                    conf_upper = quantile(pred, 0.975),
                    .groups = "drop")
      }
    }
    
    if (is.null(boot_ci)) {
      message(sprintf("Bootstrap failed for %s %s: CIs set to NA", id, pr))
      boot_ci <- tibble(temp_c_value = new_data$temp_c_value,
                        conf_lower = NA_real_, conf_upper = NA_real_)
    }
    
    #updating predictions with boostrapped values
    preds_id <- augment(fit, newdata = new_data) %>%
      transmute(PR = pr, species = id, temp_c_value = new_data$temp_c_value, .fitted = .fitted) %>%
      left_join(boot_ci, by = "temp_c_value")
    
    preds_all_sp <- bind_rows(preds_all_sp, preds_id)
  }
}


#Code skips over a lot of the respiration values because it can't set start values
#these will print when you run
#skips no NP or GP

#add species names to predictions and topt dfs and pnr data
BioData <- read_csv(here("Data","RespoFiles","TPC","Fragment_Measurements_TPC.csv"))

#join frag data
preds_all <- preds_all %>%
  dplyr::select(PR, frag_ID, temp_c_value, .fitted) %>%
  left_join(BioData, by = "frag_ID")
topt_df <- topt_df %>%
  dplyr::select(rmax, topt, ctmin, ctmax, e, eh, q10, thermal_safety_margin, thermal_tolerance, breadth, skewness, PR, frag_ID) %>%
  left_join(BioData, by = "frag_ID")

#join sp data
preds_all_sp <- preds_all_sp %>%
  left_join(BioData, by = "species")
topt_df_sp <- topt_df_sp %>%
  left_join(BioData, by = "species")

#save data files
#clean = outliers removed
write_csv(topt_df, here("Data","RespoFiles","TPC","Topt_data_clean_no4.csv"))
write_csv(preds_all, here("Data","RespoFiles","TPC","Preds_data_clean_no4.csv"))

write_csv(topt_df_sp, here("Data","RespoFiles","TPC","Topt_data_clean_no4_species.csv"))
write_csv(preds_all_sp, here("Data","RespoFiles","TPC","Preds_data_clean_no4_species.csv"))
