#########################################
#Reports_Analyzer.R
#Version 1.0
#Description: Rcode to perform exploratory and statistical
#data analysis on QC metrics from reports files
#Author: Diego Morales
#First Draft Date: 09/15/2021
#Reviewer:
#########################################

#I. Load libraries and Set Up Directories
#.libPaths("/path/to/R/x86_64-pc-linux-gnu-library/4.0")

#use this library for public use
#.libPaths("/path/to//R/x86_64-pc-linux-gnu-library/4.0")

library(data.table)
library(tidyverse)
library(janitor)
library(labeling)
library(ggpubr)
library(rstatix)
library(cowplot)
library(optparse)
library(logr)
library(EnvStats)
library(ggplot2)

#optparse script to make options to handle bash arguments
option_list = list(
  make_option("--input", type="character", default=FALSE,
              help="input file directory"),
  make_option("--output", type="character", default=FALSE,
              help="output file directory"),
  make_option("--genus", type="character", default=FALSE, 
              help="genus identity"),
  make_option("--platform", type="character", default=FALSE, 
              help="platform identity")
); 

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser)

#for final bash
indir <- file.path(opt$input)
outdir <- file.path(opt$output)
genus <- opt$genus
platform <- opt$platform
date <- format(Sys.Date(), "%Y%m%d")

#indir <- "/path/to/100QC_DEV_All_RUNDATE_20241104.csv"
#outdir <- "/path/to/"
#qc <- "dev"
#genus <- "Coryne"
#platform <- "MiSeq"

#Development Stage: DEV, or Validated: VAL, change to VAL upon final version
qc <- "DEV"


#II. Set up log file and Load the file created by Reports_parser.R
#for use with bash wrapper, replace all instances of the next 4 _final_reports0 files with Platform_Genus_final_report0
#Keep Lane ID tags, HiSeq have L002

#set up log file
logpath <- file.path(outdir, paste0('200EDA_',qc,'_',genus,'_',platform,'_All_SumStats_',date,'.log'))
lf <- log_open(logpath)

log_print(paste0("Log file for ", genus, " ", platform, " ", date))

#Get files with optparse scenario

sumstats_files0 <- dir(indir, pattern = "100QC_DEV_")

sumstats_files1 <- sumstats_files0[ !grepl("Errors", sumstats_files0) ]

if (length(sumstats_files1) != 0) {
  cat("\n")
  print(paste0("Processing file: ", sumstats_files1))
  cat("\n")
  Platform_Genus_final_report0_test <- sumstats_files1 %>%
    map(~ read_csv(file.path(indir, .))) %>%
    purrr::reduce(rbind)
  Platform_Genus_final_report0_test
  Platform_Genus_final_report0 <- data.frame(Platform_Genus_final_report0_test)

} else {
  print("Error: No Entries Found.  Please Check that the file name is correctly formatted, and that the input directory and IDNO are correct.")
  stop()
}


#III. Get some information on the loaded file
dim(Platform_Genus_final_report0)
cat("\n")
names(Platform_Genus_final_report0)
cat("\n")
str(Platform_Genus_final_report0)
cat("\n")
summary(Platform_Genus_final_report0)
cat("\n")
summary(Platform_Genus_final_report0[4:13])

#Get table of How Many of Each Format we have
Platform_Genus_final_report0$Format_Read_bp <- paste0("fmt_", Platform_Genus_final_report0$Format_Read_bp)
class(Platform_Genus_final_report0)
Platform_Genus_final_report1 <- Platform_Genus_final_report0 #%>%
#dplyr::group_by(Format_Read_bp)

fmt_count0 <- table(Platform_Genus_final_report1$Format_Read_bp, useNA = "always")

write.csv(fmt_count0, file=file.path(outdir, paste0('200EDA_',qc,'_',platform, '_', genus, '_All_FormatCount_',date,'.csv')), row.names = TRUE, quote = FALSE)

#IV. Store Some Basic Information and statistics

Platform_Genus_avg1 <- as.data.frame(apply(Platform_Genus_final_report0,2,summary))



#### V. Set up Functions to Generate Important Information and Tables
#1.) Quartile Hunter:  To get 1st and 3rd quartiles, to establish potential thresholds
#2.) Outlier_Hunter: Once we have Q1 and Q3, use those, data subset and the variable/column of interest to find
###  and Generate an Outlier Table
#3.) Summary_Maker: Take the Results of Outlier Hunter, and make a Summary table with it


#1.) Quartile_Hunter
#Function to Hunt for First and Third Quartiles
#Needs 2 arguments, the dataset of interest and the variable/column of interest
#Input ex: MiSeq_Bord_final_report0, Avg_Trim_Cov
#Usage ex: Quartile_Hunter(MiSeq_Bord_final_report0, Avg_Trim_Cov)

Quartile_Hunter <- function(Platform_Genus_Subset, my_col){
  #set up and generalize the variable name you want to work with
  test2 <- Platform_Genus_Subset %>%
    filter(grepl(genus, MASH_Predicted_Species, ignore.case = TRUE)) %>%
    select(all_of(my_col))
  #perform quantile function
  test3 <- apply(test2, 2, quantile, na.rm = TRUE)
  print(names(test3))
  #test3 <- 
  #test4-6 are to format this into a dataframe with proper headers
  test4 <- data.frame(ROWNAME = rownames(test3)[row(test3)], 
                      COLNAME = colnames(test3)[col(test3)], 
                      VALUE = c(test3))
  test5 <- test4 %>%
    mutate(
      StatPoints=
        case_when(
          ROWNAME=="0%" ~ "Min",
          ROWNAME=="25%" ~ "First_Quartile",
          ROWNAME=="50%" ~ "Median",
          ROWNAME=="75%" ~ "Third_Quartile",
          ROWNAME=="100%" ~ "Max"
        ),
      
    ) %>%
    select(-c(COLNAME, ROWNAME)) %>%
    select(StatPoints, everything()) %>%
    pivot_longer(cols=c(-StatPoints),names_to="Original_Vars")%>%
    pivot_wider(names_from=c(StatPoints)) %>%
    select(-(Original_Vars))
  
  test6 <- as.data.frame(t(apply(test5, 2, as.numeric)))
  
  #Wanted to put in Platform and Genus Too
  Platform_Genus1 <- c("Platform", "Genus")
  my_value <- c(platform, genus)
  platform_genusID0 <- t(data.frame(Platform_Genus1, my_value))
  platform_genusID1 <- platform_genusID0
  colnames(platform_genusID1) <- platform_genusID1[1, ]
  platform_genusID2 <- data.frame(platform_genusID1)[-1, ]
  platform_genusID3 <- platform_genusID2
  rownames(platform_genusID3) <- NULL
  
  # Extract unique MASH_Predicted_Species for inclusion in the final table
  unique_species <- unique(test2$MASH_Predicted_Species)
  
  # Create a dataframe for MASH_Predicted_Species
  species_df <- data.frame(MASH_Predicted_Species = paste(unique_species, collapse = ", "))
  print(species_df)
  
  # Combine everything into the final Quartile_table
  Quartile_table0 <- cbind(platform_genusID3, test6)
  
  # Add MASH_Predicted_Species to the final table
  Quartile_table1 <- cbind(Quartile_table0, species_df)
}

#2.) Outlier_Hunter Function
#Function to Generate the Outlier table
#Outlier Hunter function takes 4 arguments: the dataset, column/variable of interest, 
#Q1 and Q3. Q1 and Q3 are stored in the results of Quartile_Hunter.
#Input ex: MiSeq_Bord_final_report0, Avg_Trim_Cov, MiSeq_Bord_Quartiles_ATC$First_Quartile[1], MiSeq_Bord_Quartiles_ATC$Third_Quartile[1]
#Usage ex: Outlier_Hunter(MiSeq_Bord_final_report0, Avg_Trim_Cov, 
#MiSeq_Bord_Quartiles_ATC$First_Quartile[1], MiSeq_Bord_Quartiles_ATC$Third_Quartile[1])

#Here is the Function to get the Outlier Table
Outlier_Hunter <- function(Platform_Genus_final_report0, my_col, Q1, Q3) {
  #get the outliers
  Platform_Genus_Variable_Outliers0 <- Platform_Genus_final_report0 %>%
    select(ReadID, Platform, all_of(my_col)) %>%
    #Tell if it is an outlier, and if so, what kind of outlier 
    mutate(
      Q1_Threshold = Q1,
      Q3_Threshold = Q3,
      Outlier_type = 
        case_when(
          across(all_of(my_col)) < Q1_Threshold ~ "Lower_Outlier",
          across(all_of(my_col)) > Q3_Threshold ~ "Upper_Outlier",
          across(all_of(my_col)) >= Q1_Threshold & across(all_of(my_col)) <=  Q3_Threshold ~ "Normal"
        )
    )
  return(Platform_Genus_Variable_Outliers0)
}



#3.) Summary_Maker Function
#Function to Generate the Summary Table for Outliers Dataset
#Need the output dataset from Outlier_Hunter and the Column/Variable of Interest
#Input ex: MiSeq_Bord_outliers_ATC, Avg_Trim_Cov 
#Usage ex: Summary_Maker(MiSeq_Bord_outliers_ATC, Avg_Trim_Cov)
#Need only 1 summary table, only need to run once

Summary_Maker <- function(Platform_Genus_Outliers_table0, my_col) {
  Platform_Genus_Summary_table0 <- Platform_Genus_Outliers_table0 %>%
    #formatting needed to create variables
    gather(Outlier_Type_Metric, "Outlier_type", ends_with("Outlier_type")) %>%
    gather(Q1_Threshold_Metric, "Q1_Threshold", ends_with("Q1_Threshold")) %>%
    gather(Q3_Threshold_Metric, "Q3_Threshold", ends_with("Q3_Threshold")) %>%
    
    #this line need to change for function execution for multivariables, gather all variables
    gather(Metric, "Metric_Value", all_of(my_col)) %>%
    #print("This part works")
    #####
    #create needed variables
    distinct_at(vars("Metric", "ReadID", "Outlier_Type_Metric", "Outlier_type", "Q1_Threshold_Metric", "Q3_Threshold_Metric"), .keep_all = TRUE) %>%
    mutate(
      Summary_Min = min(Metric_Value, na.rm = TRUE),
      Summary_Mean = mean(Metric_Value, na.rm = TRUE),
      Summary_Median = median(Metric_Value, na.rm = TRUE), 
      Summary_Max = max(Metric_Value, na.rm = TRUE),
      Outlier_Type_Metric = map_chr(Outlier_Type_Metric, ~str_replace(.x,
                                                                      pattern = "_O",
                                                                      replacement = ".O")),
      Q1_Threshold_Metric = map_chr(Q1_Threshold_Metric, ~str_replace(.x,
                                                                      pattern = "_Q",
                                                                      replacement = ".Q")),
      Q3_Threshold_Metric = map_chr(Q3_Threshold_Metric, ~str_replace(.x,
                                                                      pattern = "_Q",
                                                                      replacement = ".Q"))
    ) %>%
    #tidy up variable formmatting
    separate(col = Outlier_Type_Metric, into = c("Outlier_Type_Metric1", "Outlier_Type_Metric2"), sep = "\\.") %>%
    filter(Outlier_Type_Metric1 %in% Metric)  %>%
    separate(col = Q1_Threshold_Metric, into = c("Q1_Threshold_Metric1", "Q1_Threshold_Metric2"), sep = "\\.") %>%
    filter(Q1_Threshold_Metric1 %in% Metric)  %>%
    separate(col = Q3_Threshold_Metric, into = c("Q3_Threshold_Metric1", "Q3_Threshold_Metric2"), sep = "\\.") %>%
    filter(Q3_Threshold_Metric1 %in% Metric) %>%
    group_by(Platform, MASH_Predicted_Species, Metric, Outlier_type, Q1_Threshold,
             Q3_Threshold) %>%
    select(ReadID, Platform, MASH_Predicted_Species, Metric, Metric_Value, Outlier_type,
           Summary_Min, Q1_Threshold, Summary_Mean,
           Summary_Median, Q3_Threshold, Summary_Max) %>%
    group_by(Platform, MASH_Predicted_Species, Metric,  Outlier_type, Summary_Min, Q1_Threshold, Summary_Mean,
             Summary_Median, Q3_Threshold, Summary_Max) %>%
    summarise(
      count = n()
    ) %>%
    select(Platform, MASH_Predicted_Species, Metric, Outlier_type, Summary_Min, Q1_Threshold, Summary_Mean,
           Summary_Median, Q3_Threshold, Summary_Max, everything()) %>%
    spread(key = Outlier_type, value = count)
    
    #handle any resulting dataframe with NA columns
    Outlier_col_check <- c("Lower_Outlier", "Normal", "Upper_Outlier")
    for (name in Outlier_col_check) {
      if (!name %in% colnames(Platform_Genus_Summary_table0)) {
        Platform_Genus_Summary_table0[, name] <- 0
      }
    }
    Platform_Genus_Summary_table1 <- Platform_Genus_Summary_table0
    Platform_Genus_Summary_table2 <- Platform_Genus_Summary_table0 %>%
      mutate(
        Total = length(Platform_Genus_Outliers_table0$ReadID)
      ) 
    #Now Handles Cases where there's NAs in outliers
    if ("<NA>" %in% names(Platform_Genus_Summary_table0)) {
      names(Platform_Genus_Summary_table2)[names(Platform_Genus_Summary_table2) == "<NA>"] <- "na_column"
      Platform_Genus_Summary_table3 <- Platform_Genus_Summary_table2 %>%
        select(-"Total", "Total")
    } else { 
      (!"<NA>" %in% names(Platform_Genus_Summary_table2)) 
      Platform_Genus_Summary_table2 <- Platform_Genus_Summary_table2 %>% mutate(na_column = 0)
      Platform_Genus_Summary_table3 <- Platform_Genus_Summary_table2 %>%
        select(-"Total", "Total")
    }
    
    return(Platform_Genus_Summary_table3)
    print(head(Platform_Genus_Summary_table3))
  
}
    
##### VI. Test and run the Functions created in Section VI.
##For ATC
#Variables list
#Here is the line where the variables of interest are stored

#Get all of the measurable variables #used MiSeq_Bord_final_report0 for test
#exclude Genomic size, this will not vary here 
print((names(Platform_Genus_final_report1)))

variable_names <- c("Avg_Raw_Read_bp","Avg_Trimmed_Read_bp","Avg_Trim_Cov",
                    "S1_Input_reads","S1_Contaminant_reads",
                    "S1_Total_reads_removed","S1_Result_reads",
                    "S2_Read_Pairs_Written","S2_Total_Read_Pairs_Processed")
#(,"S2_Reads_Fail")

#col_var_quartiles0 <- names(Platform_Genus_final_report1)[c(8:10, 12:17, 22)]
col_var_quartiles0 <- intersect(variable_names, names(Platform_Genus_final_report1))
print(col_var_quartiles0)

#Get some of the measurable variables, ex: Avg_Trim_Cov & S2_Total_Read_Pairs_Processed
#***change this line to change the variables***
col_var_quartiles <- col_var_quartiles0 #[c(2,9)]


#Make robust for MASH_Predicted_Species
if("MASH_Predicted_Species" %in% colnames(Platform_Genus_final_report0)) {
  
  cat("\nMASH_Predicted_Specied Present\n")
  
} else {
  
  cat("\nMASH_Predicted_Species Absent\n")
  
}

#setup a list to collect results from all iterations of the Quartile_Hunter function's execution
cat("\nRunning Quartile Hunter:\n")
quartile_list_Platform_Genus <- list()
for (y in col_var_quartiles) {
  print(paste0("Quartile Hunter is Processing Variable: ", y))
  quartile_results0 <- Quartile_Hunter(Platform_Genus_final_report1, y)
  #print(quartile_results0)
  quartile_list_Platform_Genus[[y]] <- quartile_results0
}


Platform_Genus_Quartiles <- do.call(rbind.data.frame, quartile_list_Platform_Genus)


#Now Perform the loop for Outlier_Hunter
#Got the loop for MiSeq Bord.  Use this logic to get the other datasets
#store the row names of MiSeq Bord Quartiles Variables into col_var_outliers
col_var_outliers <- row.names(Platform_Genus_Quartiles)
Platform_Genus_final_report1 <- as.data.frame(Platform_Genus_final_report1)

#col_var_outliers <- c("Avg_Trim_Cov")
#***change line above to change input of variables few into Outlier Hunter Function***


cat("\nRunning Outlier Hunter:\n")
outlier_list_Platform_Genus <- list()
for (y in col_var_outliers) {
  print(paste0("Outlier Hunter is Processing Variable: ", y))
  outlier_results0 <- Outlier_Hunter(Platform_Genus_final_report1, y, Platform_Genus_Quartiles[y, "First_Quartile"],
                                     Platform_Genus_Quartiles[y, "Third_Quartile"])
  outlier_results1 <- outlier_results0
  #print(colnames(outlier_results1)[1:6])
  #colnames(outlier_results1)[5:7] <- paste0(y, "_", colnames(outlier_results1[, c(5:7)]), sep = "")
  colnames(outlier_results1)[4:6] <- paste0(y, "_", colnames(outlier_results1[, c(4:6)]), sep = "")
  outlier_list_Platform_Genus[[y]] <- outlier_results1
}

#Make robust for MASH_Predicted_Species
if("MASH_Predicted_Species" %in% colnames(Platform_Genus_final_report0)) {
  
  cat("\nMASH_Predicted_Specied Present, reducing to ReadID, Platform, and added MASH_Predicted_Species\n")
  Platform_Genus_Outliers_table0 <- reduce(outlier_list_Platform_Genus, left_join, by = c("ReadID", "Platform"))
  MASH_ID_Outliers_table <- Platform_Genus_final_report1 %>% select(ReadID, MASH_Predicted_Species)
  Platform_Genus_Outliers_table1 <- left_join(Platform_Genus_Outliers_table0, MASH_ID_Outliers_table, by = "ReadID")
  Platform_Genus_Outliers_table2 <- Platform_Genus_Outliers_table1 %>% relocate(MASH_Predicted_Species, .after = Platform)
  
} else {
  cat("\nMash_Predicted_Species Absent, reducing to ReadID and Platform.  Genus added afterwards")
  Platform_Genus_Outliers_table0 <- reduce(outlier_list_Platform_Genus, left_join, by = c("ReadID", "Platform"))
  Genus_Outliers_table <- Platform_Genus_final_report1 %>% select(ReadID, Genus)
  Platform_Genus_Outliers_table1 <- left_join(Platform_Genus_Outliers_table0, Genus_Outliers_table, by = "ReadID")
  Platform_Genus_Outliers_table2 <- Platform_Genus_Outliers_table1 %>% relocate(MASH_Predicted_Species, .after = Platform)
}

head(Platform_Genus_Outliers_table2)

############

#test for 1 variable each
#Get the measurable variables
col_var_summary0 <- colnames(Platform_Genus_Outliers_table2)

#Due to the way this is set up, every 4th column will have the variable of interest
col_var_summary1 <- col_var_summary0[seq.int(0L, length(col_var_summary0), 4L)]

#choose variables of interest and store them here
#***change this line to change variables***
col_var_summary2 <- col_var_summary1 

#run the for loop for the summary stable
cat("\nRunning Summary Maker:\n")
cat("\n")

# Initialize Summary_Platform_Genus as a list
Summary_Platform_Genus <- list()

cat(col_var_summary2)
cat("\n")

for (z in col_var_summary2) {
  cat("\n")
  print(paste0("Summary Maker is Summarizing Variable: ", z))
  Summary_Platform_Genus_Table0 <- Summary_Maker(Platform_Genus_Outliers_table2, z)
  Summary_Platform_Genus[[z]] <- Summary_Platform_Genus_Table0
  cat("\n")
}

#Check the names of each dataframe
for (name in names(Summary_Platform_Genus)) {
    cat("\nData Frame for Variable:", name, "\n")
    print(colnames(Summary_Platform_Genus[[name]]))
}

Platform_Genus_Summary_Table <- do.call(rbind.data.frame, Summary_Platform_Genus)
Platform_Genus_Summary_Table0 <- Platform_Genus_Summary_Table %>%
  select("MASH_Predicted_Species", everything())
print(Platform_Genus_Summary_Table0)

#We will use/rename as needed to accomodate for all datasets

########

#VII. Write out the Deliverable Tables and Lists
date <- format(Sys.Date(), "%Y%m%d")
date

#Quartile Table
write.csv(Platform_Genus_Quartiles, file=file.path(outdir, paste0('200EDA_',qc,'_',platform, '_', genus, '_All_Quartiles_Table_',date,'.csv')), row.names = TRUE, quote = FALSE)
#Outliers Table
write.csv(Platform_Genus_Outliers_table0, file=file.path(outdir, paste0('200EDA_',qc,'_',platform, '_', genus, '_All_Outliers_Table_',date,'.csv')), row.names = TRUE, quote = FALSE)
#Summary Table
write.csv(Platform_Genus_Summary_Table0, file=file.path(outdir, paste0('200EDA_',qc,'_',platform, '_', genus, '_All_Summary_Table_',date,'.csv')), row.names = FALSE, quote = FALSE)


#VIII. Make Some Useful Variables
#Here is the function variable_maker. It will:
#a. Get Percentage of Discarded Reads by Genus
#b. Get Percentage of Total Reads Percentage by Genus
#c. Create a useful variable (Read_types) IDing 100 & 250 bp reads for graphing later

variable_maker <- function(final_report_dataset0) {
  final_report_dataset1 <- final_report_dataset0 %>%
    mutate(
      S1_Discarded_Reads_Percent = (S1_Total_reads_removed/S1_Input_reads * 100),
      S2_Total_Read_Pairs_Percentage = (S2_Read_Pairs_Written/S2_Total_Read_Pairs_Processed *100),
      Read_types =
         case_when(
           Avg_Raw_Read_bp <= 100 ~ "100bpRead",
           Avg_Raw_Read_bp <= 150 ~ "150bpRead",
           Avg_Raw_Read_bp <= 250 ~ "250bpRead",
           Avg_Raw_Read_bp > 250 ~ "300bpRead"
               )
    ) %>%
    relocate(S1_Discarded_Reads_Percent, .before = S1_Result_reads)
}

#Run this Over all the dataset of interest
#Generalized dataset
Platform_Genus_final_report2 <- variable_maker(Platform_Genus_final_report1)


####Graphics Section
##Set up if then run cases using the genus and platform options supplied by the bash wrapper

#IX.  Make Exploratory Data Graphs (try a boxplot) By Genus
#Percentage Discarded Reads
give.n <- function(x){
  return(data.frame(y = mean(x) , label = paste0("n = ", length(x))))
}

#Function for making the Exploratory Data Analysis
#Needs following inputs: dataset, variable/col choice (y0),  
#y-limit upper(ylu), y label & units (ylab0), vjust limit (vjl), hjust limit (hjl)

# Function for making the Exploratory Data Analysis
EDA_graphics <- function(Platform_Genus_final_report, y0, yll, ylu, ylab0, vjl, hjl) {
  EDA_var <- Platform_Genus_final_report %>% 
    ggplot(aes(x=Format_Read_bp, y = .data[[y0]], fill=Format_Read_bp)) +
    geom_boxplot() +
    theme_bw(base_size=10) + 
    ylim(yll, ylu) +
    ylab(ylab0) +
    stat_summary(fun.data = give.n, geom = "text", vjust = vjl, hjust = hjl) +
    theme(panel.spacing = unit(2, "lines")) +
    facet_grid(~Platform)
  return(EDA_var)
}

# Define parameters for each platform/genus combination
params <- list(
  MiSeq_Bord = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 500, "Avg_Trim_Cov", -9.0, 0.5),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage", 90, 100,
                                       "S2_Total_Read_Pairs_Percentage", -3.0, 0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed", 0,
                                      5e+06,"S2_Total_Read_Pairs_Processed",-9.0 ,0)
  ),
  
  HiSeq_Bord = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 500,"Avg_Trim_Cov",-9.0 ,0.5),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage",75 ,100,
                                       "S2_Total_Read_Pairs_Percentage" ,3.0 ,2.0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed", 0,
                                      5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
  ),
  
  MiSeq_Coryne = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 500,"Avg_Trim_Cov",-9.0 ,0.5),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage",93,100,
                                       "S2_Total_Read_Pairs_Percentage" ,3.0 ,2.0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed" ,0 ,
                                      5e+06 ,"S2_Total_Read_Pairs_Processed",-9.0 ,0)
  ),
  
  HiSeq_Coryne = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0,600,"Avg_Trim_Cov",-8.0 ,1),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage", 80, 100,
                                       "S2_Total_Read_Pairs_Percentage", 3.0, 2.0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed", 0,
                                      5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
  ),
  
  NextSeq_Bord = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 550, "Avg_Trim_Cov", -9.0, 0.5),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage", 85, 100,
                                       "S2_Total_Read_Pairs_Percentage", -3.0, 0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed", 0,
                                      6e+06,"S2_Total_Read_Pairs_Processed",-9.0 ,0)
  ),
  NextSeq_Coryne = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 600, "Avg_Trim_Cov", -8.0, 1),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage", 88, 100,
                                       "S2_Total_Read_Pairs_Percentage", -3.0, 0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed", 0,
                                      6e+06,"S2_Total_Read_Pairs_Processed",-9.0 ,1)
  ),
  
  NovaSeq_Bord = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 600, "Avg_Trim_Cov", -9.0, 1),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage",90 ,100,
                                       "S2_Total_Read_Pairs_Percentage" ,3.5 ,1.5),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed" ,0 ,
                                      7e+06 ,"S2_Total_Read_Pairs_Processed",-9.0 ,1)
  ),
  
  NovaSeq_Coryne = list(
    Avg_Trim_Cov = c("Avg_Trim_Cov", 0, 600, "Avg_Trim_Cov", -8.0, 1),
    S2_Total_Read_Pairs_Percentage = c("S2_Total_Read_Pairs_Percentage", 80, 100,
                                       "S2_Total_Read_Pairs_Percentage", 3.0, 2.0),
    S2_Total_Read_Pairs_Processed = c("S2_Total_Read_Pairs_Processed", 0,
                                      5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
  )
)


#platform <- "MiSeq"  # Example platform
#genus <- "Coryne"      # Example genus
key <- paste(platform, genus, sep="_")
#indir <- "/scicomp/home-pure/rtf4/BP_QC_dir/by-genus/Corynebacterium/MiSeq-M03242/All_SumStats_Res_Files/"
#Platform_Genus_final_report <- read_csv(file.path(indir, "100QC_DEV_Corynebacterium_MiSeq_All_SumStats_220311.csv"))

if (key %in% names(params)) {
  selected_params <- params[[key]]
  
  # Check if Format_Read_bp column exists in the dataframe
  if ("Format_Read_bp" %in% colnames(Platform_Genus_final_report2)) {
    
    # Generate EDA graphics for each parameter set
    EDA_graphics_list <- lapply(selected_params, function(param) {
      # Unpack parameters correctly into EDA_graphics
      do.call(EDA_graphics, c(list(Platform_Genus_final_report2), param))
    })
    
    # Arrange all graphics into a single figure
    EDA_total <- ggarrange(plotlist = EDA_graphics_list,
                           labels = c("A.", "B.", "C."),
                           nrow = 2,
                           ncol = 2)
    
    # Annotate the figure with a title
    EDA_total_final <- annotate_figure(EDA_total, 
                                       top = text_grob(paste("Exploratory Data Analysis for", genus, "on", platform),
                                                       color = "blue", 
                                                       face = "bold", 
                                                       size = 14))
    
    # Print the final annotated plot to the R console or viewer
    print(EDA_total_final)
    
    # Save to file (optional)
    bitmap(file.path(outdir, paste0("200EDA_Total_All_", qc, "_", platform, "_", genus, "_", date, ".png")), 
           height = 5, width=12, units="in", res=200)
  } else {
    # If Format_Read_bp is not present in the dataframe
    print("Message: 'Format_Read_bp' column is missing. Skipping graphics step.")
  }
  
} else {
  print("Error: Please enter a valid genus or platform.")
}

###OLD CODE
# EDA_graphics <- function(Platform_Genus_final_report, y0, yll, ylu, ylab0, vjl, hjl) {
#   #EDA_var <- Platform_Genus_final_report %>% ggplot(aes(x=Genus, y = .data[[y0]], fill=Genus)) +
#   EDA_var <- Platform_Genus_final_report %>% ggplot(aes(x=Format_Read_bp, y = .data[[y0]], fill=Format_Read_bp)) +
#     geom_boxplot() +
#     theme_bw(base_size=10) + 
#     ylim(yll, ylu) +
#     ylab(ylab0) +
#     stat_summary(fun.data = give.n, geom = "text", vjust = vjl, hjust = hjl) +
#     theme(panel.spacing = unit(2, "lines")) +
#     facet_grid(~Platform)
#   EDA_var
# }
# 
#            
# #change the range for percentage to 100
# #graphics visual parameters determined according to testing for best fit
# #Add Genus Column?
# cat("\nRunning Exploratory Data Graphics:\n")
# if (platform == "MiSeq" & genus == "Bord") {
#   #Average Trim Coverage
#   EDA_graphics_ATC <- EDA_graphics(Platform_Genus_final_report2, "Avg_Trim_Cov",0, 500, "Avg_Trim_Cov", -9.0, 0.5) 
#   EDA_graphics_ATC
#   
#   #Total_Read_Pairs_Percentage
#   EDA_graphics_S2TRPP <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage",90, 100, "S2_Total_Read_Pairs_Percentage", -3.0, 0) #hjl=2.0
#   EDA_graphics_S2TRPP
#   
#   #Total_Read_Pairs_Numbers
#   EDA_graphics_S2TRPN <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed",0, 5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0.5) #hjl=0
#   EDA_graphics_S2TRPN
#   
#   #put these together
#   #bitmap(filename,"png16m") 
#   bitmap(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   #png(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   EDA_total <- ggarrange(EDA_graphics_ATC, EDA_graphics_S2TRPP, EDA_graphics_S2TRPN, 
#             labels = c("A.", "B.", "C."),
#             hjust = -1.0,
#             nrow = 2,
#             ncol = 2)
#   EDA_total_final <- annotate_figure(EDA_total, top = text_grob("Exploratory Data Analysis Across Platforms"))
#   print(EDA_total_final)
#   dev.off()
# 
# } else if (platform == "HiSeq" & genus == "Bord") {
#   #Average Trim Coverage
#   EDA_graphics_ATC <- EDA_graphics(Platform_Genus_final_report2, "Avg_Trim_Cov",0, 500, "Avg_Trim_Cov", -9.0, 0.5)
#   EDA_graphics_ATC
#   
#   #Total_Read_Pairs_Percentage
#   EDA_graphics_S2TRPP <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage",75, 100, "S2_Total_Read_Pairs_Percentage", 3.0, 2.0)
#   EDA_graphics_S2TRPP
#   
#   #Total_Read_Pairs_Numbers
#   EDA_graphics_S2TRPN <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed",0, 5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
#   EDA_graphics_S2TRPN
#   
#   #put these together
#   #png(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   bitmap(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   EDA_total <- ggarrange(EDA_graphics_ATC, EDA_graphics_S2TRPP, EDA_graphics_S2TRPN,
#                          labels = c("A.", "B.", "C."),
#                          nrow = 2,
#                          ncol = 2)
#   EDA_total_final <- annotate_figure(EDA_total, top = text_grob("Exploratory Data Analysis of Genus and Platform"))
#   print(EDA_total_final)
#   dev.off()
#   
# } else if (platform == "MiSeq" & genus == "Coryne") {
#   #Average Trim Coverage
#   EDA_graphics_ATC <- EDA_graphics(Platform_Genus_final_report2, "Avg_Trim_Cov",0, 500, "Avg_Trim_Cov", -9.0, 0.5)
#   EDA_graphics_ATC
# 
#   #Total_Read_Pairs_Percentage
#   EDA_graphics_S2TRPP <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage",93, 100, "S2_Total_Read_Pairs_Percentage", 3.0, 2.0)
#   EDA_graphics_S2TRPP
# 
#   #Total_Read_Pairs_Numbers
#   EDA_graphics_S2TRPN <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed",0, 5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
#   EDA_graphics_S2TRPN
# 
#   #put these together
#   #png(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   bitmap(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   EDA_total <- ggarrange(EDA_graphics_ATC, EDA_graphics_S2TRPP, EDA_graphics_S2TRPN,
#                          labels = c("A.", "B.", "C."),
#                          nrow = 2,
#                          ncol = 2)
#   EDA_total_final <- annotate_figure(EDA_total, top = text_grob("Exploratory Data Analysis of Genus and Platform"))
#   print(EDA_total_final)
#   dev.off()
# 
# } else if (platform == "HiSeq" & genus == "Coryne") {
#   #Average Trim Coverage
#   EDA_graphics_ATC <- EDA_graphics(Platform_Genus_final_report2, "Avg_Trim_Cov",0, 600, "Avg_Trim_Cov", -8.0, 1)
#   EDA_graphics_ATC
# 
#   #Total_Read_Pairs_Percentage
#   EDA_graphics_S2TRPP <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage",80, 100, "S2_Total_Read_Pairs_Percentage", 3.0, 2.0)
#   EDA_graphics_S2TRPP
# 
#   #Total_Read_Pairs_Numbers
#   EDA_graphics_S2TRPN <- EDA_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed",0, 5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
#   EDA_graphics_S2TRPN
# 
#   #put these together
#   #png(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   bitmap(file.path(outdir, paste0("200EDA_Total_All", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
#   EDA_total <- ggarrange(EDA_graphics_ATC, EDA_graphics_S2TRPP, EDA_graphics_S2TRPN,
#                          labels = c("A.", "B.", "C."),
#                          nrow = 2,
#                          ncol = 2)
#   EDA_total_final <- annotate_figure(EDA_total, top = text_grob("Exploratory Data Analysis of Genus and Platform"))
#   print(EDA_total_final)
#   dev.off()
# 
# } else {
#   print("Error: Please enter a valid genus or platform.")
#   exit
# }


###########################################
#X. Show relationships between key variables
#Set up Main Functions
#Function for comparing variables to each other
#Needs following inputs: final report dataset, independent variable (my_col_x), dependent variable (my_col_y),
#xlim start (xs), xlim finish (xf), ylim start (ys), ylim finish (yf), 
#geom_label's xval (xval), geom_label's yval (yval), descriptive graph title (my_title)
var_comps_graphics <- function(final_report_dataset, my_col_x, my_col_y, xs, xf, ys, yf, xval, yval, my_title) {
  #miseq_bord_comp <- ggplot(data = final_report_dataset, aes(y=.data[[my_col_y]], x=.data[[my_col_x]], group=Genus)) +
  miseq_bord_comp <- ggplot(data = final_report_dataset, aes(y=.data[[my_col_y]], x=.data[[my_col_x]], group=as.factor(Format_Read_bp))) +
    #geom_point(aes(color = ifelse(Avg_Raw_Read_bp > 101, 'blue', 'red'))) +
    # geom_point(aes(
    #   color = case_when(
    #     Read_types == "100bpRead" ~ "blue",
    #     Read_types == "150bpRead" ~ "green",
    #     Read_types == ~ "250bpRead" ~ "red",
    #     Read_types == ~ "300bpRead" ~ "yellow"
    #   ))) +
    geom_point(aes(color=Format_Read_bp)) +
    scale_color_manual(values = c("fmt_100" = "blue", "fmt_150" = "orange", "fmt_160" = "green", "fmt_200" = "yellow", "fmt_250" = "red", "fmt_300" = "purple"),
                       labels = c("fmt_100", "fmt_150", "fmt_160", "fmt_200", "fmt_250", "fmt_300", "fmt_NA")) +
    #scale_color_manual(labels = c("150bpRead", "250bpRead", "300bpRead", "100bpRead"), values = c('green','red', 'yellow', 'blue'), na.translate = F) +
    #scale_color_manual(labels = c("100bpRead", "150bpRead", "250bpRead", "300bpRead"), values=c('blue','red', 'green', 'yellow')) +
    stat_n_text() +
    labs(color = "values") +
    xlim(xs, xf) +
    ylim(ys, yf) + 
    #geom_label(label=paste0("n=",length(final_report_dataset$ReadID)),
    #geom_text(stat='count', group=final_report_dataset$Format_Read_bp, aes(label=..count..),
    #stat_count(geom="text", aes(label=..count.., group=final_report_dataset$Format_Read_bp),
    #geom_label(aes(label=..count.., group=Format_Read_bp),   
    geom_label(label=paste0("n=",length(final_report_dataset$ReadID)),
               x=xval,
               y=yval,
               label.padding = unit(0.55, "lines"), # Rectangle size around label
               label.size = 0.10,
               color = "black") +
    
    ggtitle(my_title) +
    #facet_grid(Platform~Genus)
    theme(panel.spacing = unit(2, "lines")) + #section to increase line spacing
    facet_grid(Platform~Format_Read_bp)
}

#XI.Perform the var_comps_graphics function over the datasets with different parameters
#make conditional statements for graphs

#Show the relationship between...
cat("\nRunning Variable Comparison Graphics:\n")
if (platform == "MiSeq" & genus == "Bord") {
  ###For MiSeq Bord
  #avg_trim_cov vs trimmed read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_bord_atc_trl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Trimmed_Read_bp", "Avg_Trim_Cov",
                                                    0, 400, 0, 400, 40, 300, "Distribution of Avg Trimmed Reads (bp) on ATC")
  miseq_bord_atc_trl_graphics
  print(miseq_bord_atc_trl_graphics)
  dev.off()

  #avg_trim_cov vs raw read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_bord_atc_rrl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Raw_Read_bp","Avg_Trim_Cov",
                                                    0,400, 0,400, 40, 300, "Distribution of Avg Raw Readlengths (bp) on ATC")
  miseq_bord_atc_rrl_graphics
  print(miseq_bord_atc_rrl_graphics)
  dev.off()

  #avg_trim_cov vs total read number
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_bord_atc_trn_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed","Avg_Trim_Cov",
                                                    0,4000000, 0,600, 2000000, 600, "Distribution of Avg Trim Coverage on Total No. Reads")
  miseq_bord_atc_trn_graphics
  print(miseq_bord_atc_trn_graphics)
  dev.off()

  #avg_trim_cov vs S2 total read pairs percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_bord_atc_trpp_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage","Avg_Trim_Cov",
                                                     75,100, 0,600, 85, 600, "Distribution of Avg Trim Coverage on % Total Reads")
  miseq_bord_atc_trpp_graphics
  print(miseq_bord_atc_trpp_graphics)
  dev.off()

  # #avg_trim_cov vs S1 Discarded Reads Percentage
  # png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_dc", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  # miseq_bord_atc_dc_graphics <- var_comps_graphics(Platform_Genus_final_report1, "S1_Discarded_Reads_Percent","Avg_Trim_Cov",
  #                                                  0,100, 0,600, 40, 600, "Distribution of Avg Trim Coverage on % Discarded Reads")
  # miseq_bord_atc_dc_graphics
  # print(miseq_bord_atc_dc_graphics)
  # dev.off()

} else if (platform == "HiSeq" & genus == "Bord") {

  ###For HiSeq Bord
  #Show the relationship between...
  #avg_trim_cov vs trimmed read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_bord_atc_trl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Trimmed_Read_bp","Avg_Trim_Cov",
                                                    0,400, 0,400, 40, 300, "Distribution of Avg Trimmed Reads (bp) on ATC")
  hiseq_bord_atc_trl_graphics
  print(hiseq_bord_atc_trl_graphics)
  dev.off()


  #avg_trim_cov vs raw read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_bord_atc_rrl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Raw_Read_bp","Avg_Trim_Cov",
                                                    0,400, 0,400, 40, 300, "Distribution of Avg Raw Readlengths (bp) on ATC")
  hiseq_bord_atc_rrl_graphics
  print(hiseq_bord_atc_rrl_graphics)
  dev.off()


  #avg_trim_cov vs total read number
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_bord_atc_trn_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed","Avg_Trim_Cov",
                                                    0,4000000, 0,600, 2000000, 600, "Distribution of Avg Trim Coverage on Total No. Reads")
  hiseq_bord_atc_trn_graphics
  print(hiseq_bord_atc_trn_graphics)
  dev.off()


  #avg_trim_cov vs S2 total read pairs percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_bord_atc_trpp_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage","Avg_Trim_Cov",
                                                     75,100, 0,600, 85, 600, "Distribution of Avg Trim Coverage on % Total Reads")
  hiseq_bord_atc_trpp_graphics
  print(hiseq_bord_atc_trpp_graphics)
  dev.off()


  # #avg_trim_cov vs S1 Discarded Reads Percentage
  # png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_dc", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  # hiseq_bord_atc_dc_graphics <- var_comps_graphics(Platform_Genus_final_report1, "S1_Discarded_Reads_Percent","Avg_Trim_Cov",
  #                                                  0,600, 0,600, 0.6, 600, "Distribution of Avg Trim Coverage on % Discarded Reads")
  # hiseq_bord_atc_dc_graphics
  # print(hiseq_bord_atc_dc_graphics)
  # dev.off()

} else if (platform == "MiSeq" & genus == "Coryne") {

  ###For MiSeq Coryne
  #Show the relationship between...
  #avg_trim_cov vs trimmed read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_coryne_atc_trl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Trimmed_Read_bp","Avg_Trim_Cov",
                                                      0,400, 0,400, 40, 300, "Distribution of Avg Trimmed Reads (bp) on ATC")
  miseq_coryne_atc_trl_graphics
  print(miseq_coryne_atc_trl_graphics)
  dev.off()


  #avg_trim_cov vs raw read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_coryne_atc_rrl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Raw_Read_bp","Avg_Trim_Cov",
                                                      0,400, 0,400, 40, 300, "Distribution of Avg Raw Readlengths (bp) on ATC")
  miseq_coryne_atc_rrl_graphics
  print(miseq_coryne_atc_rrl_graphics)
  dev.off()

  #avg_trim_cov vs total read number
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_coryne_atc_trn_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed","Avg_Trim_Cov",
                                                      0,4000000, 0,600, 2000000, 600, "Distribution of Avg Trim Coverage on Total No. Reads")
  miseq_coryne_atc_trn_graphics
  print(miseq_coryne_atc_trn_graphics)
  dev.off()


  #avg_trim_cov vs S2 total read pairs percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_coryne_atc_trpp_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage","Avg_Trim_Cov",
                                                       75,100, 0,600, 85, 600, "Distribution of Avg Trim Coverage on % Total Reads")
  miseq_coryne_atc_trpp_graphics
  print(miseq_coryne_atc_trpp_graphics)
  dev.off()

  # #avg_trim_cov vs S1 Discarded Reads Percentage
  # png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_dc", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  # miseq_coryne_atc_dc_graphics <- var_comps_graphics(Platform_Genus_final_report1, "S1_Discarded_Reads_Percent","Avg_Trim_Cov",
  #                                                    0,600, 0,600, 0.75, 600, "Distribution of Avg Trim Coverage on % Discarded Reads")
  # miseq_coryne_atc_dc_graphics
  # print(miseq_coryne_atc_dc_graphics)
  # dev.off()

} else if (platform == "HiSeq" & genus == "Coryne") {
  ###For HiSeq Coryne
  #Show the relationship between...
  #avg_trim_cov vs trimmed read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_coryne_atc_trl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Trimmed_Read_bp","Avg_Trim_Cov",
                                                      0,400, 0,400, 40, 300, "Distribution of Avg Trimmed Reads (bp) on ATC")
  hiseq_coryne_atc_trl_graphics
  print(hiseq_coryne_atc_trl_graphics)
  dev.off()


  #avg_trim_cov vs raw read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_rrl", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_coryne_atc_rrl_graphics <- var_comps_graphics(Platform_Genus_final_report2, "Avg_Raw_Read_bp","Avg_Trim_Cov",
                                                      0,400, 0,400, 40, 300, "Distribution of Avg Raw Readlengths (bp) on ATC")
  hiseq_coryne_atc_rrl_graphics
  print(hiseq_coryne_atc_rrl_graphics)
  dev.off()


  #avg_trim_cov vs total read number
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trn", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_coryne_atc_trn_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Processed","Avg_Trim_Cov",
                                                      0,4000000, 0,600, 2000000, 600, "Distribution of Avg Trim Coverage on Total No. Reads")
  hiseq_coryne_atc_trn_graphics
  print(hiseq_coryne_atc_trn_graphics)
  dev.off()

  #avg_trim_cov vs S2 total read pairs percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_trpp", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_coryne_atc_trpp_graphics <- var_comps_graphics(Platform_Genus_final_report2, "S2_Total_Read_Pairs_Percentage","Avg_Trim_Cov",
                                                       75,600, 0,600, 85, 600, "Distribution of Avg Trim Coverage on % Total Reads")
  hiseq_coryne_atc_trpp_graphics
  print(hiseq_coryne_atc_trpp_graphics)
  dev.off()

  #avg_trim_cov vs S1 Discarded Reads Percentage
  # png(file.path(outdir, paste0("200EDA_Var_graphics_All_atc_dc", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  # hiseq_coryne_atc_dc_graphics <- var_comps_graphics(Platform_Genus_final_report1, "S1_Discarded_Reads_Percent","Avg_Trim_Cov",
  #                                                    0,600, 0,600, 0.075, 600, "Distribution of Avg Trim Coverage on % Discarded Reads")
  # hiseq_coryne_atc_dc_graphics
  # print(hiseq_coryne_atc_dc_graphics)
  # dev.off()

} else {
    print("Error: Please enter a valid genus or platform.")
}

###################
#XII. Histogram of read lengths for each of the four categories

#Function to make histogram for lengths
Histogram_maker <- function(final_report_platform_genus) {
  platform_genus_avg_read_length <- ggplot(final_report_platform_genus, 
                                           aes(x = Avg_Raw_Read_bp, fill = Read_types)) +
    geom_histogram() +
    #stat_bin(aes(label=..count..)) +
    #scale_fill_manual(name = "Read_length_bp",
    #                  labels = c("Reads>101bp", "Reads<101bp"),
    #                  values=c('red','blue')) +
    scale_fill_manual(name = "Format_Read_bp",
                      labels = c("fmt_100", "fmt_150", "fmt_160", "fmt_200", "fmt_250", "fmt_300", "fmt_NA"), 
                      values= c("fmt_100" = "blue", "fmt_150" = "orange", "fmt_160" = "green", "fmt_200" = "yellow", "fmt_250" = "red", "fmt_300" = "purple", "fmt_NA" = "grey")) +
    
    xlim(0, 300) +
    ylim(0, 2500) +
    #facet_grid(Platform~Genus)
    facet_grid(Platform~Format_Read_bp)
}

#make conditional statements for graphs
cat("\nCreating Histogram Graphics:\n")
platform_keep <- c("MiSeq", "HiSeq", "NextSeq", "NovaSeq")
genus_keep <- c("Bord", "Coryne")
if (platform %in% platform_keep & genus %in% genus_keep) {
    bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_length_graphics.png")), height = 5, width=12, units="in", res=200)
    Xseq_bord_avg_read_length_graphics <- Histogram_maker(Platform_Genus_final_report2)
    Xseq_bord_avg_read_length_graphics
    print(Xseq_bord_avg_read_length_graphics)
    dev.off()
  
  } else {
    print("Please enter a valid platform/genus option.")


  }
#if (platform == "MiSeq" & genus == "Bord") {
    #Run it for miseq bord
    #png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "avg_raw_read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   miseq_bord_avg_read_length_graphics <- Histogram_maker(Platform_Genus_final_report2)
  #   miseq_bord_avg_read_length_graphics
  #   print(miseq_bord_avg_read_length_graphics)
  #   dev.off()
  # 
  # } else if (platform == "HiSeq" & genus == "Bord")  {
  #   #Run it for hiseq bord
  #   #png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "avg_raw_read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   hiseq_bord_avg_read_length_graphics <- Histogram_maker(Platform_Genus_final_report2)
  #   hiseq_bord_avg_read_length_graphics
  #   print(hiseq_bord_avg_read_length_graphics)
  #   dev.off()
  # 
  # } else if (platform == "MiSeq" & genus == "Coryne")  {
  #   #Run it for miseq coryne
  #   #png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "avg_raw_read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   miseq_coryne_avg_read_graphics <- Histogram_maker(Platform_Genus_final_report2)
  #   miseq_coryne_avg_read_graphics 
  #   print(miseq_coryne_avg_read_graphics )
  #   dev.off()
  # 
  # } else if (platform == "HiSeq" & genus == "Coryne")  {
  #   #Run it for hiseq coryne
  #   #png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "avg_raw_read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  #   hiseq_coryne_avg_read_graphics <- Histogram_maker(Platform_Genus_final_report2)
  #   hiseq_coryne_avg_read_graphics 
  #   print(hiseq_coryne_avg_read_graphics )
  #   dev.off()
  # 
  # } else {
  #   print("Please enter a valid platform/genus option.")
  #   
  # 
  # }

#XIII. Barplot for Outliers table for Avg Raw Read
#How to run this part with only one type of read

cat("\nTesting Bar Plot Variables for Outliers Table Graphics for Avg Raw Read:\n")
outlier_counts_arr <- table(Platform_Genus_Outliers_table0$Avg_Raw_Read_bp_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_arr) == 0) {
  print("Skipping. The Input is empty")
} else {
cat("\nCreating Bar Plot Graphics for Outliers Table for Avg Raw Read:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_avg_raw_read <- barplot(unlist(outlier_counts_arr), main=paste0("Outlier Distribution of Avg_Raw_Read"), xlim = c(0, 100), 
        xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_arr))),  col = c('red', 'yellow', 'green'))
print(outlier_distr_avg_raw_read)
dev.off()
}

#trimmed read
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for Avg Trim Read:\n")
outlier_counts_atr <- table(Platform_Genus_Outliers_table2$Avg_Trimmed_Read_bp_Outlier_type)
if (length(outlier_counts_atr) == 0) {
  print("Skipping. The Input is empty")
} else {
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Trimmed_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
cat("\nCreating Bar Plot Graphics for Outliers Table for Avg Trim Read:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_trim_read <- barplot(unlist(outlier_counts_atr), main=paste0("Outlier Distribution of Avg_Trimmed_Read"),
                                  xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_atr))), col = c('red', 'yellow', 'green'))
print(outlier_distr_trim_read)
dev.off()
}

#Avg trim cov
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for Avg Trim Coverage:\n")
outlier_counts_atc <- table(Platform_Genus_Outliers_table2$Avg_Trim_Cov_Outlier_type)
if (length(outlier_counts_atc) == 0) {
  print("Skipping. The Input is empty")
} else {
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Trim_Cov_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
cat("\nCreating Bar Plot Graphics for Outliers Table for Avg Trim Coverage:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Trim_Cov_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_avg_trim_cov <- barplot(unlist(outlier_counts_atc), main=paste0("Outlier Distribution of Avg Trim Cov"),
                                   xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_atc))), col = c('red', 'yellow', 'green'))
print(outlier_distr_avg_trim_cov)
dev.off()
}

#S1 Input Reads
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S1 Input Reads:\n")
outlier_counts_S1IR <- table(Platform_Genus_Outliers_table2$S1_Input_reads_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S1_Input_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S1IR) == 0) {
    print("Skipping. The Input is empty")
  } else {
cat("\nCreating Bar Plot Graphics for Outliers Table for S1 Input Reads:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S1_Input_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_S1_Input_reads <- barplot(unlist(outlier_counts_S1IR), main=paste0("Outlier Distribution of S1_Input_reads"),
                                   xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S1IR))), col = c('red', 'yellow', 'green'))
print(outlier_distr_S1_Input_reads)
dev.off()
}

#S1_Contaminant_reads
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S1 Contaminant Reads:\n")
outlier_counts_S1CR <- table(Platform_Genus_Outliers_table2$S1_Contaminant_reads_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S1_Contaminant_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S1CR) == 0) {
  print("Skipping. The Input is empty")
} else {
cat("\nCreating Bar Plot Graphics for Outliers Table for S1 Contaminant Reads:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S1_Contaminant_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_S1_Contaminant_reads <- barplot(unlist(outlier_counts_S1CR), main=paste0("Outlier Distribution of S1_Contaminant_reads"),
                                   xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S1CR))), col = c('red', 'yellow', 'green'))
print(outlier_distr_S1_Contaminant_reads)
dev.off()
}

#S2_Read_Pairs_Written
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S2 Read Pairs Written:\n")
outlier_counts_S2RPW <- table(Platform_Genus_Outliers_table2$S2_Read_Pairs_Written_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S2RPW_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S2RPW) == 0) {
  print("Skipping. The Input is empty")
} else {
cat("\nCreating Bar Plot Graphics for Outliers Table for S2 Read Pairs Written:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S2RPW_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_S2_Read_Pairs_Written <- barplot(unlist(outlier_counts_S2RPW), main=paste0("Outlier Distribution of S2_Read_Pairs_Written"),
                                   xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S2RPW))), col = c('red', 'yellow', 'green'))
print(outlier_distr_S2_Read_Pairs_Written)
dev.off()
}

#S2_Total_Read_Pairs_Processed
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S2 Total Read Pairs Processed:\n")
outlier_counts_S2TRPP <- table(Platform_Genus_Outliers_table2$S2_Total_Read_Pairs_Processed_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S2TRPP_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S2TRPP) == 0) {
  print("Skipping. The Input is empty")
} else {
cat("\nCreating Bar Plot Graphics for Outliers Table for S2 Total Read Pairs Processed:\n")
bitmap(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S2TRPP_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
outlier_distr_S2_Total_Read_Pairs_Processed <- barplot(unlist(outlier_counts_S2TRPP), main=paste0("Outlier Distribution of S2_Total_Read_Pairs_Processed"), 
                                                       xlim = c(0, 100),
                                                       xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S2TRPP))), col = c('red', 'yellow', 'green'))
print(outlier_distr_S2_Total_Read_Pairs_Processed)
dev.off()
}


#XVI. Get Session info
session.info <- list(sessionInfo = sessionInfo(), options(), RNGkind = RNGkind(), Sys.info = Sys.info(), Date = date())







