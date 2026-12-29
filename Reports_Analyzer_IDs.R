#########################################
#Reports_Analyzer_IDs.R
#Version 1.0
#Description: Rcode to perform exploratory and statistical
#data analysis on QC metrics from reports files
#Author: Diego Morales
#First Draft Date: 03/06/2021
#Reviewer:
#########################################

#I. Load libraries and Set Up Directories
#.libPaths("/path/to/R/x86_64-pc-linux-gnu-library/4.0")
#use this library for public use
#.libPaths("/path/to/R/x86_64-pc-linux-gnu-library/4.0")
#.libPaths("/path/to/R/x86_64-pc-linux-gnu-library/4.0")


#try reinstalling tidyverse if package conflicts arise
#install.packages("tidyverse", dependencies = TRUE, repos = "https://cran.r-project.org/")


library(data.table)
library(tidyverse)
library(tidyselect)
library(janitor)
library(labeling)
library(ggpubr)
#library(rstatix)
library(cowplot)
library(optparse)
library(logr)

#optparse script to make options to handle bash arguments
option_list = list(
  make_option("--input", type="character", default=FALSE,
              help="input file directory"),
  make_option("--output", type="character", default=FALSE,
              help="output file directory"),
  make_option("--TYPE", type="character", default=FALSE,
              help="genus identity"),
  make_option("--IDNO", type="character", default=FALSE,
              help="platform identity")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser)


#for final bash
indir <- file.path(opt$input)
outdir <- file.path(opt$output)
TYPE <- opt$TYPE
IDNO <- opt$IDNO
date <- format(Sys.Date(), "%Y%m%d")


#Development Stage: DEV, or Validated: VAL, change to VAL upon final version
qc <- "DEV"


#II. Set up log file and Load the file created by Reports_parser.R
#for use with bash wrapper, replace all instances of the next 4 _final_reports0 files with TYPE_IDNO_final_report0
#Keep Lane ID tags, HiSeq have L002

#Test w/ generalizable variable
# MiSeq_Coryne_indir <- "/path/to/test_Analyzer_IDs/20220527"
# TYPE <- "RUNDATE"
# IDNO <- "20241104"
# TYPE_IDNO_final_report0 <- read.csv(file.path(MiSeq_Coryne_indir, "100QC_DEV_RUNDATE_20220527_Sel_SumStats_20220518.csv"))

#set up log file
logpath <- file.path(outdir, paste0('200EDA_',qc,'_',TYPE,'_',IDNO,'_SumStats_',date,'.log'))
lf <- log_open(logpath)

log_print(paste0("Log file for ", TYPE, " ", IDNO, " ", date))

#Get files with optparse scenario
#Need to update error catching when no file is found.
sumstats_files0 <- intersect(dir(indir, full.names = FALSE, pattern = IDNO), 
                             dir(indir, full.names = FALSE, pattern = "100QC_DEV_All"))

sumstats_files1 <- sumstats_files0[ !grepl("Errors", sumstats_files0) ]

if (length(sumstats_files1) != 0) {
  cat("\n")
  print(paste0("Processing file: ", sumstats_files1))
  cat("\n")
  TYPE_IDNO_final_report0_test <- sumstats_files1 %>%
    map(~ read_csv(file.path(indir, .))) %>%
    purrr::reduce(rbind)
  TYPE_IDNO_final_report0_test
  TYPE_IDNO_final_report0 <- data.frame(TYPE_IDNO_final_report0_test) 
  

} else {
  print("Error: No Entries Found.  Please Check that the file name is correctly formatted, and that the input directory and IDNO are correct.")
  stop()
}

#III. Get some information on the loaded file
dim(TYPE_IDNO_final_report0)
cat("\n")
names(TYPE_IDNO_final_report0)
cat("\n")
str(TYPE_IDNO_final_report0)
cat("\n")
summary(TYPE_IDNO_final_report0)
cat("\n")
summary(TYPE_IDNO_final_report0[4:13])

#Get table of How Many of Each Format we have
if ("Format_Read_bp" %in% colnames(TYPE_IDNO_final_report0)) {
  TYPE_IDNO_final_report0$Format_Read_bp <- paste0("fmt_", TYPE_IDNO_final_report0$Format_Read_bp)
  class(TYPE_IDNO_final_report0)
  TYPE_IDNO_final_report1 <- TYPE_IDNO_final_report0 #%>%
    #dplyr::group_by(Format_Read_bp)
  
  fmt_count0 <- table(TYPE_IDNO_final_report1$Format_Read_bp, useNA = "always")
  write.csv(fmt_count0, file=file.path(outdir, paste0('200EDA_',qc,'_',TYPE, '_', IDNO, '_Sel_FormatCount_',date,'.csv')), row.names = TRUE, quote = FALSE)
} else {
  cat("\nSkipping, older file without Format Column reads.\n")
  TYPE_IDNO_final_report1 <- TYPE_IDNO_final_report0
}


#IV. Store Some Basic Information and statistics

TYPE_IDNO_avg1 <- as.data.frame(apply(TYPE_IDNO_final_report0,2,summary))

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

Quartile_Hunter <- function(TYPE_IDNO_Subset, my_col){
  #set up and generalize the variable name you want to work with
  #varname <- enquo(my_col)
  test2 <- TYPE_IDNO_Subset %>%
    #select(.data[[my_col]])
    select(all_of(my_col))
  print("Passed Point")
  #perform quantile function
  test3 <- apply(test2, 2, quantile, na.rm=TRUE)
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
  
  #Wanted to put in TYPE and IDNO Too
  TYPE_IDNO1 <- c("TYPE", "IDNO")
  my_value <- c(TYPE, IDNO)
  TYPE_IDNO_ID0 <- t(data.frame(TYPE_IDNO1, my_value))
  TYPE_IDNO_ID1 <- TYPE_IDNO_ID0
  colnames(TYPE_IDNO_ID1) <- TYPE_IDNO_ID1[1, ]
  TYPE_IDNO_ID2 <- data.frame(TYPE_IDNO_ID1)[-1, ]
  TYPE_IDNO_ID3 <- TYPE_IDNO_ID2
  rownames(TYPE_IDNO_ID3) <- NULL
  Quartile_table <- cbind(TYPE_IDNO_ID3, test6)
}

#2.) Outlier_Hunter Function
#Function to Generate the Outlier table
#Outlier Hunter function takes 4 arguments: the dataset, column/variable of interest, 
#Q1 and Q3. Q1 and Q3 are stored in the results of Quartile_Hunter.
#Input ex: MiSeq_Bord_final_report0, Avg_Trim_Cov, MiSeq_Bord_Quartiles_ATC$First_Quartile[1], MiSeq_Bord_Quartiles_ATC$Third_Quartile[1]
#Usage ex: Outlier_Hunter(MiSeq_Bord_final_report0, Avg_Trim_Cov, 
#MiSeq_Bord_Quartiles_ATC$First_Quartile[1], MiSeq_Bord_Quartiles_ATC$Third_Quartile[1])

#Here is the Function to get the Outlier Table
Outlier_Hunter <- function(TYPE_IDNO_final_report0, my_col, Q1, Q3) {
  #set up and generalize the variable name you want to work with
  #varname <- enquo(my_col)
  #get the outliers
  TYPE_IDNO_Variable_Outliers0 <- TYPE_IDNO_final_report0 %>%
    #select(ReadID, TYPE, IDNO, .data[[my_col]]) %>%
    select(ReadID, TYPE, IDNO,  all_of(my_col)) %>%
    #Tell if it is an outlier, and if so, what kind of outlier 
    mutate(
      Q1_Threshold = Q1,
      Q3_Threshold = Q3,
      Outlier_type = 
        case_when(
          #.data[[my_col]] < Q1_Threshold ~ "Lower_Outlier",
          across(all_of(my_col)) < Q1_Threshold ~ "Lower_Outlier",
          #.data[[my_col]] > Q3_Threshold ~ "Upper_Outlier",
          across(all_of(my_col)) > Q3_Threshold ~ "Upper_Outlier",
          #.data[[my_col]] >= Q1_Threshold & .data[[my_col]] <=  Q3_Threshold ~ "Normal"
          across(all_of(my_col)) >= Q1_Threshold & across(all_of(my_col)) <=  Q3_Threshold ~ "Normal"
        )
    )
  return(TYPE_IDNO_Variable_Outliers0)
}


#3.) Summary_Maker Function
#Function to Generate the Summary Table for Outliers Dataset
#Need the output dataset from Outlier_Hunter and the Column/Variable of Interest
#Input ex: MiSeq_Bord_outliers_ATC, Avg_Trim_Cov 
#Usage ex: Summary_Maker(MiSeq_Bord_outliers_ATC, Avg_Trim_Cov)
#Need only 1 summary table, only need to run once

Summary_Maker <- function(TYPE_IDNO_Outliers_table0, my_col) {
  TYPE_IDNO_Summary_table0 <- TYPE_IDNO_Outliers_table0 %>%
    gather(Outlier_Type_Metric, "Outlier_type", ends_with("Outlier_type")) %>%
    gather(Q1_Threshold_Metric, "Q1_Threshold", ends_with("Q1_Threshold")) %>%
    gather(Q3_Threshold_Metric, "Q3_Threshold", ends_with("Q3_Threshold")) %>%
    #this line accounts for change in function execution for multivariables, gather all variables
    gather(Metric, "Metric_Value", all_of(my_col)) %>%
    #####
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
    separate(col = Outlier_Type_Metric, into = c("Outlier_Type_Metric1", "Outlier_Type_Metric2"), sep = "\\.") %>%
    filter(Outlier_Type_Metric1 %in% Metric)  %>%
    separate(col = Q1_Threshold_Metric, into = c("Q1_Threshold_Metric1", "Q1_Threshold_Metric2"), sep = "\\.") %>%
    filter(Q1_Threshold_Metric1 %in% Metric)  %>%
    separate(col = Q3_Threshold_Metric, into = c("Q3_Threshold_Metric1", "Q3_Threshold_Metric2"), sep = "\\.") %>%
    filter(Q3_Threshold_Metric1 %in% Metric) %>%
    group_by(TYPE, IDNO, Metric, Outlier_type, Q1_Threshold,
             Q3_Threshold) %>%
    select(ReadID, TYPE, IDNO, Metric, Metric_Value, Outlier_type,
           Summary_Min, Q1_Threshold, Summary_Mean,
           Summary_Median, Q3_Threshold, Summary_Max) %>%
    group_by(TYPE, IDNO, Metric, Outlier_type, Summary_Min, Q1_Threshold, Summary_Mean,
             Summary_Median, Q3_Threshold, Summary_Max) %>%
    summarise(
      count = n()
    ) %>%
    select(TYPE, IDNO, Metric, Outlier_type, Summary_Min, Q1_Threshold, Summary_Mean,
           Summary_Median, Q3_Threshold, Summary_Max, everything()) %>%
    spread(key = Outlier_type, value = count) #%>%
  # mutate(
  #   Total = length(TYPE_IDNO_Outliers_table0$ReadID)
  # )
  Outlier_col_check <- c("Lower_Outlier", "Normal", "Upper_Outlier")
  for (name in Outlier_col_check) {
    if (!name %in% colnames(TYPE_IDNO_Summary_table0)) {
      TYPE_IDNO_Summary_table0[, name] <- 0
    }
  }
  TYPE_IDNO_Summary_table1 <- TYPE_IDNO_Summary_table0
  TYPE_IDNO_Summary_table2 <- TYPE_IDNO_Summary_table1 %>%
    mutate(
      Total = length(TYPE_IDNO_Outliers_table0$ReadID)
    ) 
  #Now Handles Cases where there's NAs in outliers
  if ("<NA>" %in% names(TYPE_IDNO_Summary_table2)) {
    names(TYPE_IDNO_Summary_table2)[names(TYPE_IDNO_Summary_table2) == "<NA>"] <- "na_column"
    TYPE_IDNO_Summary_table3 <- TYPE_IDNO_Summary_table2 %>%
      select(-"Total", "Total")
  } else { 
    (!"<NA>" %in% names(TYPE_IDNO_Summary_table2)) 
    TYPE_IDNO_Summary_table2 <- TYPE_IDNO_Summary_table2 %>% mutate(na_column = 0)
    TYPE_IDNO_Summary_table3 <- TYPE_IDNO_Summary_table2 %>%
      select(-"Total", "Total")
  }
  
  return(TYPE_IDNO_Summary_table3)
}


##### VI. Test and run the Functions created in Section VI.
##For ATC
#MiSeq_Bord
#test for 1 variable
#MiSeq_Bord_Quartiles_ATC <- Quartile_Hunter(MiSeq_Bord_final_report0, Avg_Trim_Cov)
#MiSeq_Bord_Quartiles_ATC

#Now do it with a For loop for all variables MiSeq Bord
#Variables list
#Here is the line where the variables of interest are stored
#Hardcoded Version, change line below to change which & how many variables are added
#col_var_quartiles <- c("Avg_Trim_Cov", "S2_Total_Read_Pairs_Processed")
#names(TYPE_IDNO_final_report0) #show the variable names

#Get all of the measurable variables #used MiSeq_Bord_final_report0 for test
#exclude #8 because that is Genomic size, this will not vary here
#Needed to change indexes for IDs, they were returning non-numeric data
#col_var_quartiles0 <- names(TYPE_IDNO_final_report0)[c(6:8, 10:15)]

#use this line if dataframe contains Format_Read_bp column, use if/then statement in future upgrade
#col_var_quartiles0 <- names(TYPE_IDNO_final_report1)[c(7:9, 11:16, 18)]
#col_var_quartiles0 <- names(TYPE_IDNO_final_report1)[c(8:10, 12:17, 22)]
#unhardcoded version
col_var_quartiles0_test <- TYPE_IDNO_final_report1 %>% select(where(is.numeric))


if("Format_Read_bp" %in% colnames(TYPE_IDNO_final_report1)) {
  cat("\nNewer File: Format_Read_bp Column is present.\n")
  #col_var_quartiles0 <- names(TYPE_IDNO_final_report1)[c(7:10, 11:16, 18)];
  #col_var_quartiles0 <- names(TYPE_IDNO_final_report1)[c(8:10, 12:17, 22)]
  col_var_quartiles0_test1 <- col_var_quartiles0_test %>%
    select(-c("IDNO", "Genome_Size_Mb", "RunID"))
  col_var_quartiles0 <- names(col_var_quartiles0_test1)
  print(col_var_quartiles0)
} else {
  cat("\nOlder File: Format_Read_bp Column is not present.\n")
  #col_var_quartiles0 <- names(TYPE_IDNO_final_report1)[c(6:8, 10:15)]
  col_var_quartiles0_test1 <- col_var_quartiles0_test %>%
    select(-c("IDNO", "Genome_Size_Mb"))
  col_var_quartiles0 <- names(col_var_quartiles0_test1)
  print(col_var_quartiles0)
}


#Get some of the measurable variables, ex: Avg_Trim_Cov & S2_Total_Read_Pairs_Processed
#***change this line to change the variables***
col_var_quartiles <- col_var_quartiles0 #[c(2,9)]
str(col_var_quartiles)
#print(col_var_quartiles)


#setup a list to collect results from all iterations of the Quartile_Hunter function's execution
cat("\nRunning Quartile Hunter\n")
quartile_list_TYPE_IDNO <- list()
for (y in col_var_quartiles) {
  print(paste0("Quartile Hunter is Processing Variable: ", y))
  #str(TYPE_IDNO_final_report1)
  #quartile_results0 <- Quartile_Hunter(TYPE_IDNO_final_report1, as.numeric(y))
  quartile_results0 <- Quartile_Hunter(TYPE_IDNO_final_report1, y)
  quartile_list_TYPE_IDNO[[y]] <- quartile_results0
}

TYPE_IDNO_Quartiles <- do.call(rbind.data.frame, quartile_list_TYPE_IDNO)


##Execution Test for 1 variable of Outlier_Hunter
#outlier_results_1var <- Outlier_Hunter(MiSeq_Bord_final_report0, "Avg_Trim_Cov",
#                                       MiSeq_Bord_Quartiles$First_Quartile[1], MiSeq_Bord_Quartiles$Third_Quartile[1])


#Now Perform the loop for Outlier_Hunter
#Got the loop for MiSeq Bord.  Use this logic to get the other datasets
#store the row names of MiSeq Bord Quartiles Variables into col_var_outliers
col_var_outliers <- row.names(TYPE_IDNO_Quartiles)
#col_var_outliers <- c("Avg_Trim_Cov")
#***change line above to change input of variables few into Outlier Hunter Function***

cat("\nRunning Outlier Hunter: \n")
outlier_list_TYPE_IDNO <- list()
for (y in col_var_outliers) {
  print(paste0("Outlier Hunter is Processing Variable: ", y))
  outlier_results0 <- Outlier_Hunter(TYPE_IDNO_final_report1, y, TYPE_IDNO_Quartiles[y, "First_Quartile"],
                                     TYPE_IDNO_Quartiles[y, "Third_Quartile"])
  outlier_results1 <- outlier_results0
  colnames(outlier_results1)[5:7] <- paste0(y, "_", colnames(outlier_results1[, c(5:7)]), sep = "")
  outlier_list_TYPE_IDNO[[y]] <- outlier_results1
}

TYPE_IDNO_Outliers_table0 <- reduce(outlier_list_TYPE_IDNO, left_join, by = c("ReadID", "TYPE", "IDNO"))


############

#test for 1 variable each
#sum_test2 <- Summary_Maker(MiSeq_Bord_Outliers_table0, "Avg_Trim_Cov")
#sum_test3 <- Summary_Maker(MiSeq_Bord_Outliers_table0, "S2_Total_Read_Pairs_Processed")

#Get the measurable variables
col_var_summary0 <- colnames(TYPE_IDNO_Outliers_table0)

#Due to the way this is set up, every 4th column will have the variable of interest
col_var_summary1 <- col_var_summary0[seq.int(0L, length(col_var_summary0), 4L)]

#choose variables of interest and store them here
#***change this line to change variables***
col_var_summary2 <- col_var_summary1 

#run the for loop for the summary stable
cat("\nRunning Summary Maker: \n")
cat("\n")
Summary_TYPE_IDNO <- list()
for (z in col_var_summary2) {
  cat("\n")
  print(paste0("Summary Maker is Summarizing Variable: ", z))
  Summary_TYPE_IDNO_Table0 <- Summary_Maker(TYPE_IDNO_Outliers_table0, z)
  Summary_TYPE_IDNO[[z]] <- Summary_TYPE_IDNO_Table0
  cat("\n")
}

#Check the names of each dataframe
for (name in names(Summary_TYPE_IDNO)) {
  cat("\nData Frame for Variable:", name, "\n")
  print(colnames(Summary_TYPE_IDNO[[name]]))
}

TYPE_IDNO_Summary_Table0 <- do.call(rbind.data.frame, Summary_TYPE_IDNO)

#We will use/rename as needed to accomodate for all datasets

########

#VII. Write out the Deliverable Tables and Lists
date <- format(Sys.Date(), "%Y%m%d")
date
#genus
#platform

#Quartile Table
write.csv(TYPE_IDNO_Quartiles, file=file.path(outdir, paste0('200EDA_',qc,'_',TYPE, '_', IDNO, '_Sel_Quartiles_Table_',date,'.csv')), row.names = TRUE)
#Outliers Table
write.csv(TYPE_IDNO_Outliers_table0, file=file.path(outdir, paste0('200EDA_',qc,'_',TYPE, '_', IDNO, '_Sel_Outliers_Table_',date,'.csv')), row.names = TRUE)
#Summary Table
write.csv(TYPE_IDNO_Summary_Table0, file=file.path(outdir, paste0('200EDA_',qc,'_',TYPE, '_', IDNO, '_Sel_Summary_Table_',date,'.csv')), row.names = TRUE)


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
      #Read_types =
      #  case_when(
      #    Avg_Raw_Read_bp <= 100 ~ "Reads<100bp",
      #    Avg_Raw_Read_bp > 100 ~ "Reads>100bp"
      #  )
    ) %>%
    relocate(S1_Discarded_Reads_Percent, .before = S1_Result_reads)
}

#Run this Over all the dataset of interest
#Generalized dataset
#TYPE_IDNO_final_report2 <- variable_maker(TYPE_IDNO_final_report0)
#TYPE_IDNO_final_report1 <- gsub("\\\"\\\"", "\"", TYPE_IDNO_final_report1)
TYPE_IDNO_final_report2 <- variable_maker(TYPE_IDNO_final_report1)



####Graphics Section
##Set up if then run cases using the TYPE and IDNO options supplied by the bash wrapper

#IX.  Make Exploratory Data Graphs (try a boxplot) By TYPE
#Percentage Discarded Reads
give.n <- function(x){
  return(data.frame(y = mean(x) , label = paste0("n = ", length(x))))
}

#Function for making the Exploratory Data Analysis
#Needs following inputs: dataset, variable/col choice (y0),  
#y-limit upper(ylu), y label & units (ylab0), vjust limit (vjl), hjust limit (hjl)
EDA_graphics <- function(TYPE_IDNO_final_report, y0, yll, ylu, ylab0, vjl, hjl) {
  #EDA_var <- TYPE_IDNO_final_report %>% ggplot(aes(x=Genus, y = .data[[y0]], fill=Genus)) +
  if (!"Format_Read_bp" %in% colnames(TYPE_IDNO_final_report)) {
    message("Format_Read_bp absent. Skipping.")
    return(NULL)  # Skip to the next step by returning NULL or any other appropriate action
  }
  EDA_var <- TYPE_IDNO_final_report %>% ggplot(aes(x=Format_Read_bp, y = .data[[y0]], fill=Format_Read_bp)) + #removed as.factor()
    geom_boxplot() +
    theme_bw(base_size=10) + 
    ylim(yll, ylu) +
    ylab(ylab0) +
    stat_summary(fun.data = give.n, geom = "text", vjust = vjl, hjust = hjl) +
    facet_grid(~Platform)
  EDA_var
}

#Will need to change input for graphics so it can handle TYPE and IDNO parameters
#change the range for percentage to 100
#graphics visual parameters determined according to testing for best fit
cat("\nRunning Exploratory Data Graphics:\n")
TYPE_Keep <- c("RUNDATE", "LIMSID")
if (TYPE %in% TYPE_Keep) {
    #Average Trim Coverage
    EDA_graphics_ATC <- EDA_graphics(TYPE_IDNO_final_report2, "Avg_Trim_Cov",0, 500, "Avg_Trim_Cov", -9.0, 0.5)
    EDA_graphics_ATC

    #Total_Read_Pairs_Percentage
    EDA_graphics_S2TRPP <- EDA_graphics(TYPE_IDNO_final_report2, "S2_Total_Read_Pairs_Percentage",93, 100, "S2_Total_Read_Pairs_Percentage", 3.0, 2.0)
    EDA_graphics_S2TRPP

    #Total_Read_Pairs_Numbers
    EDA_graphics_S2TRPN <- EDA_graphics(TYPE_IDNO_final_report2, "S2_Total_Read_Pairs_Processed",0, 5e+06, "S2_Total_Read_Pairs_Processed", -9.0, 0)
    EDA_graphics_S2TRPN

    #put these together
    #png(file.path(outdir, paste0("200EDA_Total_Sel", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
    bitmap(file.path(outdir, paste0("200EDA_Total_Sel", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
    EDA_total <- ggarrange(EDA_graphics_ATC, EDA_graphics_S2TRPP, EDA_graphics_S2TRPN,
                           labels = c("A.", "B.", "C."),
                           nrow = 2,
                           ncol = 2)
    EDA_total_final <- annotate_figure(EDA_total, top = text_grob("Exploratory Data Analysis of Rundate and Identity Number"))
    print(EDA_total_final)
    dev.off()
  } else {
    stop("Error: Please enter a valid TYPE or IDNO.")
  }
  


###########################################
#X. Show relationships between key variables
#Set up Main Functions
#Function for comparing variables to each other
#Needs following inputs: final report dataset, independent variable (my_col_x), dependent variable (my_col_y),
#xlim start (xs), xlim finish (xf), ylim start (ys), ylim finish (yf), 
#geom_label's xval (xval), geom_label's yval (yval), descriptive graph title (my_title)

var_comps_graphics <- function(final_report_dataset, my_col_x, my_col_y, xs, xf, ys, yf, xval, yval, my_title) {
  # Check if fmt_count0 exists and if Format_Read_bp column is present
  str(final_report_dataset)
  if (!exists("fmt_count0") %in% colnames(final_report_dataset)) {
    message("fmt_count0 does not exist. Skipping.")
    return(NULL)  # Skip processing if fmt_count0 does not exist
  }
  
  if (!"Format_Read_bp" %in% colnames(final_report_dataset)) {
    message("Format_Read_bp absent in the dataset. Skipping.")
    return(NULL)  # Skip processing if Format_Read_bp does not exist
  }
  
  miseq_bord_comp <- ggplot(data = final_report_dataset,
                            aes(y = .data[[my_col_y]], x = .data[[my_col_x]], group = as.factor(Format_Read_bp))) +
    geom_point(aes(color = Format_Read_bp)) +
    scale_color_manual(values = c("fmt_100" = "blue", 
                                  "fmt_160" = "green", 
                                  "fmt_200" = "yellow", 
                                  "fmt_250" = "red", 
                                  "fmt_300" = "purple"), 
                       labels = c("fmt_100", "fmt_160", "fmt_200", "fmt_250", "fmt_300")) +
    labs(color = "Values") +
    xlim(xs, xf) +
    ylim(ys, yf) +
    geom_label(label=paste0("n=", length(final_report_dataset$ReadID)),
               x=xval,
               y=yval,
               label.padding = unit(0.55, "lines"), # Rectangle size around label
               label.size = 0.10,
               color = "black") +
    
    ggtitle(my_title) +
    facet_grid(IDNO ~ TYPE)
  
  return(miseq_bord_comp)  # Return the plot object
}

#XI.Perform the var_comps_graphics function over the datasets with different parameters
#make conditional statements for graphs

#Show the relationship between...
#need R equvalent to test for 8 numbers and 7 alphanumerics TYPE_IDNO_final_report2
cat("\nRunning Variable Comparison Graphics:\n")

if (TYPE == "RUNDATE") {
  ###For MiSeq Bord
  #avg_trim_cov vs trimmed read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_trl_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "Avg_Trimmed_Read_bp", "Avg_Trim_Cov",
                                                   0, 400, 0, 400, 40, 300, "Distribution of Avg Trimmed Reads (bp) on ATC")
  TYPE_IDNO_atc_trl_graphics
  print(TYPE_IDNO_atc_trl_graphics)
  dev.off()
  
  #avg_trim_cov vs raw read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_rrl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_rrl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_rrl_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "Avg_Raw_Read_bp","Avg_Trim_Cov",
                                                   0,400, 0,400, 40, 300, "Distribution of Avg Raw Readlengths (bp) on ATC")
  TYPE_IDNO_atc_rrl_graphics
  print(TYPE_IDNO_atc_rrl_graphics)
  dev.off()
  
  #avg_trim_cov vs total read number
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trn", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trn", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_trn_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "S2_Total_Read_Pairs_Processed","Avg_Trim_Cov",
                                                   0,4000000, 0,600, 2000000, 600, "Distribution of Avg Trim Coverage on Total No. Reads")
  
  TYPE_IDNO_atc_trn_graphics
  print(TYPE_IDNO_atc_trn_graphics)
  dev.off()
  
  #avg_trim_cov vs S2 total read pairs percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trpp", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trpp", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_trpp_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "S2_Total_Read_Pairs_Percentage","Avg_Trim_Cov",
                                                    75,100, 0,600, 85, 600, "Distribution of Avg Trim Coverage on % Total Reads")
  
  TYPE_IDNO_atc_trpp_graphics
  print(TYPE_IDNO_atc_trpp_graphics)
  dev.off()
  
  #avg_trim_cov vs S1 Discarded Reads Percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_dc", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_dc", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  miseq_bord_atc_dc_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "S1_Discarded_Reads_Percent","Avg_Trim_Cov",
                                                   0,100, 0,600, 40, 600, "Distribution of Avg Trim Coverage on % Discarded Reads")
  miseq_bord_atc_dc_graphics
  print(miseq_bord_atc_dc_graphics)
  dev.off()
  
} else if (TYPE == "LIMSID") {
  
  ###For HiSeq Bord
  #Show the relationship between...
  #avg_trim_cov vs trimmed read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_trl_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "Avg_Trimmed_Read_bp","Avg_Trim_Cov",
                                                   0,400, 0,400, 40, 300, "Distribution of Avg Trimmed Reads (bp) on ATC")
  TYPE_IDNO_atc_trl_graphics
  print(TYPE_IDNO_atc_trl_graphics)
  dev.off()
  
  
  #avg_trim_cov vs raw read lengths
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_rrl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_rrl", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_rrl_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "Avg_Raw_Read_bp","Avg_Trim_Cov",
                                                   0,400, 0,400, 40, 300, "Distribution of Avg Raw Readlengths (bp) on ATC")
  TYPE_IDNO_atc_rrl_graphics
  print(TYPE_IDNO_atc_rrl_graphics)
  dev.off()
  
  
  #avg_trim_cov vs total read number
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trn", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trn", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_trn_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "S2_Total_Read_Pairs_Processed","Avg_Trim_Cov",
                                                   0,4000000, 0,600, 2000000, 600, "Distribution of Avg Trim Coverage on Total No. Reads")
  TYPE_IDNO_atc_trn_graphics
  print(TYPE_IDNO_atc_trn_graphics)
  dev.off()
  
  
  #avg_trim_cov vs S2 total read pairs percentage
  #png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trpp", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  bitmap(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_trpp", "_", qc, "_", TYPE, "_", IDNO, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_atc_trpp_graphics <- var_comps_graphics(TYPE_IDNO_final_report2, "S2_Total_Read_Pairs_Percentage","Avg_Trim_Cov",
                                                    75,100, 0,600, 85, 600, "Distribution of Avg Trim Coverage on % Total Reads")
  TYPE_IDNO_atc_trpp_graphics
  print(TYPE_IDNO_atc_trpp_graphics)
  dev.off()
  
  
  #avg_trim_cov vs S1 Discarded Reads Percentage
  png(file.path(outdir, paste0("200EDA_Var_graphics_Sel_atc_dc", "_", qc, "_", platform, "_", genus, "_", date, ".png")), height = 5, width=12, units="in", res=200)
  hiseq_bord_atc_dc_graphics <- var_comps_graphics(Platform_Genus_final_report1, "S1_Discarded_Reads_Percent","Avg_Trim_Cov",
                                                   0,600, 0,600, 0.6, 600, "Distribution of Avg Trim Coverage on % Discarded Reads")
  hiseq_bord_atc_dc_graphics
  print(hiseq_bord_atc_dc_graphics)
  dev.off()
  
} else {
  print("Error: Please enter a valid TYPE or IDNO.")
}


###################
#XII. Histogram of read lengths for each of the four categories

# Function to make histogram for lengths
Histogram_maker <- function(final_report_TYPE_IDNO) {
  # Check if Format_Read_bp column is present
  if (!"Format_Read_bp" %in% colnames(final_report_TYPE_IDNO)) {
    message("Format_Read_bp absent in the dataset. Skipping histogram creation.")
    return(NULL)  # Skip processing if Format_Read_bp does not exist
  }
  
  # Filter out entries without Format_Read_bp
  filtered_data <- final_report_TYPE_IDNO[!is.na(final_report_TYPE_IDNO$Format_Read_bp), ]
  
  if (nrow(filtered_data) == 0) {
    message("No valid entries with Format_Read_bp found. Skipping histogram creation.")
    return(NULL)
  }
  
  TYPE_IDNO_avg_read_length <- ggplot(filtered_data, 
                                      aes(x = Avg_Raw_Read_bp, fill = Format_Read_bp)) +
    geom_histogram() +
    scale_fill_manual(name = "Format_Read_bp",
                      labels = c("fmt_100", "fmt_160", "fmt_200", "fmt_250", "fmt_300"), 
                      values= c("fmt_100" = "blue", 
                                "fmt_160" = "green", 
                                "fmt_200" = "yellow", 
                                "fmt_250" = "red", 
                                "fmt_300" = "purple")) +
    
    xlim(0, 300) +
    
    scale_y_continuous(limits = c(0, 20), expand=c(20,0)) +
    facet_grid(IDNO ~ TYPE)
  
  return(TYPE_IDNO_avg_read_length)
}

#make conditional statements for graphs
cat("\nCreating Histogram Graphics:\n")
TYPE_Keep <- c("RUNDATE", "LIMSID")
if (TYPE %in% TYPE_Keep) {
  #refined to shorten code
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "avg_raw_read_length_graphics.png")), height = 5, width=12, units="in", res=200)
  TYPE_IDNO_avg_read_length_graphics <- Histogram_maker(TYPE_IDNO_final_report2)
  TYPE_IDNO_avg_read_length_graphics
  print(TYPE_IDNO_avg_read_length_graphics)
  dev.off()
} else {
  print("Please enter a valid TYPE/IDNO option.")
}

#XIII. Get Barplot for Outliers table for Avg Raw Read
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for Avg Raw Read:\n")
outlier_counts_arr <- table(TYPE_IDNO_Outliers_table0$Avg_Raw_Read_bp_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Raw_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_arr) == 0) {
  print("Skipping. The Input is empty")
} else {
  cat("\nCreating Bar Plot Graphics for Outliers Table for Avg Raw Read:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "Avg_Raw_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_avg_raw_read <- barplot(unlist(outlier_counts_arr), main=paste0("Outlier Distribution of Avg_Raw_Read"), xlim = c(0, 100), 
                                        xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_arr))),  col = c('red', 'yellow', 'green'))
  print(outlier_distr_avg_raw_read)
  dev.off()
}

#trimmed read
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for Avg Trim Read:\n")
outlier_counts_atr <- table(TYPE_IDNO_Outliers_table0$Avg_Trimmed_Read_bp_Outlier_type)
if (length(outlier_counts_atr) == 0) {
  print("Skipping. The Input is empty")
} else {
  #png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Trimmed_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  cat("\nCreating Bar Plot Graphics for Outliers Table for Avg Trim Read:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "Avg_Raw_Read_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_trim_read <- barplot(unlist(outlier_counts_atr), main=paste0("Outlier Distribution of Avg_Trimmed_Read"),
                                     xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_atr))), col = c('red', 'yellow', 'green'))
  print(outlier_distr_trim_read)
  dev.off()
}

#Avg trim cov
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for Avg Trim Coverage:\n")
outlier_counts_atc <- table(TYPE_IDNO_Outliers_table0$Avg_Trim_Cov_Outlier_type)
if (length(outlier_counts_atc) == 0) {
  print("Skipping. The Input is empty")
} else {
  #png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "Avg_Trim_Cov_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  cat("\nCreating Bar Plot Graphics for Outliers Table for Avg Trim Coverage:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "Avg_Trim_Cov_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_avg_trim_cov <- barplot(unlist(outlier_counts_atc), main=paste0("Outlier Distribution of Avg Trim Cov"),
                                        xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_atc))), col = c('red', 'yellow', 'green'))
  print(outlier_distr_avg_trim_cov)
  dev.off()
}

#S1 Input Reads
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S1 Input Reads:\n")
outlier_counts_S1IR <- table(TYPE_IDNO_Outliers_table0$S1_Input_reads_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S1_Input_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S1IR) == 0) {
  print("Skipping. The Input is empty")
} else {
  cat("\nCreating Bar Plot Graphics for Outliers Table for S1 Input Reads:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "S1_Input_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_S1_Input_reads <- barplot(unlist(outlier_counts_S1IR), main=paste0("Outlier Distribution of S1_Input_reads"),
                                          xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S1IR))), col = c('red', 'yellow', 'green'))
  print(outlier_distr_S1_Input_reads)
  dev.off()
}

#S1_Contaminant_reads
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S1 Contaminant Reads:\n")
outlier_counts_S1CR <- table(TYPE_IDNO_Outliers_table0$S1_Contaminant_reads_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S1_Contaminant_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S1CR) == 0) {
  print("Skipping. The Input is empty")
} else {
  cat("\nCreating Bar Plot Graphics for Outliers Table for S1 Contaminant Reads:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "S1_Contaminant_reads_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_S1_Contaminant_reads <- barplot(unlist(outlier_counts_S1CR), main=paste0("Outlier Distribution of S1_Contaminant_reads"),
                                                xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S1CR))), col = c('red', 'yellow', 'green'))
  print(outlier_distr_S1_Contaminant_reads)
  dev.off()
}

#S2_Read_Pairs_Written
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S2 Read Pairs Written:\n")
outlier_counts_S2RPW <- table(TYPE_IDNO_Outliers_table0$S2_Read_Pairs_Written_Outlier_type)
#png(file.path(outdir, paste0("200EDA_All_", qc, "_", platform, "_", genus, "_", date, "_", "S2RPW_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
if (length(outlier_counts_S2RPW) == 0) {
  print("Skipping. The Input is empty")
} else {
  cat("\nCreating Bar Plot Graphics for Outliers Table for S2 Read Pairs Written:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "S2RPW_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_S2_Read_Pairs_Written <- barplot(unlist(outlier_counts_S2RPW), main=paste0("Outlier Distribution of S2_Read_Pairs_Written"),
                                                 xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S2RPW))), col = c('red', 'yellow', 'green'))
  print(outlier_distr_S2_Read_Pairs_Written)
  dev.off()
}

#S2_Total_Read_Pairs_Processed
cat("\nTesting Bar Plot Variables for Outliers Table Graphics for S2 Total Read Pairs Processed:\n")
outlier_counts_S2TRPP <- table(TYPE_IDNO_Outliers_table0$S2_Total_Read_Pairs_Processed_Outlier_type)
if (length(outlier_counts_S2TRPP) == 0) {
  print("Skipping. The Input is empty")
} else {
  cat("\nCreating Bar Plot Graphics for Outliers Table for S2 Total Read Pairs Processed:\n")
  bitmap(file.path(outdir, paste0("200EDA_Sel_", qc, "_", TYPE, "_", IDNO, "_", date, "_", "S2TRPP_outlier_distr_graphics.png")), height = 5, width=12, units="in", res=200)
  outlier_distr_S2_Total_Read_Pairs_Processed <- barplot(unlist(outlier_counts_S2TRPP), main=paste0("Outlier Distribution of S2_Total_Read_Pairs_Processed"), 
                                                         xlim = c(0, 100),
                                                         xlab="Outlier Type", ylim=c(0,1.1*max(unlist(outlier_counts_S2TRPP))), col = c('red', 'yellow', 'green'))
  print(outlier_distr_S2_Total_Read_Pairs_Processed)
  dev.off()
}


#XIV. Get Session info
session.info <- list(sessionInfo = sessionInfo(), options(), RNGkind = RNGkind(), Sys.info = Sys.info(), Date = date())





