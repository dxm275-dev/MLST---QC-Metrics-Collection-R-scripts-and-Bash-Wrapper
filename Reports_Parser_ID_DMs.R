#########################################
#Reports_Parser_IDs.R
#Version 1.0
#Rcode to collect QC metrics from Selected Reports Files
#Author: Diego Morales
#First Draft Date: Jan 14, 2022
#Reviewer:
#########################################

#I. Load libraries and Set Up Directories and options
#!/bin/env Rscript
#install libraries, run once
#.libPaths("/Path/to/GWA/user/R/x86_64-pc-linux-gnu-library/4.0")
.libPaths("/Path/to/GWA/user/R/x86_64-pc-linux-gnu-library/4.4")

#use this library for public use
#.libPaths("/Path/to/GWA/group/R/x86_64-pc-linux-gnu-library/4.0")
#.libPaths("/Path/to/GWA/group/R/x86_64-pc-linux-gnu-library/4.0")

#install.packages("execvp", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("data.table", dependencies = TRUE, repos = "http://R-Forge.R-project.org")

##I used the data.table repo below
#install.packages("data.table", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("DBI", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("assertthat", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("tidyverse", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("janitor", repos = "https://cran.r-project.org/")
#install.packages("optparse", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("logr", dependencies = TRUE, repos = "https://cran.r-project.org/")
#install.packages("readtext")


#un-hardcoded input and output directories
# args <- commandArgs(trailingOnly=TRUE)
# print(args)
# indir <- file.path(args[2])
# outdir <- file.path(args[3])


library.path <- .libPaths()
#library("data.table", lib.loc = library.path)

library(data.table)
library(rlang)
library(tidyverse)
library(janitor)
library(optparse)
library(logr)
library(tidyverse)
#library(readtext)

#optparse script to make options to handle bash arguments
option_list = list(
  make_option("--input", type="character", default=FALSE, 
              help="input file directory"),
  make_option("--output", type="character", default=FALSE, 
              help="output file directory"),
  make_option("--TYPE", type="character", default=FALSE, 
              help="Type of run: LIMSID or RUNDATE"),
  make_option("--IDNO", type="character", default=FALSE, 
              help="Identity Number"),
  make_option("--force", type="character", default=FALSE, 
              help="give a unique folder with IDNO tag")
); 

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser)

#if (is.null(opt$input)){
#  print_help(opt_parser)
#  stop("Missing input directory (Input dir).n", call.=FALSE)
#}

#if (is.null(opt$output)){
#  print_help(opt_parser)
#  stop("Missing output directory (Output dir).n", call.=FALSE)
#}

#if (opt$TYPE != "LIMSID" && opt$TYPE != "RUNDATE"){
#  print_help(opt_parser)
#  stop("Not a valid TYPE, use LIMSID or RUNDATE.n", call.=FALSE)
#}

#if (opt$TYPE == "RUNDATE" && str_length(opt$IDNO) != 8 ){
#  print_help(opt_parser)
#  stop("Not a valid Identity number.n", call.=FALSE)
#}


#if (opt$TYPE != "RUNDATE" && str_length(opt$IDNO) == 8 && opt$IDNO != grepl('^[^0-9]+$', opt$IDNO)){
#  print_help(opt_parser)
#  stop("Not a valid Identity number.n", call.=FALSE)
#}

#if (opt$TYPE == "LIMSID" && str_length(opt$IDNO) != 7 ){
#  print_help(opt_parser)
#  stop("Not a valid Identity number.n", call.=FALSE)
#}

#if (opt$TYPE == "LIMSID" && str_length(opt$IDNO) == 7 && opt$IDNO != grepl('^[^A-Z]+$', substr(opt$IDNO, 1, 3)) || opt$IDNO != grepl('^[^0-9]+$', substr(opt$IDNO, 4, 7))){
#  print_help(opt_parser)
#  stop("Not a valid Identity number.n", call.=FALSE)
#}


#if (opt$TYPE != "LIMSID" && str_length(opt$IDNO) != 7 && opt$IDNO != grepl('^[^A-Z]{3}[0-9]{4}+$', opt$IDNO)){
#if (opt$TYPE != "LIMSID" && str_length(opt$IDNO) == 7 && TRUE != grepl('^[^A-Z]+$', substr(opt$IDNO, 1, 3)) && TRUE != grepl('^[^0-9]+$', substr(opt$IDNO, 4, 7))){
#if (opt$TYPE != "LIMSID" && str_length(opt$IDNO) != 7 && TRUE == intersect(grepl('^[A-Z]+$', substr(IDNO, 1, 3)), grepl('^[0-9]+$', substr(IDNO, 4, 7)))){
#      print_help(opt_parser)
#  stop("Not a valid Identity number.n", call.=FALSE)
#}


#breakpoint to test package loading
# test <- function() {
#   print("This is printed")
#   stop()
#   print("this is not printed")
# }
# test()

#hints: check R version module, you can change upload version with module load R/<version #>
#hint: if missing dependency, install dependency before main package
#install.packages format: install.packages("data.table", dependencies = TRUE, repos = "http://R-Forge.R-project.org")

#hardcoded input and output directories

##Hiseq Bord
#indir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Bordetella/HiSeq"
#outdir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Bordetella/HiSeq/Results"

##Miseq Bord
#indir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Bordetella/MiSeq_20210614"
#outdir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Bordetella/MiSeq_20210614/Results"

##HiSeq Coryne
#indir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Corynebacterium/HiSeq"
#outdir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Corynebacterium/HiSeq/Results"

##Miseq Coryne
#indir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Corynebacterium/MiSeq"
#outdir <- "/scicomp/home-pure/rtf4/PDL_trim/test.diego/03.TrimmingReports/Corynebacterium/MiSeq/Results"


#II. Connect the bash arguments with R script

indir <- file.path(opt$input)
outdir <- file.path(opt$output)
TYPE <- opt$TYPE
IDNO <- opt$IDNO
force <- opt$force
date <- format(Sys.Date(), "%Y%m%d")

#for force option
#print(paste0(outdir,"/",IDNO))
outdir_force <- paste0(outdir,"/",IDNO)

#Development Stage: DEV, or Validated: VAL, change to VAL upon final version
qc <- "DEV"

#set up log file
if (force == FALSE) {
  #log directory if force option not used
  logpath <- file.path(outdir, paste0('100QC_',qc,'_',TYPE,'_',IDNO,'.log'))
  lf <- log_open(logpath)
  log_print(paste0("Log file for ", TYPE, " ", IDNO, " on ", date))
} else {
  #log directory if force option used
  logpath <- file.path(outdir_force, paste0('100QC_',qc,'_',TYPE,'_',IDNO,'.log'))
  lf <- log_open(logpath)
  log_print(paste0("Log file for ", TYPE, " ", IDNO, " on ", date))
}


#Read in the report for single file to test
#reports0 <- readLines(file.path(indir, "K612_20210614_S21_L001-trim.out"))
#reports0


#III. Make a function to parse through the report(s)
#start with 2 pieces of info to extract, then add others as necessary
#start with: average read length, coverage

Reports_parser <- function(reports0) {
  
#for modifications, test 1
#  reports0 <- readLines(file.path(reports_dir, "PC1623_20220912_S24_L001-trim.out"))
  
  trim_name0 <- grep("File", reports0, value = TRUE)
  trim_name1 <- lapply(str_split(trim_name0, "/"), tail, n=1)
  
  #update to compensate for Lack of L00 component
  if (str_detect(trim_name1, "_L00") == FALSE) {
    trim_name2 <- str_split(trim_name1, "_")[[1]][1:3]
    trim_name3 <- as.character(paste0(trim_name2[1], "_", trim_name2[2], "_", trim_name2[3]))
  } else { 
    trim_name2 <- str_split(trim_name1, "_")[[1]][1:4]
    trim_name3 <- as.character(paste0(trim_name2[1], "_", trim_name2[2], "_", trim_name2[3], "_", trim_name2[4]))
    
  }
  
  #trim_name2 <- str_split(trim_name1, "_")[[1]][1:4]
  #trim_name3 <- as.character(paste0(trim_name2[1], "_", trim_name2[2], "_", trim_name2[3], "_", trim_name2[4]))
  
  TYPE
  TYPE_name0 <- as.character(TYPE)
  TYPE_name0

  IDNO
  IDNO_name0 <- as.character(str_match(str_split(trim_name3, "_"), IDNO))
  IDNO_name0

  #Use this section if the entries don't have MASH
  # my_genus <- c("Bordetella", "Corynebacterium")
  # trim_name_genus0 <- as.character(str_match(str_split(trim_name0, "/"), my_genus))
  # trim_name_genus1 <- trim_name_genus0[!is.na(trim_name_genus0)]

  #With MASH Prediction:
  #Only works with files that have been trimmed with
  #updated Illumina.trim-pdl.sh made on 05/20/2022
  
  MASH_ID0 <- grep("Predicted", reports0, value = TRUE)
  
  if(length(MASH_ID0) != 0) {
    
    MASH_ID1 <- lapply(str_split(MASH_ID0, ":"), tail, n=1)
    MASH_ID2 <- str_split(MASH_ID1, "_")[[1]][1:2]
    MASH_ID3 <- as.character(paste0(MASH_ID2[1], "_", MASH_ID2[2]))
    MASH_ID4 <- trimws(MASH_ID3[!is.na(MASH_ID3)], "both")
    
  } else {
    
    MASH_ID4 <- NA
  }
  
  #Platforms
  my_platform <-c("HiSeq", "MiSeq", "NovaSeq", "NextSeq")
  trim_name_plaform0 <- as.character(str_match(str_split(trim_name0, "/"), my_platform))
  trim_name_plaform1 <- trim_name_plaform0[!is.na(trim_name_plaform0)]

  ###For genus entries
  # trim_names_col <- c("ReadID", "TYPE", "IDNO", "Platform", "Genus")
  # trim_names_entries <- c(trim_name3, TYPE_name0, IDNO_name0, trim_name_plaform1, trim_name_genus1)

  ###For MASH entries
  trim_names_col <- c("ReadID", "TYPE", "IDNO", "Platform", "MASH_Predicted_Species")
  trim_names_entries <- c(trim_name3, TYPE_name0, IDNO_name0, trim_name_plaform1, MASH_ID4)


  trim_names_final0 <- as.data.frame(t(matrix(c(trim_names_col, trim_names_entries), nrow = 5, ncol = 2))) #%>%
  #row_to_names(1)

  names(trim_names_final0) <- trim_names_final0 %>% slice(1) %>% unlist()
  trim_names_final <- trim_names_final0 %>% slice(-1)


  #get average read lengths (raw and trimmed)
  ac_match <- c("Average Read Length", "Format:", "Raw:", "Trimmed:")
  avg_cov <- tail(unique(grep(paste(ac_match, collapse = "|"),
                              reports0, value = TRUE)), n = 4)

  avg_cov1 <- as.data.frame(matrix(avg_cov, ncol = 4, nrow = 1)) %>%
    separate(V2, into = c("Std_trim_stat", "Format_Read_bp"), sep = ": | ") %>%
    separate(V3, into = c("Pre_trim_stat", "Avg_Raw_Read_bp"), sep = ": | ") %>%
    separate(V4, into = c("Post_trim_stat", "Avg_Trimmed_Read_bp"), sep = ": | ") %>%
    select(-c(V1)) %>%
    mutate(
      ReadID = trim_names_final$ReadID
    ) %>%
    select(ReadID, contains("bp"))

  str(avg_cov1)
  avg_cov1$Format_Read_bp <- (as.numeric(avg_cov1$Format_Read_bp))
  avg_cov1$Avg_Raw_Read_bp <- (as.numeric(avg_cov1$Avg_Raw_Read_bp))
  avg_cov1$Avg_Trimmed_Read_bp <- as.numeric(avg_cov1$Avg_Trimmed_Read_bp)

  #Get Estimated Average Coverage

  eac0 = as.data.frame(grep("Trimmed cov", reports0, value = TRUE))

  names(eac0) <- c("V1")
  eac1 <- eac0 %>%
    separate(V1, into = c("foo1", "Avg_Trim_Cov", "Genome_Size_Mb") , sep = ": | x" ) %>%
    select(-c("foo1"))%>%
    mutate(
      ReadID = trim_names_final$ReadID
    ) %>%
    select(ReadID, everything())

  eac1$Genome_Size_Mb <- as.numeric(gsub("\\(|\\)|[A-Za-z]", "", eac1$Genome_Size_Mb))
  eac1$Avg_Trim_Cov <- as.numeric(eac1$Avg_Trim_Cov)


  #get summary statistics of first stage of trimming (summary stats. trimmed)
  ss_trim0 <- c("Input:", "Contaminants:", "Total Removed:", "Result:")
  ss_trim1 <- as.data.frame(grep(paste(ss_trim0, collapse = "|"), reports0, value=TRUE))
  names(ss_trim1) <- c("V1")

  ss_trim2 <- as.data.frame(ss_trim1) %>%
    separate(V1, into = c("ss_names", "ss_numbers"), sep = ":") %>%
    separate(ss_numbers, into=c("foo1", "n_reads", "n_bases", "foo2"), sep = "\t | \t") %>%
    separate(n_reads, into=c("n_reads", "foo3", "foo4"), sep = " ") %>%
    separate(n_bases, into=c("n_bases", "foo5", "foo6"), sep = " ") %>%
    select(-c(contains("foo"), "n_bases")) %>%   #change if we want base again
    t() #

  ss_trim2 <- as.data.frame(ss_trim2)
  names(ss_trim2) <- ss_trim2 %>% slice(1) %>% unlist()

  ss_trim3 <- as.data.frame(ss_trim2) %>%
    slice(-1) %>%
    mutate(
      ReadID = trim_names_final$ReadID
    ) %>%
    select(ReadID, everything()) %>%
    rename(
      S1_Input_reads = "Input",
      S1_Contaminant_reads = "Contaminants",
      S1_Total_reads_removed = "Total Removed",
      S1_Result_reads = "Result"
    )
  
  ##get taxon and contamination info
  
  ctm_match_test0 <- grep("Taxon", reports0, value = TRUE)

  if(length(ctm_match_test0) != 0) {

    ctm_match <- c("Kraken top genus", "Taxon concordance", "Contamination")
    ctm_matches0 <- unique(grep(paste(ctm_match,collapse="|"),
                                reports0, value=TRUE))
    ctm_matches0

    ctm_matches1 <- as.data.frame(matrix(ctm_matches0, ncol = 3, nrow = 1)) %>%
      separate(V1, into =c("Ktg_dummy","Kraken_top_genus"), sep = ":") %>%
      separate(V2, into = c("TxC_dummy", "Taxon_concordance0"), sep = ":") %>%
      separate(V3, into = c("res_dummy", "Contamination_greater_1prct"), sep = ":") %>%
      select(-contains('dummy')) %>%
      separate(Taxon_concordance0, into = c("Taxon_concordance", "Discordance_type"), sep = "\\(") %>%
      select(-contains('Discordance')) %>%
      mutate(
        #Discordance_type = str_replace_all(Discordance_type, "\\)", ""),
        ReadID = trim_names_final$ReadID
      ) %>%
      #select(ReadID, Taxon_concordance, Discordance_type, Contamination_greater_1prct)
      select(ReadID, Kraken_top_genus, Taxon_concordance, Contamination_greater_1prct)

    ctm_matches1$ReadID <- trimws(ctm_matches1$ReadID)
    ctm_matches1$Kraken_top_genus <- trimws(ctm_matches1$Kraken_top_genus)
    ctm_matches1$Taxon_concordance <- trimws(ctm_matches1$Taxon_concordance)
    ctm_matches1$Contamination_greater_1prct <- trimws(ctm_matches1$Contamination_greater_1prct)

    ctm_matches1

  } else {

    ctm_matches1 <- data.frame(
      ReadID  = trim_names_final$ReadID,
      Kraken_top_genus = NA,
      Taxon_concordance = NA,
      Contamination_greater_1prct = NA
      
    )
  }
  

  ##get summary statistics of second stage of trimming (total reads)

  ss_trim_s2 <- c("Total read pairs processed", "Pairs written")
  tr0 <- as.data.frame(table(grep(paste0(ss_trim_s2, collapse = "|"), reports0, value = TRUE)
                             , dnn = list("V1"))) %>%
    separate(V1, into = c("name1", "name2"), sep = ":") %>%
    select(c(name1, name2)) %>%
    t()

  tr1 <- as.data.frame(tr0) %>%
    rename(
      S2_Read_Pairs_Written = "V1",
      S2_Total_Read_Pairs_Processed = "V2"
    ) %>%
    filter(S2_Read_Pairs_Written != "Pairs written (passing filters)")

  tr2 <- as.data.frame(apply(tr1, 2, str_remove_all, " "))
  tr3 <- as.data.frame(apply(tr2, 1, str_replace_all, ",", ""))

  colnames(tr3) <- "V1"
  tr4 <- as.data.frame(tr3) %>%
    separate(V1, into = c("temp1", "temp2"), sep = "\\(" ) %>%
    select(-c(temp2))

  tr4$temp1 <- as.numeric(tr4$temp1)
  tr5 <- as.data.frame(tr4) %>%
    t()

  rownames(tr5) <- NULL
  tr6 <- as.data.frame(tr5) %>%
    mutate(
      ReadID = trim_names_final$ReadID
    ) %>%
    select(ReadID, everything())
  
  ####Instrument
  inst_dt_match0 <- c("File")
  inst_dt1 <- grep(inst_dt_match0, reports0, value = TRUE)
  inst_dt2 <- str_split(inst_dt1, "/")
  inst_dt3 <- as.data.frame(table(inst_dt2, dnn = list("Instrument")), responseName = "freq")
  inst_dt4 <- inst_dt3 %>%
    select(Instrument)
  inst_dt5 <- inst_dt4 %>%
    filter(grepl('Seq', Instrument))
  
  inst_dt6 <- inst_dt5 %>%
    mutate(
      ReadID = trim_names_final$ReadID
    ) %>%
    select(ReadID, contains("Instrument"))

  #join the variables into a dataframe

  report_data <- list(trim_names_final, inst_dt6, avg_cov1, eac1, ss_trim3, tr6, ctm_matches1) %>%
  #report_data <- list(trim_names_final, inst_dt6, avg_cov1, eac1, ss_trim3, tr6) %>%  
  #report_data <- list(trim_names_final, ctm_matches1) %>%
    reduce(left_join, by = "ReadID", copy = TRUE)
  
}

#IV. Execute this function for one file in the directory first
#function name: Reports_parser

##read one line into the variable for Reports parser function, to test for one report file
#indir
#reports1 <- readLines(file.path(indir, "I940_PEN8563A44_S40_L002-trim.out"))
#reports1

##execute function for single report file and display results
#test1 <- Reports_parser(reports1)
#test1

#Now test with all reports files: arf, in a list
# indir 
# outdir 
# genus 
# platform 

my_pattern <- c(IDNO, "-trim.out")
#arf0 <- list.files(indir, full.names = TRUE, pattern = IDNO) #"-trim.out"
#arf0 <- list.files(indir, full.names = TRUE, pattern = "-trim.out")
#arf0 <- intersect(list.files(indir, full.names = TRUE, pattern = IDNO), 
#                  list.files(indir, full.names = TRUE, pattern = "-trim.out"))

#test to make recursive
arf0 <- intersect(list.files(indir, full.names = T, pattern = IDNO, recursive = T), 
                      list.files(indir, full.names = T, pattern = "-trim.out",  recursive = T))

#backup_nix <- "\\.backup$"
#file_names <- list.files(pattern != backup_nix)

#arf0 <- list.files(arf00, pattern != arf00)

#recursive


#setup a list to collect results from all iterations of the function's execution
report_list <- list()
report_error_list <- list()
for (x in arf0) {
  reports_files0 <- readLines(x) 
  reports_files_test <- grep("Estimated Average Coverage", reports_files0, value = TRUE)
  command_test <- grep("command not found", reports_files0, value = TRUE)
  #Switch to the bottom script when more reports files have the Status: Complete Marker
  #reports_files_test <- grep("Status:", reports_files0, value = TRUE)
  if (length(reports_files_test) == 0 | length(command_test) != 0) {
    print(paste0("Error in file: ", x)) #file.path(indir, x)
    reports_error0 <- lapply(str_split(x, "/"), tail, n=1)
    report_error_list[[x]] <- reports_error0
  } else {
    reports_files1 <- Reports_parser(reports_files0)
    report_list[[x]] <- reports_files1
    next
  }
}


# for (x in arf0) {
#   reports_files0 <- readLines(x) 
#   reports_files1 <- Reports_parser(reports_files0)
#   report_list[[x]] <- reports_files1
# }

#collect error list
error_data <- do.call(rbind.data.frame, report_error_list) 
error_data$name <- error_data
names(error_data)= c("Error_List")
error_data1 <- error_data %>%
  select(Error_List)

#Reformat the list collection into a dataframe and do a final check on the IDNO column
final_report <- do.call(rbind.data.frame, report_list) 

if (length(final_report) != 0) {
  final_report1 <- final_report  %>% 
    select(ReadID, TYPE, IDNO,  everything()) %>%
    filter(IDNO == IDNO) %>%
    #get extra columns for Updated Data Pipeline
    mutate(
      RunID = IDNO, #, try IDNO first
      #use sapply to handle str_split across dataframe column
      S2_Reads_Fail = as.numeric(S1_Input_reads) - as.numeric(S1_Total_reads_removed) -
        (as.numeric(S2_Read_Pairs_Written * 2))
    )
} else {
    print("Error: No Entries Found.  Please Check the Reports files.")
    stop()
}



##use this to remove directory rownames
#test1 <- as.data.frame(final_report)
#row.names(test1) <- NULL

#V. write the results to a new file
#my_genus <- c("Bordetella", "Corynebacterium")
#genus0 <- as.character(str_match(str_split(indir, "/"), my_genus))
#genus0 <- as.character(str_match(str_split(arf0, "/"), my_genus))
#genus1 <- genus0[!is.na(genus0)]

#State Where Results Are Going

for (x in arf0) {
  indir_name0 <- indir
  my_genus <- c("Bordetella", "Corynebacterium")
  genus0 <- as.character(str_match(str_split(x, "/"), my_genus))
  genus1 <- genus0[!is.na(genus0)] #add genus1 if/when needed
  XSeq_name0 <- (arf0)[1]
  XSeq_name1 <- lapply(stringr::str_split(XSeq_name0, "/"), grep, pattern = "Seq", value=TRUE) #add platform1 if/when needed
  print(XSeq_name1)
  if (force == FALSE) {
    write.csv(final_report1, file=file.path(outdir, paste0('100QC_',qc,'_', "All", "_", TYPE, '_', IDNO, '.csv')), row.names = FALSE, quote=FALSE)
    write.csv(error_data1, file=file.path(outdir, paste0('100QC_Errors_',qc,'_', "All", "_", TYPE, '_', IDNO, '.csv')), row.names = FALSE, quote=FALSE)
  } else {
    write.csv(final_report1, file=file.path(outdir_force, paste0('100QC_',qc, '_', "All", '_', TYPE, '_', IDNO, '.csv')), row.names = FALSE, quote=FALSE)
    write.csv(error_data1, file=file.path(outdir_force, paste0('100QC_Errors_',qc,'_', "All", '_', TYPE, '_', IDNO, '.csv')), row.names = FALSE, quote=FALSE)
  }
}


#date <- format(Sys.Date(), "%Y%m%d")
date

#write.csv(final_report1, file=file.path(outdir, paste0('100QC_',qc,'_',TYPE, '_', IDNO,"_", genus1, '_Sel_SumStats_', date,'.csv')), row.names = FALSE, quote=FALSE)
#write.csv(error_data1, file=file.path(outdir, paste0('100QC_Errors_',qc,'_',TYPE, '_', IDNO, "_", genus1,'_Sel_SumStats_', date,'.csv')), row.names = FALSE, quote=FALSE)

#VI. R session info
session.info <- list(sessionInfo = sessionInfo(), options(), RNGkind = RNGkind(), Sys.info = Sys.info(), Date = date())
log_print(c(final_report, session.info))
log_close




