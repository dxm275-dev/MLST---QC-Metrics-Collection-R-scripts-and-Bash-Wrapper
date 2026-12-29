#MAF_counter.R
#script to analyze MLST MAFs

#libraries
library(data.table)
library(tidyverse)
library(rlang)
library(optparse)
library(logr)

#basedir
basedir0 <- "/scicomp/home-pure/rtf4/CD_MLST_outdir/MiSeq-M03242" 

#look in each subdirectory w/ substring test_MiSeq_results_ for a directory called results_summary
#Then look for a file tagged sum_res and ending in .tsv

MLST_sumres0 <- intersect(dir(basedir0, recursive=TRUE, full.names=TRUE, pattern="sum_res_"),
                          dir(basedir0, recursive=TRUE, full.names=TRUE, pattern="\\.tsv$"))
#MLST_sumres0 <- dir(basedir0, recursive=TRUE, full.names=TRUE, pattern="sum_res_*\\.tsv$")

#make a for loop to determine which entries have which number of columns

#setup a list to collect results from all iterations of the function's execution
mlst_list <- list()
mlst_missing_list <- list()
for (x in MLST_sumres0) {
  
  mlst_files0 <- readLines(x) 
  mlst_files_test <- grep("minor_AF", mlst_files0, value = TRUE)
  if (length(mlst_files_test) != 0) {
    print(paste0("Contains minor_AF Column ", file.path(x), "\n"))
    mlst_files1 <- read_tsv(x)
    mlst_list[[x]] <-  mlst_files1
  } else {
    print(paste0("Skipping. Missing minor_AF column: ", file.path(x)))
    MLST_missing0 <- paste0("Skipping. Missing minor_AF column: ", x) 
    mlst_missing_list[[x]] <- MLST_missing0
    next
  }
}

#collect error list
error_data <- do.call(list, mlst_missing_list) 
error_data

#Reformat the minor_AF column list collection into a dataframe and do a final check on the IDNO column
MLST_sumres1 <- do.call(rbind.data.frame, mlst_list) 
MLST_sumres1


#simplify the rownames
names0 <- rownames(MLST_sumres1)

gle_fxn <- function(dir_rn){
    names1 <- str_split(dir_rn, "/")[[1]]
    names2 <- tail(names1, n=1)
      return(names2)
  }


rn_col_fin0 <- sapply(names0, gle_fxn)
rownames(MLST_sumres1) <- rn_col_fin0

#get the entries that have minor_AF
MLST_sumres2 <- MLST_sumres1 %>%
  filter(!is.na(minor_AF))

#97 entries with minor_AF filled in

#reformat the minor_AF
#Function to split sort and expand the strings
split_sort_expand <- function(x){
  #split the strings by semicolon
  parts <- str_split(x, ";")[[1]]
  #sort the parts alphabetically
  sorted_parts <- sort(parts)
  #Create a named vector w/ the parts
  named_parts <- setNames(sorted_parts, sub(":.*", "", sorted_parts))
  return(named_parts)
} 

#apply the function to the dataframe
expanded_list <- lapply(MLST_sumres2$minor_AF, split_sort_expand)

#Find all unique names for columns
all_names <- unique(unlist(lapply(expanded_list, names)))

#create an empty dataframe w/ the unique names as columns
result_df <- data.frame(matrix(ncol = length(all_names), nrow = nrow(MLST_sumres2)))
colnames(result_df) <- all_names
rownames(result_df) <- rownames(df)

#fill the dataframe with the values
for (i in 1:length(expanded_list)) {
  result_df[i, 
            names(expanded_list[[i]])] <- expanded_list[[i]]
}

#Replace NA w/ "NA."
result_df[is.na(result_df)] <- "NA."

#add the original entries as a way to keep track of the genes
result_df_fin <- data.frame(MLST_sumres2$Sample, result_df)
colnames(result_df_fin) <- paste0("minor_AF_", colnames(result_df_fin))
result_df_fin1 <- result_df_fin %>%
  rename(Sample = minor_AF_MLST_sumres2.Sample)
result_df_fin1[4, 1] <- "PC1863_20230406_S2_L001_NA"

#Print resulting dataframe
print(result_df_fin1)

#edit a troublesome entry name
MLST_sumres2[4, 1] <- "PC1863_20230406_S2_L001_NA"

#merge the two datasets and do some rearrangements
MLST_sumres3 <- left_join(MLST_sumres2, result_df_fin1, by = "Sample")
MLST_sumres4 <- MLST_sumres3 %>%
  select(-c("minor_AF")) %>%
  relocate(stringMLST_check, stringMLST_diff, .after = last_col())


MLST_sumres5 <- MLST_sumres4 %>%
  separate(minor_AF_rpoB, into = c("minor_AF_rpoB_gt", "minor_AF_rpoB_score"), sep = ":") %>%
  separate(minor_AF_dnaK, into = c("minor_AF_dnaK_gt", "minor_AF_dnaK_score"), sep = ":") %>%
  separate(minor_AF_odhA, into = c("minor_AF_odhA_gt", "minor_AF_odhA_score"), sep = ":") %>%
  separate(minor_AF_dnaE, into = c("minor_AF_dnaE_gt", "minor_AF_dnaE_score"), sep = ":") %>%
  separate(minor_AF_leuA, into = c("minor_AF_leuA_gt", "minor_AF_leuA_score"), sep = ":") %>%
  separate(minor_AF_fusA, into = c("minor_AF_fusA_gt", "minor_AF_fusA_score"), sep = ":") %>%
  separate(minor_AF_atpA, into = c("minor_AF_atpA_gt", "minor_AF_atpA_score"), sep = ":") %>%
  mutate(across(everything(), ~
                  ifelse(is.na(.), "NA", .)))

#Make useful Counts Calculations and Statistics

MLST_sumres6 <- MLST_sumres5 %>%
  #filter_at(vars(starts_with("minor_AF_")), all_vars(. !="NA.")) %>%
  summarise(
    rpoB_count = sum(minor_AF_rpoB_gt == "rpoB", na.rm = TRUE),
    atpA_count = sum(minor_AF_atpA_gt == "atpA", na.rm = TRUE),
    odhA_count = sum(minor_AF_odhA_gt == "odhA", na.rm = TRUE),
    leuA_count = sum(minor_AF_leuA_gt == "leuA", na.rm = TRUE),
    fusA_count = sum(minor_AF_fusA_gt == "fusA", na.rm = TRUE),
    dnaE_count = sum(minor_AF_dnaE_gt == "dnaE", na.rm = TRUE),
    dnaK_count = sum(minor_AF_dnaK_gt == "dnaK", na.rm = TRUE),
  )

print(MLST_sumres6)

#Results of Count
# A tibble: 1 × 7
# rpoB_count atpA_count odhA_count leuA_count fusA_count dnaE_count dnaK_count
# <int>      <int>      <int>      <int>      <int>      <int>      <int>
#   9          7         43         24         13         28         16


#Make a bar chart of MAF counts
MLST_sumres7 <- data.frame(MLST_sumres6) %>%
  pivot_longer(cols = everything(), names_to = "gene", values_to = "count")

print(MLST_sumres7)

ggplot(MLST_sumres7, aes(x = gene, y = count)) +
  geom_col(fill = "green") +
  labs(title = "Counts of MAF Across All Gene Targets",
       x = "Gene Target",
       y = "Count") +
  theme_minimal()

#Get a range of the MAFs
MLST_sumres8 <- MLST_sumres5 %>%
  mutate(across(contains("minor_AF_"), ~na_if(., "NA."))) %>%
  mutate(across(contains("minor_AF_"), ~na_if(., "NA"))) 

range_na <- function(x) {
  x <- na.omit(x)
  return(range(x))
}

MLST_sumres9 <- MLST_sumres8 %>%
  select(contains("_score")) %>%
  summarise(across(everything(), ~list(range_na(.))))


MLST_sumres9 
#Min score, Max Score
#need to filter out the 1.00s and true new alleles
#get an average of these numbers and get a value distribution plot
#summarizing statistics to focus on background
#minor_AF_rpoB_score  
#0.02, 0.25 <- (25/100 new alleles) most abundance seq. that doesn't match the purported allele call
#likely means that the correct allele has a maximum of 75%
#low level: is it a light contamination? or technical background noise? or
#a small percentage of a real mutant

#minor_AF_dnaK_score
#0.02, 1.00

#minor_AF_odhA_score
#likely contamination at 50/50
#contamination can be at any level
#figure out at which level at which we should be concerned for contamination
#0.05, 0.50 <- (50/50 new alleles)

#minor_AF_dnaE_score 
#0.03, 1.00

#minor_AF_leuA_score 
#0.02, 1.00

#minor_AF_fusA_score
#0.03, 1.00

#minor_AF_atpA_score
#0.02, 1.00  

#To see how
#filtered out all failed entries
MLST_sumres10 <- MLST_sumres8 %>%
  filter(stringMLST_check == "Pass")

MLST_sumres12 <- MLST_sumres10 %>%
  select(contains("_score")) %>%
  summarise(across(everything(), ~list(range_na(.))))

#filtered out all failed entries
MLST_sumres11 <- MLST_sumres8 %>%
  filter(stringMLST_check == "Fail")
#19 Failed entries

View(MLST_sumres10)
#Import QC Files




#define how I should interpret thresholds for 0.1 and 0.5 for the MAF counter
#are these contaminants?  technical errors?  or real mutations?
#what is the distribution of these values?
#what is the standard deviation? and other statistics info
#I'll have to do this gene by gene, go w/ a function?

MAF_stats_finder <- function(dataset0) {
    #ID all pairs of _gt and _score columns
    gt_columns <- grep("_gt$", colnames(dataset0), value = TRUE)
    score_columns <- grep("_score$", colnames(dataset0), value =TRUE)
    
    #ensure we have matching pairs:
    if (length(gt_columns) != length(score_columns)) {
      stop("The number of '_gt' does not match the number of 'score' columns.")
    }
    
    #convert the score columns to numeric
    dataset0 <- dataset0 %>%
      mutate(across(all_of(score_columns), as.numeric))
    
    #Initialize a list to store the results:
    MAF_result_list <- list()
    
    #iterate over each pair
    for (i in seq_along(gt_columns)) {
      gt_col <- gt_columns[i]
      score_col <- score_columns[i]
    #filter out the Real Bio. Variants, & summarize the data for the current pair, 
      summary_stats <- dataset0 %>%
        group_by_at(gt_col) %>%
        filter(.data[[score_col]] <= 0.50) %>%  #use 0.5 as a threshhold for Real Biological Variants
        summarize(
          min_score = min(.data[[score_col]], na.rm = TRUE),
          Q1 = quantile(.data[[score_col]], na.rm = TRUE, 0.25),
          mean = mean(.data[[score_col]], na.rm = TRUE),
          med = median(.data[[score_col]], na.rm = TRUE),
          Q3 = quantile(.data[[score_col]], na.rm = TRUE, 0.75),
          max_rev_score = max(.data[[score_col]], na.rm = TRUE),
          sd = sd(.data[[score_col]], na.rm = TRUE),
          count = n(),
          .groups = 'drop'
        ) 
      
      #add the summary_stats to results list
      MAF_result_list[[i]] <- summary_stats
      
    }
    
    return(MAF_result_list)
}

#Reformmating a list of tibbles from statistics into a single dataframe
avgs_fxn0 <- MAF_stats_finder(MLST_sumres8)

rename_columns <- function(tibble) {
  tibble %>% 
    rename_at(vars(ends_with("gt")), ~ paste0("minor_AF_gt"))
}

renamed_gt_avg_list <- lapply(avgs_fxn0, rename_columns)
gt_avg0 <- bind_rows(renamed_gt_avg_list)
gt_avg1 <- as.data.frame(gt_avg0)
gt_avg2 <- gt_avg1 %>%
  filter(!is.na(minor_AF_gt))

#print results
gt_avg2

##

#Value Distribution Plot for MAF
#Without clear mutation entries
MLST_sumres_pd0 <- MLST_sumres8 %>%
  select(contains("_gt"), contains("_score")) %>%
  pivot_longer(cols = everything(), names_to = "gene_target", values_to = "MAF_score") %>%
  drop_na(MAF_score) %>%
  filter(!grepl("gt",gene_target)) %>%
  filter(MAF_score <= 0.5) %>%
  mutate(gene_target = str_replace(gene_target, "score", "gt"))

MLST_sumres_pd1 <- MLST_sumres_pd0 %>%
  filter(MAF_score >= 0.1)

#contains only clear mutation entries
MLST_sumres_cm <- MLST_sumres8 %>%
  select(contains("_gt"), contains("_score")) %>%
  pivot_longer(cols = everything(), names_to = "gene_target", values_to = "MAF_score") %>%
  drop_na(MAF_score) %>%
  filter(!grepl("gt",gene_target)) %>%
  filter(MAF_score >= 0.51) %>%
  mutate(gene_target = str_replace(gene_target, "score", "gt"))


ggplot(MLST_sumres_pd0, aes(x = factor(gene_target), y = as.numeric(MAF_score), fill = gene_target)) +
  geom_boxplot() +
  labs(title = "Distribution of MAF scores Across C. diphthereia Gene Targets",
       x = "Gene Target",
       y = "MAF Scores") +
  theme_minimal() +
  theme(legend.position = "none") +
  geom_hline(yintercept=0.1, linetype="solid", 
             color = "black", size=0.5)


#Thresholds:
#Cd-MLST.summarize.pl has Minor allele frequency threshold (default = 0.1)
#With this threshold, 81/118 entries are considered
#We can consider entries below 0.1 as probably technical errors
#Now how to determine, Which are contamination? Which are real mutations?
#Can it be done by individual genes?

#From MLST_sumres11 as of 10:23 AM, 07/08/2024, 19 Failed entries
#For rpoB: 0.2 before Fail (Fails start at 0.22)
#For dnaK: 0.11 (Fails begin here, in PC1987_20230809_S2_L001, this one was contaminated)
#For odhA: 0.33 (Fails start here)
#For dnaE: 0.30 (Fails start here)
#For leuA: The only fails here are from 1.00, true allele differences
#For fusA: 0.29 is where fails begin for leuA
#For atpA: The only fails here are from 1.00, true allele differences


# List of Contaminated entries:
# PC2291_20240220_S15_L001: Not here
# PC2347_20240312_S8_L001: Not here 
# PC2452_20240430_S15_L001: leuA:0.11
# PC2456_20240430_S19_L001: Not here

#### Spare Parts
