#AMR_summarizer.R
#AMR Collection:
#I. Set up Directories and libraries

library(tidyverse)
library(data.table)
library(ggplot2)

basedir0 <- "/path/to/working/directory/"
AMR_res0 <- list.files(basedir0, recursive=TRUE, full.names=TRUE, pattern="sum_res_\\d{8}\\.amr.tsv")

#to deal with any missing col names
AMR_col <- c("Readid", "resistance-mut", "count-mut", "count-wt", "freq-mut", "message")

#to clean-up/standardize the columns
AMR_col_clean <- function(AMR_colnames) {
  AMR_colnames <- gsub("\\.", "-", AMR_colnames)
  AMR_colnames <- gsub("_", "-", AMR_colnames)
  return(AMR_colnames)
}


#II. Import the AMR Data.
AMR_list <- lapply(AMR_res0, function(amr) {
  #check if first line matches the column headers
  amr_check <- read.delim(amr, nrows = 1, header = FALSE, stringsAsFactors = FALSE) #read w/o headers
  
  #If the amr_check matches the expected number of cols.
  if (all(amr_check[1, ] == AMR_col)) {
    data <- read.delim(amr, header = TRUE, stringsAsFactors = FALSE)
    colnames(data) <- AMR_col_clean(colnames(data)) #standardize col names
  } else {
    #amr lacks headers
    data <- read.delim(amr, header = FALSE, stringsAsFactors = FALSE) #read w/ headers
    colnames(data) <- AMR_col #assign header names
  }
  
  return(data)
})

#concatenate the data
AMR_res1 <- bind_rows(AMR_list)
AMR_res1
