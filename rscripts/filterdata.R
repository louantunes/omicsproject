#set the working directory
#setwd("~/Documents/MBBC/AOm/project") 


# Check if BiocManager is installed
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  message("Installing BiocManager...")
  install.packages("BiocManager")
} else {
  message("BiocManager is already installed.")
}

# Check if DESeq2 is installed
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  message("Installing DESeq2...")
  BiocManager::install("DESeq2", dependecies = TRUE)
} else {
  message("DESeq2 is already installed.")
}

install.packages("readxl")

# Load DESeq2
library(DESeq2)
library(readxl)
library(writexl)

message("DESeq2 loaded successfully!")

#Load meta data 
meta <- read_excel("data/raw_data/metadata.xlsx")

#Load gene count matrix
counts <- read.delim(
  "data/raw_data/gene_counts.tsv",
  check.names = FALSE
)

#Check the dimensions of each matrix
dim(meta)
dim(counts)


# Inspect metadata
head(meta)
colnames(meta)

# Inspect count matrix
head(counts)
colnames(counts)


head(meta[[1]])
head(colnames(counts)[-1])

# remove ".R.L" from the gene count column names to match the metadata
colnames(counts) <- sub("\\.R\\.L$", "", colnames(counts))

# creates an array with the names of the samples (already with the matching names with the metadata)
sample_ids <- colnames(counts)[-1]

# re order the sample ids in metada to be the same as in the data matrix (same order, ex:GP0017_1, GP0017_2... instead of GP0017_4, GP0017_2...)
# no need because it was already in the same order
#meta <- meta[match(sample_ids, meta[[1]]), , drop = FALSE]


#check if it is ordered, need to return TRUE
identical(
  colnames(counts)[-1],
  as.character(meta[[1]])
)


#drop all the samples in which 'diet order' column have LC-IF (do not start with the Intermittent fasting diet)

#show us a table with the diet order and diet values
table(meta[["diet order"]], useNA = "ifany")

table(meta[["diet"]], useNA = "ifany")

#create a condition w the values to keep
#we only want individuals that went through the intermittent fasting first and only the intermittent diet values
keep_rows <- meta[["diet order"]] != "LC-IF" & meta[["diet"]] != "LC"
keep_rows

#create a new metadata file containing only the samples we want (filtering with the keep_rows condition)
filtermeta <- meta[keep_rows, , drop = FALSE]

#save that into a file
write_xlsx(
  filtermeta,
  "data/filtered_data/filtered_metadata.xlsx"
)

#create a new data file filtering it with the metadata 
#as.character converts the metadata ids into text so we can compare wit the counts columns
filteredcounts <- counts[, c("Gene", as.character(filtermeta[[1]])), drop = FALSE]


write.table(
  filteredcounts,
  file = "data/filtered_data/filtered_gene_counts.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

#now we have all the samples we're going to work with in filteredcounts



