# This script runs the dada2 classification method on a set
# of DNA sequences passed as a fasta file in the file: 
# tax_sequences_chris.fasta
#
# Author: Christopher Powers
# Institution: NOAA NEFSC PEMAB PBB


#############################
# Install dependencies
#############################

if (!requireNamespace("dada2")){
    if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
    BiocManager::install("dada2", version = "3.11")
}
library("dada2")

if(!requireNamespace("seqinr")){
  install.packages("seqinr", repos='http://cran.us.r-project.org')
}
library(seqinr)

if(!requireNamespace("data.table")){
  install.packages("data.table", repos='http://cran.us.r-project.org')
}
library(data.table)

if(!requireNamespace("argparse")){
  install.packages("argparse", repos='http://cran.us.r-project.org')
}
library(argparse)

#############################
# Define the inputs
#############################

parser <- ArgumentParser()
parser$add_argument("-d", "--database", type="character", help="Input the path to the dada2 database")
args <- parser$parse_args()

##############################
# Define a function for fasta reading
##############################

read_fasta <- function(file_path) {
  # Read the FASTA file
  fasta_data <- read.fasta(file_path)
  
  # Extract only the sequences and remove comma separation
  sequences <- lapply(fasta_data, function(x) gsub(", ", "", toString(x)))

  # Create a named vector of sequences
  #names(sequences) <- paste0("Seq_", 1:length(sequences))
  
  return(sequences)
}


##############################
# Do the assignment
##############################

# Read the FASTA file
sequences <- read_fasta("tax_sequences_chris.fasta")
seqs = as.character(sequences)
names = names(sequences)
print(names)

# Assign taxonomy
taxa <- assignTaxonomy(seqs, args$database, multithread=FALSE, tryRC=TRUE)

if (!requireNamespace("xfun")){
    install.packages("xfun")
}
#library(xfun)

#names = apply(as.data.frame(seqs), c(1,2),encode_dna_hash)

# Convert the taxa object to a data.table
taxa_dt <- as.data.table(taxa)

# Set the row names to seq_1, seq_2, etc.
rownames(taxa_dt) <- paste0("seq_", 1:nrow(taxa_dt))

tableout = cbind(names, taxa_dt)
print(tableout)
# Export the data table
write.table(tableout, "02_taxonomic_assignment/dada2/taxonomy_assignments.tsv", quote=F, sep="\t")
