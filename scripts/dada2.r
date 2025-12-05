"
This code is a dada2 pipeline that is designed to
work on the Riaz primers

Authors: Christopher Powers and Yuan Liu
Institution: NOAA NEFSC PEMAD PBB
"

if (!requireNamespace("dada2")){
    if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos='http://cran.us.r-project.org')
    BiocManager::install("dada2")
}
library("dada2")

if (!requireNamespace("phyloseq")){
    if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos='http://cran.us.r-project.org')
    BiocManager::install("phyloseq")
}
library("phyloseq")

if (!requireNamespace("xfun")){
    install.packages("xfun")
}
library(xfun)

encode_dna_hash <- function(dna_sequence) {
  # Convert DNA to numerical representation
  dna_numeric <- sapply(strsplit(dna_sequence, "")[[1]], function(x) { 
    switch(x, "A"=1, "C"=2, "G"=3, "T"=4)
  })

  # Generate MD5 hash
  hash_value <- md5(paste(dna_numeric, collapse = ""))
  return(hash_value)
}

x=getwd()

path = paste(x,"/01_trimmed/", sep='')

# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_R1_"), `[`, 1)
print("Files successfully identified. running on")
print(sample.names)
#We start by visualizing the quality profiles of the forward reads:
#Skip this for now. So many samples, it will take too much time to aggregate. Use fastqc instead
#plotQualityProfile(fnFs, n=1000, aggregate=T)
#plotQualityProfile(fnRs, n=1000, aggregate=T)

#Assign the filenames for the filtered fastq.gz files.
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

if (!file.exists(paste(path, "filtered",sep=''))){
  dir.create(file.path(path, "filtered"))
}

#We'll use standard filtering parameters: maxN=0 (DADA2 requires no Ns), truncQ=2, rm.phix=TRUE and maxEE=2. The maxEE parameter sets the maximum number of "expected errors" allowed in a read, which is a better filter than simply averaging quality scores.

print("starting filtering")
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(90,90), 
                     maxN=0, maxEE=c(2,2), truncQ=10, rm.phix=TRUE,
                     compress=TRUE, multithread=FALSE)
head(out)


# Learning the error rates
errF <- learnErrors(filtFs, multithread=TRUE)  #?Why 6 samples were used for learning the error rates (Tutorial used 20)
errR <- learnErrors(filtRs, multithread=TRUE)
#plotErrors(errF, nominalQ=TRUE)
#plotErrors(errR, nominalQ=TRUE)

#We are now ready to apply the core sample inference algorithm to the filtered and trimmed sequence data.

dadaFs <- dada(filtFs, err=errF, multithread=TRUE)  #?? By default, the dada function processes each sample independently.Can try dada(..., pool=TRUE) or dada(...,pool="pseudo") later!
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)

#Merge paired reads
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])

#Construct sequence table
seqtab <- makeSequenceTable(mergers)
dim(seqtab)

# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))

#Construct sequence table
seqtab <- makeSequenceTable(mergers)
dim(seqtab)

# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))

#???remove non-target-length sequences from your sequence table: keep 135-200bp for now
seqtab2 <- seqtab[,nchar(colnames(seqtab)) %in% 90:120]
table(nchar(getSequences(seqtab2)))
dim(seqtab2)

#removing chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab2, method="per-sample", multithread=TRUE, verbose=TRUE)
table(nchar(getSequences(seqtab.nochim)))
sum(seqtab.nochim)/sum(seqtab2)  #Here chimeras make up about xx% of the merged sequence variants, but when we account for the abundances of those variants we see they account for only about 4% of the merged sequence reads.


#Track reads through the pipeline
#As a final check of our progress, we'll look at the number of reads that made it through each step in the pipeline:
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)  #!Most of reads were removed as chimeric, upstream processing may need to be revisited. In almost all cases this is caused by primer sequences with ambiguous nucleotides that were not removed prior to beginning the DADA2 pipeline

#To calculate total filtered read #:
sum(track[,6])

write.csv(track,"track.csv") #This is to further take out low-yield NextSeq libraries in Excel.

#library(phyloseq)
seqs <- colnames(seqtab.nochim)
otab <- otu_table(seqtab.nochim, taxa_are_rows=FALSE)
colnames(otab) = apply(as.data.frame(colnames(otab)), c(1,2),encode_dna_hash)
#colnames(otab) <- paste0("Seq_", seq(ncol(otab)))

names = encode_dna_hash(seqs)
#Write fastas to test file
writeFasta <- function(seqs, output) {
  
  seqsout <- mapply( function(idx, sequence) paste0(">",encode_dna_hash(sequence),"\n",sequence,"\n"),
                     seq(length(seqs)),
                     seqs)
  write(paste0(seqsout), file = output, sep = "")
  
}



# Write the fasta sequences and the OTU table
write.table(otab,  file="otutable_chris.txt")
writeFasta(seqs, "tax_sequences_chris.fasta")
