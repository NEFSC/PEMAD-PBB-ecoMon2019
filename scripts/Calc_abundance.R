otutable_chris <- read.csv("~/PEMAD-PBB-squidDiet/otutable_chris.txt", sep="")

totu = t(otutable_chris)
sums = data.frame(rowSums(totu))
total_sum = sum(sums)

assignment <- read.delim("~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/consensus_assignment_curated.tsv")

assignment$totalAbundance = sums[match(assignment$ASV, rownames(sums)),]

assignment$totalRelativeAbundance = sums[match(assignment$ASV, rownames(sums)),]/total_sum*100
write.table(assignment, "~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/consensus_assignment_curated_counts.tsv", quote=F, row.names=F, sep="\t")




assignment_curated = assignment[assignment$Action != "Drop",]
sums_curated = data.frame(sums[rownames(sums) %in% assignment_curated$ASV,])
total_sum_curated = sum(sums_curated)
assignment_curated$totalAbundance = sums[match(assignment_curated$ASV, rownames(sums)),]
assignment_curated$totalRelativeAbundance = sums[match(assignment_curated$ASV, rownames(sums)),]/total_sum_curated*100
write.table(assignment_curated, "~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/consensus_assignment_curated_counts_kept.tsv", quote=F, row.names=F, sep="\t")


library(dplyr)
assignment <- read.delim("~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/consensus_assignment_curated_counts.tsv")
totu = as.data.frame(t(otutable_chris))
totu$Assignment = assignment[match(rownames(totu), assignment$ASV),]$Final.Assignment
totu$Assignment.Level = assignment[match(rownames(totu), assignment$ASV),]$Final.Taxa.level
new_totu <- totu %>%
  select(Assignment, Assignment.Level, everything())
write.table(new_totu, "~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/Full_ASV_Assignment.tsv", quote=F, row.names=F, sep="\t")


assignment <- read.delim("~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/consensus_assignment_curated_counts_fish.tsv")
totu = as.data.frame(t(otutable_chris))
totu = totu[rownames(totu) %in% assignment$ASV,]
totu$Assignment = assignment[match(rownames(totu), assignment$ASV),]$Final.Assignment
totu$Assignment.Level = assignment[match(rownames(totu), assignment$ASV),]$Final.Taxa.level
new_totu <- totu %>%
  select(Assignment, Assignment.Level, everything())
write.table(new_totu, "~/PEMAD-PBB-squidDiet/02_taxonomic_assignment/Full_ASV_Assignment_fish.tsv", quote=F, row.names=F, sep="\t")
