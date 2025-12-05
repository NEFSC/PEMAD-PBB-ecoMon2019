"""
This script is designed to take the blast (100% ID) and
Qiime assignment and consolidate them into a usable format
that can be used to make an educated decision on the
taxonomic identity of amplicons

Author: Christopher Powers
Institution: NOAA PEMAD PBB
"""

import re
import sys
import argparse
from collections import defaultdict

parser = argparse.ArgumentParser(prog="Qiime Blast Assignment")
parser.add_argument('--qiime', '-q')
parser.add_argument('--blast_perfect')
parser.add_argument('--blast_imperfect')
parser.add_argument('--taxa', '-t')
parser.add_argument('--out', '-o')
parser.add_argument('--mothur')
parser.add_argument('--dada')
parser.add_argument('--kraken')
parser.add_argument('--abundance')
args = parser.parse_args()

index_dict = {}
index = 1
abund_dict = defaultdict(lambda: 0)
total = 0
with open(args.abundance, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split(" ", line)
        if len(index_dict) == 0:
            for i in listall:
                index_dict[index] = i.strip("\"")
                index += 1
        else:
            for i in index_dict:
                abund_dict[index_dict[i]] += float(listall[i])
                total += float(listall[i])
print(abund_dict)

# initialize dictionary of ASV:(taxa, confidence))
qiime_dict = {}
with open(args.qiime, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        if listall[0] != "Feature ID":
            qiime_dict[listall[0]] = (listall[1],listall[2])

kraken_dict = {}
with open(args.kraken, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        kraken_dict[listall[1]] = listall[2]

mothur_dict = {}
with open(args.mothur, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        mothur_dict[listall[0]] = listall[1]

dada_dict = {}
with open(args.dada, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        if line.startswith("names"):
            pass
        else:
            dada_dict[listall[1]] = ";".join(listall[2:])

taxa_dict = {}
with open(args.taxa, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        if listall[7] != "NA":
            taxa_dict[listall[0]] = (listall[7], "species")
        elif listall[6] != "NA":
            taxa_dict[listall[0]] = (listall[6], "genus")
        elif listall[5] != "NA":
            taxa_dict[listall[0]] = (listall[5], "family")
        elif listall[4] != "NA":
            taxa_dict[listall[0]] = (listall[4], "order")
        elif listall[3] != "NA":
            taxa_dict[listall[0]] = (listall[3], "class")
        elif listall[2] != "NA":
            taxa_dict[listall[0]] = (listall[2], "phylum")
        else:
            taxa_dict[listall[0]] = ("Eukaryota","Kingdom")

# initialize dictionary of ASV:(hit, highest_resolution_taxa, highest_resolution_taxa_level, percent ID, percent cover)
blast_dict = defaultdict(lambda:[])
with open(args.blast_perfect, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        if listall[0] != "qseqid":
            blast_dict[listall[0]].append((listall[1], taxa_dict[listall[1]][0], taxa_dict[listall[1]][1], listall[2], listall[4]))

# Initialize a dictionary tracking ASV:(hit, highest_resolution_taxa, highest_resolution_taxa_level, percent ID, percent cover, eval)
best_blast = defaultdict(lambda:["NA","NA","NA",0,0,100])
with open(args.blast_imperfect, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        if listall[0] != "qseqid":
            if float(best_blast[listall[0]][5]) > float(listall[3]):
                best_blast[listall[0]] = [listall[1], taxa_dict[listall[1]][0], taxa_dict[listall[1]][1], listall[2], listall[4], listall[3]]


with open(args.out, "w") as outfile:
    for i in qiime_dict:
        blast = blast_dict[i]
        blast_hit = []
        blast_taxa = []
        blast_taxa_level = []
        for j in blast:
            blast_hit.append(j[0])
            blast_taxa.append(j[1])
            blast_taxa_level.append(j[2])
        outfile.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(i, abund_dict[i], abund_dict[i]/total*100, ";".join(blast_hit), ";".join(blast_taxa), ";".join(blast_taxa_level), best_blast[i][0], best_blast[i][1],best_blast[i][2],best_blast[i][3],best_blast[i][4],best_blast[i][5],qiime_dict[i][0], qiime_dict[i][1], dada_dict[i], mothur_dict[i], kraken_dict[i]))
