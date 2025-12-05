"""
This script is designed to take two input:
1. a fasta file
2. a file with rows listing sequence IDs
and will return a subset of the fasta file that
contains the sequences listed in item (2)

Author: Christopher Powers
Institution: NOAA PEMAD PBB
"""

import re
import sys
import argparse

parser = argparse.ArgumentParser(prog="Sequence Subsetter",
                                 description="Subsets a fasta file based on sequences of interest")
parser.add_argument('--fasta', '-f')
parser.add_argument('--subset', '-s')
parser.add_argument('--out', '-o')
args = parser.parse_args()

subset = []
with open(args.subset, 'r') as infile:
    for line in infile:
        line = line.rstrip()
        if line.startswith(">"):
            subset.append(line[1:])
        else:
            subset.append(line)

seq = ''
key = ''
seqdict = {}
with open(args.fasta, 'r') as infile:
    for line in infile:
       line = line.rstrip()
       if line.startswith(">"):
           if key != '':
               if  key in subset:
                   seqdict[key] = seq
               seq = ''
           key = line[1:]
       else:
           seq += line
    seqdict[key] = seq

with open(args.out, 'w') as outfile:
    for item in seqdict:
        if item in subset:
            outfile.write(">{}\n{}\n".format(item, seqdict[item]))
