"""
Author: Christopher Powers
Institution: NOAA PEMAD PBB

This script parses a blast output, formatted as:
qseqid\tsseqid\tpident\tevalue\tlength\tqlen\tslen\tqstart\tqend\tsstart\tsend\tsseq
and drops sequences not compliant with specified percent identity and percent
cover thresholds. The output is in the following format:
qseqid\tsseqid\tpident\tevalue\tpercent cover\tsequence length
"""


import argparse
import re
from collections import defaultdict

blast_parser = argparse.ArgumentParser(description='parse out blast output')
blast_parser.add_argument('--in', dest='input_file', type=str,
                          help='enter the input file')
blast_parser.add_argument('--out', dest='output_file', type=str,
                          help='enter the output file')
blast_parser.add_argument('--pident', dest='pident_threshold', type=int,
                          help="enter the threshold for percent identity")
blast_parser.add_argument('--pcover', dest='pcover_threshold', type=int,
                          help="enter the threshold for percent cover")
blast_parser.add_argument('--covtype', dest='covtype', type=str,
                          help="query (Q) or target (T) cover")
blast_args = blast_parser.parse_args()

if blast_args.covtype=="T":
    with open(blast_args.output_file,'w+') as outfile:
        outfile.write("\t".join(["qseqid", "sseqid", "pident",
                      "evalue", "percent cover", "Sequence Length"]) + "\n")
    with open(blast_args.input_file) as infile:
        with open(blast_args.output_file,'a') as outfile:
            for line in infile:
                listall=re.split("\t",line)
                pcover=(float(listall[10])-float(listall[9])) / float(listall[6]) * 100
                if float(listall[2]) >= float(blast_args.pident_threshold) and \
                    pcover >= float(blast_args.pcover_threshold):
                    outfile.write("\t".join([str(listall[0]), str(listall[1]),
                                  str(listall[2]), str(listall[3]), str(pcover),
                                  str(listall[5])]) + "\n")
elif blast_args.covtype=="Q":
    with open(blast_args.output_file,'w+') as outfile:
        outfile.write("\t".join(["qseqid", "sseqid", "pident",
                      "evalue", "percent cover", "Sequence Length"]) + "\n")
    with open(blast_args.input_file) as infile:
        with open(blast_args.output_file,'a') as outfile:
            for line in infile:
                listall=re.split("\t",line)
                pcover=(float(listall[8])-float(listall[7])) / float(listall[5]) * 100
                if float(listall[2]) >= float(blast_args.pident_threshold) and \
                    pcover >= float(blast_args.pcover_threshold):
                    outfile.write("\t".join([str(listall[0]), str(listall[1]),
                                  str(listall[2]), str(listall[3]), str(pcover),
                                  str(listall[5])]) + "\n")

