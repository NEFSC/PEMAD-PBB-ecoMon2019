import re
import sys
import argparse


parser = argparse.ArgumentParser(prog="Sequence Subsetter")
parser.add_argument('--tree', '-f')
parser.add_argument('--relate', '-s')
parser.add_argument('--out', '-o')
args = parser.parse_args()

relate={}
with open(args.relate, "r") as infile:
    for line in infile:
        line = line.rstrip()
        listall = re.split("\t", line)
        relate[listall[0]] = listall[1]

with open(args.out, "w") as outfile:
    with open(args.tree, "r") as infile:
        for line in infile:
            for i in relate:
                line = line.replace(i, relate[i])
            outfile.write(line)
