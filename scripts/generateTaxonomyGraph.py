"""
This script will generate a graph that connects 
higher level taxonomic assignments
"""

import re
import sys
from collections import defaultdict

outdict = defaultdict(lambda:defaultdict(lambda:set()))
# import curated taxonomy doc
counter = 0
with open(sys.argv[1], "r") as infile:
    for line in infile:
        line = line.strip("\n")
        listall = re.split("\t", line)
        final = listall[10]
        components = re.split(";",listall[13])
        if listall[12] == "Keep":
            for i in components:
                outdict[final][str(counter)].add(i)
            counter += 1

outlist = defaultdict(lambda:[])
# for every label in the analysis, this can be done separately
for label in outdict:
    for i in outdict[label]:
        if len(outlist[label]) == 0:
            outlist[label].append(outdict[label][i])
        else:
            temp = set()
            removetup=[]
            for tup in outlist[label]:
                count=0
                for assignment in outdict[label][i]:
                    # if label is already assigned to any of the other labels
                    if assignment in tup:
                        count += 1
                if count > 0:
                    removetup.append(tup)
                    newtup = tuple(set(tuple(tup) + tuple(outdict[label][i])))
                else:
                    newtup = tuple(outdict[label][i])
            for t in removetup:
                outlist[label].remove(t)
            outlist[label].append(newtup)
            #print(outlist)

#remove = set()
#for query in outlist:
#    for entry in outlist:
#        for subentry in outlist[entry]:
#            if query in subentry and outlist[query] != outlist[entry]:
#                #print(query, subentry)
#                outlist[entry] = outlist[entry] + outlist[query]
#                remove.add(query)
#print(remove)

#for i in remove:
#    outlist.pop(i)

# define an outfile
with open(sys.argv[2], "w") as outfile:
    for i in outlist:
        print(i)
        count=0
        for j in outlist[i]:
            name = str(i)+ str(count)
            for k in j:
                outfile.write("{}\t{}\n".format(name,k))
            count+=1
