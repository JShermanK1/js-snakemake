import os
import sys
from subprocess import check_output
import csv
import re

#this is by itself because samtools wont load with pandas on the cluster

counts = {}
spikecount = []


#if a spike in was set in the config file retrieve the count for each sample and add it to spikecount, else spike_ins is empty. 
#Order is set by the order of the sample names in the config file
with open(f"{snakemake.config['savedir']}/align_counts.txt") as f:
    for line in f:
        s = line.split(":")
        alignment = re.sub(r"logs/(.+?)_align.+", r"\1", s[0])
        if alignment not in counts.keys():
            counts[alignment] = int(s[2])
        else:
            counts[alignment] += int(s[2])

print(counts)

for library in snakemake.config["samples"]:
    if snakemake.config['spikeins']['name']:
        lib_size = float(counts[f"{library}_{snakemake.config['spikeins']['name']}_spike"])
    else:
        lib_size = float(counts[f"{library}_bowtie"])
    spikecount.append( [ lib_size ] ) 

print(spikecount)
#write either the counts, or an empty csv
with open(snakemake.output[0], 'w', newline= '') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerows(spikecount)
