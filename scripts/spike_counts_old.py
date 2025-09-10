import os
import sys
from subprocess import check_output
import csv

#this is by itself because samtools wont load with pandas on the cluster

spike_strings = []
spikecount = []


#if a spike in was set in the config file retrieve the count for each sample and add it to spikecount, else spike_ins is empty. 
#Order is set by the order of the sample names in the config file
if (snakemake.input):
    for spike in snakemake.input.spike_ins:
        spike_strings.append(f"samtools view -c -@ {snakemake.threads} {spike}")

    for command in spike_strings:
        spikecount.append( [ (int(check_output(command, shell = True)))/2 ] )

#write either the counts, or an empty csv
with open(snakemake.output[0], 'w', newline= '') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerows(spikecount)
