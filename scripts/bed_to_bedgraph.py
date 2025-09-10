import os
import sys
from subprocess import check_output
import pybedtools
from pybedtools import BedTool
import pandas as pd
from pybedtools.helpers import chromsizes
from pybedtools.contrib.bigwig import bedgraph_to_bigwig
from os.path import exists


#calculate scaling factor
def get_scaling_factor(max_reads, totalreads, genome_size, spikecount):
    max_over_total = max_reads / float(totalreads)
    return ( max_over_total * (float(genome_size)) ) / ( max_over_total * (float(spikecount)) )

#read the csv made by the spike_count rule as a pandas series. If no spike in this csv will be empty.
if snakemake.params.spikeins:
    spikecount = pd.read_csv(snakemake.input.spike_ins, squeeze= True, header= None)
    print(spikecount)
else:
    spikecount = pd.DataFrame()

#get counts against the human genome. Order will match spikecount because it is set by the order of sample names in the config file.
humancount = []
for bed in snakemake.input.beds:
    humancount.append(BedTool(bed).count())

genome_name = snakemake.params.genome_name

genome_file = chromsizes(genome_name)
df = pd.DataFrame.from_dict(genome_file, orient='index')
genome_size = df[1].sum()

totalreads = []
scaling_factor = []

#if spikecount is not empty, calculate scaling factor
if not spikecount.empty:

    #sum matching spikecount and humancounts
    for i in range(len(snakemake.input.beds)):
        totalreads.append(spikecount.iloc[i] + humancount[i])

    #grab the largest read total and then calculate the scaling factor for each sample
    max_reads = float(max(totalreads))
    for i in range(len(snakemake.input.beds)):
        scaling_factor.append(get_scaling_factor(max_reads, totalreads[i], genome_size, spikecount.iloc[i]))
else:
    #if spikecount was empty the scaling factor for everything is 1
    scaling_factor = [1] * len(snakemake.input.beds)

#make bedgraphs from the input beds
for i in range(len(snakemake.output.bedgraphs)):
    BedTool(snakemake.input.beds[i]).genome_coverage(bg = True, genome = genome_name, scale = scaling_factor[i]).moveto(snakemake.output.bedgraphs[i])
    BedTool(snakemake.input.small_beds[i]).genome_coverage(bg = True, genome = genome_name, scale = scaling_factor[i]).moveto(snakemake.output.small_bgs[i])
    BedTool(snakemake.input.med_beds[i]).genome_coverage(bg = True, genome = genome_name, scale = scaling_factor[i]).moveto(snakemake.output.med_bgs[i])
    BedTool(snakemake.input.big_beds[i]).genome_coverage(bg = True, genome = genome_name, scale = scaling_factor[i]).moveto(snakemake.output.big_bgs[i])



#make bigwigs from the previous bedgraphs
for i in range(len(snakemake.output.bedgraphs)):
    bedgraph_to_bigwig(BedTool(snakemake.output.bedgraphs[i]), genome_name, snakemake.output.bigwigs[i])
    bedgraph_to_bigwig(BedTool(snakemake.output.small_bgs[i]), genome_name, snakemake.output.small_bws[i])
    bedgraph_to_bigwig(BedTool(snakemake.output.med_bgs[i]), genome_name, snakemake.output.med_bws[i])
    bedgraph_to_bigwig(BedTool(snakemake.output.big_bgs[i]), genome_name, snakemake.output.big_bws[i])