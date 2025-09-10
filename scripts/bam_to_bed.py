import sys
print(sys.executable)
import pybedtools
from pybedtools import BedTool
import pandas as pd
from pybedtools.helpers import chromsizes


keep_chroms = [
    "chr1",
    "chr2",
    "chr3",
    "chr4",
    "chr5",
    "chr6",
    "chr7",
    "chrX",
    "chr8",
    "chr9",
    "chr11",
    "chr10",
    "chr12",
    "chr13",
    "chr14",
    "chr15",
    "chr16",
    "chr17",
    "chr18",
    "chr20",
    "chr19",
    "chrY",
    "chr22",
    "chr21"
]


#use Bedtools to convert the current bam into a bed and read it into a dataframe
temp_bed = BedTool(snakemake.input[0]).bam_to_bed(bedpe=True).to_dataframe()

#filter the dataframe for only the columns that are needed and then sort them
temp_bed_stripped = temp_bed.iloc[:,[0,1,5]].sort_values(by = ['chrom', 'start', 'strand'])

#remove any entries mapped to epstiene bar virus
temp_bed_stripped = temp_bed_stripped[temp_bed_stripped["chrom"].isin(keep_chroms)]

#calculate and add a length column for each entry
temp_bed_stripped['length'] = temp_bed_stripped['strand'] - temp_bed_stripped['start']

#get the name of this sample and the location of the current working directory
file_name = snakemake.wildcards.sample
workdir = snakemake.config["savedir"]

#save the files
temp_bed_stripped.to_csv(f"{snakemake.output[0]}", sep="\t", header = False, index = False)

temp_lengths = temp_bed_stripped.groupby(by=['length'])['length'].count()

temp_lengths.to_csv(f"{snakemake.output[-1]}", sep="\t", header = [file_name], index = True, index_label='length')

subset_small = temp_bed_stripped[(temp_bed_stripped.iloc[:,3]>=20) & (temp_bed_stripped.iloc[:,3]<=140)]
subset_small.to_csv(f"{snakemake.output[1]}", sep="\t", header = False, index = False)

subset_med = temp_bed_stripped[(temp_bed_stripped.iloc[:,3]>=150) & (temp_bed_stripped.iloc[:,3]<=300)]
subset_med.to_csv(f"{snakemake.output[2]}", sep="\t", header = False, index = False)

subset_big = temp_bed_stripped[(temp_bed_stripped.iloc[:,3]>=301) & (temp_bed_stripped.iloc[:,3]<=700)]
subset_big.to_csv(f"{snakemake.output[3]}", sep="\t", header = False, index = False)