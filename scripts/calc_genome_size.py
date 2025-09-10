#!python
import pandas as pd
from pybedtools.helpers import chromsizes
genome_file = chromsizes(snakemake.params.genome_name)
df = pd.DataFrame.from_dict(genome_file, orient='index')
genome_size = df[1].sum()
with open("genome_size.txt", "w") as genome_out:
    genome_out.write(str(genome_size))
    genome_out.close()