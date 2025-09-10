
import glob
import re
import os
import csv

#set working directory from config file
workdir: config["savedir"]

#set final sample names and workflow type from config file
IDS = config["samples"]



#find fastq.gz files based on sample names
def get_fastq1(wildcards):
    path = config["filedir"] + f"/**/{wildcards.sample}_{wildcards.group}_R1{wildcards.number}.f*q.gz"
    #print(f"looking for files at {path}")
    globbed = sorted(glob.glob(path, recursive= True))
    for item in globbed:
        if item.find("trim") != -1:
            globbed.remove(item)
    #print(f"fastq glob: {globbed}")
    return globbed[0]
    

def get_fastq2(wildcards):
    path = config["filedir"] + f"/**/{wildcards.sample}_{wildcards.group}_R2{wildcards.number}.f*q.gz"
    globbed = sorted(glob.glob(path, recursive= True))
    for item in globbed:
        if item.find("trim") != -1:
            globbed.remove(item)
    return globbed[0]


#regex trimmed fq.gz names from fastq.gz files that exist
def get_trim1(wildcards):
    path = config["filedir"] + f"/**/{wildcards.sample}*_R1*.f*q.gz"
    #print(path)
    globbed = sorted(glob.glob(path, recursive= True))
    #print(f"trim1 glob: {globbed}")
    for item in globbed:
        if item.find("trim") != -1:
            globbed.remove(item)
    name = globbed[0]
    name = f"trim_out/{os.path.basename(name).partition('.')[0]}_val_1.fq.gz"
    #print(f"reformated trim: {name}")
    return name

def get_trim2(wildcards):
    path = config["filedir"] + f"/**/{wildcards.sample}*_R2*.f*q.gz"
    globbed = sorted(glob.glob(path, recursive= True))
    for item in globbed:
        if item.find("trim") != -1:
            globbed.remove(item)
    name = globbed[0]
    replacer = "trim_out"
    name = f"trim_out/{os.path.basename(name).partition('.')[0]}_val_2.fq.gz"
    #print(f"reformated trim: {name}")
    return name

#if the name of the spike in species is set, returns a list of the spike in sams that will be required, otherwise return empty list
def get_spike_in_ct(wildcards):
    spike_in_bams = []
    spike_in_bais = []
    if (config["spikeins"]["name"]):
        spike_in_bams = expand("spike_sort_ct/{sample}_{ext}.bam", sample= IDS, ext= config["spikeins"]["name"])
        spike_in_bais = expand("spike_sort_ct/{sample}_{ext}.bam.bai", sample= IDS, ext= config["spikeins"]["name"])
    else:
        spike_in_bams = expand("sorted_ct/{sample}.bam", sample= IDS)
        spike_in_bais = expand("sorted_ct/{sample}.bam.bai", sample= IDS)
    #print(spike_in_list)
    return {"spike_ins": spike_in_bams, "indices": spike_in_bais}

def get_spike_in_chip(wildcards):
    spike_in_bams = []
    spike_in_bais = []
    if (config["spikeins"]["name"]):
        spike_in_bams = expand("spike_sort_chip/{sample}_{ext}.bam", sample= IDS, ext= config["spikeins"]["name"])
        spike_in_bais = expand("spike_sort_chip/{sample}_{ext}.bam.bai", sample= IDS, ext= config["spikeins"]["name"])
    else:
        spike_in_bams = expand("name_sort_dedup_chip/{sample}.bam", sample= IDS)
        spike_in_bais = expand("name_sort_dedup_chip/{sample}.bam.bai", sample= IDS)
    return {"spike_ins": spike_in_bams, "indices": spike_in_bais}

#check which control the given sample belongs to
def check_control_ct(wildcards):
    #print(wildcards.sample)
    for dependency in config["control_deps"]:
        if wildcards.sample in dependency["dependents"]:
            return "norm_bed_ct/{0}.bedpe".format(dependency["top"])
        if wildcards.sample == dependency["top"]:
            return "norm_bed_ct/{0}.bedpe".format(dependency["top"])


def check_control_chip(wildcards):
    for dependency in config["control_deps"]:
        if wildcards.sample in dependency["dependents"]:
            return "norm_bed_chip/{0}.bedpe".format(dependency["top"])
        if wildcards.sample == dependency["top"]:
            return "norm_bed_chip/{0}.bedpe".format(dependency["top"])


#get the correct scale factor using the samples position in the config file
def get_scale_factor(wildcards):
    index = IDS.index(wildcards.sample)
    with open("chip_norm_values.csv") as norm_values:
        reader = csv.reader(norm_values)
        rows = list(reader)
        scale_fraction = float(rows[index][0])
        scale_percent = scale_fraction * 100
        return scale_fraction




#return correct input for rule all depending on workflow
def get_final_output(wildcards):
    if config["workflow"] == "CutNTag":
        input = []
        input += expand("bigwigs_ct/{sample}.bw", sample= IDS)
        input += expand("deduped_ct/{sample}.bam.bai", sample= IDS)
        input += expand("lib_complexity_ct/{sample}.pbc.qc", sample= IDS)
        input += expand("peak_calls_ct/{sample}", sample= IDS)
        input += expand("broad_peak_calls_ct/{sample}", sample= IDS)
        input += expand("bedpe_ct/{sample}.bedpe.gz", sample= IDS)
        input += expand("norm_bed_ct/{sample}.bedpe", sample= IDS)
    elif config["workflow"] == "RNASeq":
        input = []
        input.append("featureCount/counts.tsv")
        input.append("featureCount/counts_dup.tsv")
    elif config["workflow"] == "ChIP":
        input = []
        input += expand("bigwigs_chip/{sample}.bw", sample= IDS)
        input += expand("deduped_chip/{sample}.bam.bai", sample= IDS)
        input += expand("lib_complexity_chip/{sample}.pbc.qc", sample= IDS)
        input += expand("peak_calls_chip/{sample}", sample= IDS)
        input += expand("broad_peak_calls_chip/{sample}", sample= IDS)
        input += expand("bedpe_chip/{sample}.bedpe.gz", sample= IDS)
        input += expand("norm_bed_chip/{sample}.bedpe", sample= IDS)

    #print(input)
    return input


#make sure the logs folder exists for slurm out files
working_directory = config["savedir"]
onstart:
    shell(f"mkdir -p {working_directory}/logs")

#use the all rule to request all the final files from the workflow
rule all:
    input: 
        get_final_output
        


rule fastqc_pre_out:
    input:
        "fastq/{sample}.fastq.gz"
    output:
        directory("pre_out")
    conda:
        "envs/fastqc.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "fastqc --outdir={output} {input}"


rule trim_out:
    input:
        read1 = get_fastq1,
        read2 = get_fastq2
    output:
        temp(expand("trim_out/{sample}_{group}_R{id}{number}_val_{id}.fq.gz", id=["1", "2"], allow_missing= True)),
    wildcard_constraints:
        sample= ".+?",
        number= ".*"
    log: 
        "logs/{sample}_{group}{number}_trim_out.log"
    params:
        workpath = config["savedir"]
    conda:
        "envs/trim_galore.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=8
    shell:
        "trim_galore "
        "--fastqc "
        "-j {resources.cpus_per_task} "
        "-o {params.workpath}/trim_out "
        "--paired {input.read1} {input.read2}"
        


#C&T pipeline

rule bowtie_align_ct:
    input:
        read1 = get_trim1,
        read2 = get_trim2
    output:
        temp("sam_ct/{sample}.sam")
    log: 
        "logs/{sample}_bowtie_align.log"
    params:
        genome = config["genome"]["path"],
        buffout = workflow.basedir + "/etc/buffout"
    conda:
        "envs/bowtie.yaml"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "{params.buffout} -c '"
        "bowtie2 --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 --threads {resources.cpus_per_task} "
        "-x {params.genome} -1 {input.read1} -2 {input.read2} ' "
        "-o {output} 2> {log} "


rule spike_align_ct:
    input:
        read1 = get_trim1,
        read2 = get_trim2,
    output:
        temp(expand("sam_ct/{sample}_{ext}.sam", ext= config["spikeins"]["name"], allow_missing= True))
    log: 
        expand("logs/{sample}_{ext}_spike_align.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/bowtie.yaml"
    params:
        genome = config["spikeins"]["path"],
        buffout = workflow.basedir + "/etc/buffout"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "{params.buffout} -c '"

        "bowtie2 --dovetail "
        "--local --very-fast-local "
        "--no-unal --no-discordant --no-mixed "
        "-q "
        "--phred33 -I 10 "
        "--threads {resources.cpus_per_task} "
        "-X 700 -x {params.genome} "
        "-1 {input.read1} "
        "-2 {input.read2} > {log[0]}' "

        "-o {output} 2> {log} "

rule spike_convert_ct:
    input:
        expand("sam_ct/{sample}_{ext}.sam", ext= config["spikeins"]["name"], allow_missing= True)
    output:
       temp(expand("bam_spike_ct/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True))
    log: 
        expand("logs/{sample}_{ext}_spike_bam.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/samtools.yaml"
    params:
        genome = config["spikeins"]["path"]
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-u {input} "
        "-bo {output}"


rule spike_sort_ct:
    input:
        expand("bam_spike_ct/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True)
    output:
        expand("spike_sort_ct/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True)
    log: 
         expand("logs/{sample}_{ext}_spike_sort.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools sort -o {output} -@ {resources.cpus_per_task} {input}"

rule spike_index_ct:
    input:
        expand("spike_sort_ct/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True)
    output:
        expand("spike_sort_ct/{sample}_{ext}.bam.bai", ext= config["spikeins"]["name"], allow_missing= True)
    log: 
        expand("logs/{sample}_{ext}_spike_index.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/samtools.yaml"
    params:
        genome = config["spikeins"]["path"]
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "samtools index -@ {resources.cpus_per_task} {input}"


rule bam_convert_ct:
    input:
        "sam_ct/{sample}.sam"
    output:
        temp("bam_ct/{sample}.bam")
    log: 
        "logs/{sample}_bam_convert.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-u {input} "
        "-bo {output}"


rule sam_sort_ct:
    input:
        "bam_ct/{sample}.bam"
    output:
        "sorted_ct/{sample}.bam"
    log: 
        "logs/{sample}_sam_sort.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-q 30 "
        "-u {input} | "
        "samtools sort -o {output} -@ {resources.cpus_per_task}"


rule sam_index_ct:
    input:
        "sorted_ct/{sample}.bam"
    output:
        "sorted_ct/{sample}.bam.bai"
    log: 
        "logs/{sample}_sam_index.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools index -@ {resources.cpus_per_task} {input}"

rule remove_mito_ct:
    input:
        bam = "deduped_ct/{sample}.bam",
        bai = "deduped_ct/{sample}.bam.bai"
    output:
        kept_reads = "mito_filt/{sample}.bam",
        mito_reads = "mito_filt/{sample}_mito.bam"
    log:
      "logs/{sample}_mito_filt.log"
    conda:
      "envs/samtools.yaml"
    resources:
      account= "gdtheisenlab",
      cpus_per_task= 20
    shell:
      "samtools view "
      "-@ {resources.cpus_per_task} "
      "-e 'rname!=\"chrM\"' "
      "-U {output.mito_reads} "
      "-o {output.kept_reads} "
      "{input.bam} "

rule mito_index_ct:
    input:
        "mito_filt/{sample}.bam"
    output:
        "mito_filt/{sample}.bam.bai"
    log: 
        "logs/{sample}_sam_index.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools index -@ {resources.cpus_per_task} {input}"

#rule bam_to_bed_ct:
#    input:
#        "bam_ct/{sample}.bam"
#    output:
#        temp(expand("bed_ct/{sample}.{ext}", ext= ["bed", "small.bed", "med.bed", "big.bed"], allow_missing= True)),
#        "bed_ct/{sample}.lengths"
#    log: 
#        "logs/{sample}_bam_to_bed.log"
#    conda:
#        "envs/bedtools.yaml"
#    cpus_per_task=1
#    resources:
#        account="gdtheisenlab",
#    script:
#        "scripts/bam_to_bed.py"



rule grep_count_ct:
    input:
        unpack(get_spike_in_ct)
    output:
        "align_counts.txt"
    log: 
        "logs/grep_count.log"
    conda:
        "envs/ripgrep.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "rg -oN --vimgrep --sort path -.r'$1' -e'(\d+) [(].+[)] .+ 1' logs/* > align_counts.txt"

rule spike_count_ct:
    input:
        "align_counts.txt"
    output:
        "spikecounts_ct.csv"
    log: 
        "logs/spike_count.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    script:
        "scripts/spike_counts.py"

rule name_sort_ct:
    input:
        "mito_filt/{sample}.bam"
    output:
        temp("name_sort_ct/{sample}.bam")
    log:
        "logs/{sample}_name_sort.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-q 30 "
        "-u {input} | "
        "samtools sort -@ {resources.cpus_per_task} -n -o {output} "



rule fixmate_ct:
    input:
        "name_sort_ct/{sample}.bam"
    output:
        temp("filt_sorted_ct/{sample}.bam")
    log:
        "logs/{sample}_sam_filt.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools fixmate "
        "-@ {resources.cpus_per_task} "
        "-r "
        "{input} - | "
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-u "
        "- | samtools sort "
        "-@ {resources.cpus_per_task} "
        "-o {output}"

rule mark_dups_ct:
    input:
        "filt_sorted_ct/{sample}.bam"
    output:
        bam = temp("markduped_ct/{sample}.bam"),
        metrics = "markduped_ct/{sample}_metrics.txt"
    log:
        "logs/{sample}_picard_markdup.log"
    conda:
        "envs/picard.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell: 
        "picard MarkDuplicates "
        "INPUT={input} "
        "OUTPUT={output.bam} "
        "METRICS_FILE={output.metrics} "
        "VALIDATION_STRINGENCY=LENIENT "
        "ASSUME_SORTED=true "
        "REMOVE_DUPLICATES=false"

rule remove_dupes_ct:
    input:
        "markduped_ct/{sample}.bam"
    output:
        temp("deduped_ct/{sample}.bam")
    log:
        "logs/{sample}_dedup.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-o {output} "
        "-b {input}"
        

rule name_sort_dedup_ct:
    input:
        "deduped_ct/{sample}.bam"
    output:
        "name_sort_dedup_ct/{sample}.bam"
    log:
        "logs/{sample}_sort_dedup.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools sort "
        "-@ {resources.cpus_per_task} "
        "-n "
        "-o {output} "
        "{input}"

rule index_deduped_ct:
    input:
        "deduped_ct/{sample}.bam"
    output:
        "deduped_ct/{sample}.bam.bai"
    log:
        "logs/{sample}_dedup_index.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools index "
        "-@ {resources.cpus_per_task} "
        "{input} "
        "{output}"

rule sorted_bam_to_bed_ct:
    input:
        "name_sort_dedup_ct/{sample}.bam"
    output:
        expand("bed_ct/{sample}.{ext}", ext= ["bed", "small.bed", "med.bed", "big.bed"], allow_missing= True),
        "bed_ct/{sample}.lengths"
    log: 
        "logs/{sample}_bam_to_bed.log"
    conda:
        "envs/bedtools.yaml"
    resources:
        account="gdtheisenlab",
        mem= "50G",
        cpus_per_task=1
    script:
        "scripts/bam_to_bed.py"


sizes = ["", ".small", ".med", ".big"]
rule rust_bed_to_bedgraph_ct:
    input:
        bams = expand("mito_filt/{sample}.bam", sample= IDS),
        bais = expand("mito_filt/{sample}.bam.bai", sample= IDS),
        spike_ins = "spikecounts_ct.csv",
        genome_size = "genome_size.txt"
    output:
        #bedgraphs = temp(expand("bedgraphs_ct/{sample}.bg", sample= IDS)),
        bigwigs = expand("bigwigs_ct/{sample}.bw", sample= IDS),
        norm_csv = "chip_norm_values.csv"
    log: 
        "logs/bed_to_bedgraph_rust.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        chrom_info = workflow.basedir + "/etc/hg38_chromInfo/chromInfo.txt",
        bamtobigwig = workflow.basedir + "/etc/bamtobigwig"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=24
    shell:
        "{params.bamtobigwig} "
        "--bams {input.bams} "
        "--counts {input.spike_ins} "
        "--bigwigs {output.bigwigs} "
        "--norm {output.norm_csv} "


rule lib_bam_ct:
    input:
        "markduped_ct/{sample}.bam"
    output:
        temp("markduped_srt_ct/{sample}.bam")
    log:
        "logs/lib_bam_{sample}.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools sort -@ {resources.cpus_per_task} -n {input} -o {output}"

rule lib_bedpe_ct:
    input:
        "markduped_srt_ct/{sample}.bam"
    output:
        temp("lib_complexity_ct/{sample}.bedpe")
    log:
        "logs/lib_bedpe_rs_{sample}.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        buffout = workflow.basedir + "/etc/buffout"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "{params.buffout} -c '"
        "bedtools bamtobed -bedpe "
        "-i {input}' "
        "-o {output}"

rule lib_complexity_ct:
    input:
        "lib_complexity_ct/{sample}.bedpe",
    output:
        "lib_complexity_ct/{sample}.pbc.qc"
    log:
        "logs/lib_complexity_{sample}.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        libcomplex = workflow.basedir + "/etc/libcomplex"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "{params.libcomplex} -i {input} -o {output}"

rule tagAlign_ct:
    input:
        "name_sort_ct/{sample}.bam",
        "lib_complexity_ct/{sample}.pbc.qc"
    output:
        bedgz = "bedpe_ct/{sample}.bedpe.gz",
        tagalign = temp("tagalign_ct/{sample}.ta.gz")
    log:
        "logs/tagAlign_{sample}.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        bamToTagalign = workflow.basedir + "/etc/bamToTagalign"
    resources:
        account="gdtheisenlab",
        cpus_per_task=3
    shell:
        "{params.bamToTagalign} -i {input[0]} -b {output.bedgz} -t {output.tagalign}"


rule rust_downsamp_ct:
    input:
        bed = "bedpe_ct/{sample}.bedpe.gz",
        norm = "chip_norm_values.csv"
    output:
        "norm_bed_ct/{sample}.bedpe"
    log:
        "logs/{sample}_bed_norm.log"
    conda:
        "envs/macs2.yaml"
    params:
        scale = get_scale_factor,
        downsample = workflow.basedir + "/etc/downsample"
    resources:
        account="gdtheisenlab",
        partition = "himem,general",
        cpus_per_task=20
    shell:
        "{params.downsample} "
        "-i {input.bed} "
        "-f {params.scale} "
        "-s 7 "
        "-o {output} "
        


rule macs2_narrow_peak_ct:
    input:
        trx = "norm_bed_ct/{sample}.bedpe",
        control = check_control_ct
    output:
        directory("peak_calls_ct/{sample}"),
        "peak_calls_ct/{sample}/{sample}_control_lambda.bdg",
        "peak_calls_ct/{sample}/{sample}_treat_pileup.bdg"
    log:
        "logs/peak_calls_{sample}.log"
    conda:
        "envs/macs2.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "macs2 callpeak "
        "--keep-dup all "
        "-q 0.0005 "
        "-t {input.trx} "
        "-c {input.control} "
        "-n {wildcards.sample} "
        "--outdir {output[0]} "
        "-f BEDPE "
        "-B "

        "--nomodel "
        "--extsize 147 "


rule macs2_broad_peak_ct:
    input:
        trx = "norm_bed_ct/{sample}.bedpe",
        control = check_control_ct
    output:
        directory("broad_peak_calls_ct/{sample}"),
        "broad_peak_calls_ct/{sample}/{sample}_control_lambda.bdg",
        "broad_peak_calls_ct/{sample}/{sample}_treat_pileup.bdg"
    log:
        "logs/peak_calls_{sample}.log"
    conda:
        "envs/macs2.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "macs2 callpeak "
        "--keep-dup all "
        "-t {input.trx} "
        "-c {input.control} "
        "-n {wildcards.sample} "
        "--outdir {output[0]} "
        "-f BEDPE "
        "-B "
        "--broad "




# ChIP pipeline

#rule chip_bowtie_align:
#    input:
#        read1 = get_trim1,
#        read2 = get_trim2
#    output:
#        temp("chip_align_sam/{sample}.sam")
#    log:
#        "logs/{sample}_chip_bowtie.log"
#    params:
#        genome = config["genome"]["path"]
#    conda:
#        "envs/bowtie.yaml"
#    cpus_per_task=10
#    resources:
#        account="gdtheisenlab",
#        #        nodes=1,
#        ntasks=1
#    shell:
#        "bowtie2 --mm "
#        "-X 2000 "
#        "-x {params.genome} "
#        "--threads {resources.cpus_per_task} "
#        "-1 {input.read1} -2 {input.read2} "
#        "> {output}"

rule chip_bowtie_align_rs:
    input:
        read1 = get_trim1,
        read2 = get_trim2
    output:
        temp("align_sam_chip/{sample}.sam")
    log:
        "logs/{sample}_chip_bowtie.log"
    params:
        genome = config["genome"]["path"],
        buffout = workflow.basedir + "/etc/buffout"
    conda:
        "envs/bowtie.yaml"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "{params.buffout} -c '"
        "bowtie2 "
        "--mm "
        "-X 2000 "
        "-x {params.genome} "
        "--threads {resources.cpus_per_task} "
        "-1 {input.read1} "
        "-2 {input.read2}' "
        "-o {output} 2> {log} "

rule bam_convert_chip:
    input:
        "sam_chip/{sample}.sam"
    output:
        "bam_chip/{sample}.bam"
    log: 
        "logs/{sample}_bam_convert.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-u {input} "
        "-bo {output}"

rule sam_sort_chip:
    input:
        "bam_chip/{sample}.bam"
    output:
        "sorted_chip/{sample}.bam"
    log: 
        "logs/{sample}_sam_sort.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-q 30 "
        "-u {input} | "
        "samtools sort -o {output} -@ {resources.cpus_per_task}"

rule spike_align_chip:
    input:
        read1 = get_trim1,
        read2 = get_trim2,
    output:
        temp(expand("sam_chip/{sample}_{ext}.sam", ext= config["spikeins"]["name"], allow_missing= True))
    log: 
        expand("logs/{sample}_{ext}_spike_align.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/bowtie.yaml"
    params:
        genome = config["spikeins"]["path"],
        buffout = workflow.basedir + "/etc/buffout"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "{params.buffout} -c '"

        "bowtie2 --dovetail "
        "--local "
        "--no-unal --no-discordant --no-mixed "
        "-q "
        "--phred33 -I 10 "
        "--threads {resources.cpus_per_task} "
        "-X 700 -x {params.genome} "
        "-1 {input.read1} "
        "-2 {input.read2} > {log[0]}' "

        "-o {output} 2> {log} "

rule spike_convert_chip:
    input:
        expand("sam_chip/{sample}_{ext}.sam", ext= config["spikeins"]["name"], allow_missing= True)
    output:
       temp(expand("bam_spike_chip/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True))
    log: 
        expand("logs/{sample}_{ext}_spike_bam.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/samtools.yaml"
    params:
        genome = config["spikeins"]["path"]
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-u {input} "
        "-bo {output}"


rule spike_sort_chip:
    input:
        expand("bam_spike_chip/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True)
    output:
        expand("spike_sort_chip/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True)
    log: 
         expand("logs/{sample}_{ext}_spike_sort.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-q 30 "
        "-u {input} | "
        "samtools sort -o {output} -@ {resources.cpus_per_task}"

rule spike_index_chip:
    input:
        expand("spike_sort_chip/{sample}_{ext}.bam", ext= config["spikeins"]["name"], allow_missing= True)
    output:
        expand("spike_sort_chip/{sample}_{ext}.bam.bai", ext= config["spikeins"]["name"], allow_missing= True)
    log: 
        expand("logs/{sample}_{ext}_spike_index.log", ext= config["spikeins"]["name"], allow_missing= True)
    conda:
        "envs/samtools.yaml"
    params:
        genome = config["spikeins"]["path"]
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "samtools index -@ {resources.cpus_per_task} {input}"


rule chip_name_sort:
    input:
        "bam_chip/{sample}.bam"
    output:
        temp("name_sort_chip/{sample}.bam")
    log:
        "logs/{sample}_name_sort.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-q 30 "
        "-u {input} | "
        "samtools sort -@ {resources.cpus_per_task} -n -o {output} >"

rule fixmate_chip:
    input:
        "name_sort_chip/{sample}.bam"
    output:
        temp("filt_sorted_chip/{sample}.bam")
    log:
        "logs/{sample}_sam_filt.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools fixmate "
        "-@ {resources.cpus_per_task} "
        "-r "
        "{input} - | "
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-u "
        "- | samtools sort "
        "-@ {resources.cpus_per_task} "
        "-o {output}"

rule mark_dups_chip:
    input:
        "filt_sorted_chip/{sample}.bam"
    output:
        bam = temp("markduped_chip/{sample}.bam"),
        metrics = "markduped_chip/{sample}_metrics.txt"
    log:
        "logs/{sample}_picard_markdup.log"
    conda:
        "envs/picard.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell: 
        "picard MarkDuplicates "
        "INPUT={input} "
        "OUTPUT={output.bam} "
        "METRICS_FILE={output.metrics} "
        "VALIDATION_STRINGENCY=LENIENT "
        "ASSUME_SORTED=true "
        "REMOVE_DUPLICATES=false"

rule remove_dupes_chip:
    input:
        "markduped_chip/{sample}.bam"
    output:
        "deduped_chip/{sample}.bam"
    log:
        "logs/{sample}_dedup.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools view "
        "-@ {resources.cpus_per_task} "
        "-F 1804 "
        "-f 2 "
        "-o {output} "
        "-b {input}"
        

rule name_sort_dedup_chip:
    input:
        "deduped_chip/{sample}.bam"
    output:
        "name_sort_dedup_chip/{sample}.bam"
    log:
        "logs/{sample}_sort_dedup.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools sort "
        "-@ {resources.cpus_per_task} "
        "-n "
        "-o {output} "
        "{input}"

rule index_deduped_chip:
    input:
        "deduped_chip/{sample}.bam"
    output:
        "deduped_chip/{sample}.bam.bai"
    log:
        "logs/{sample}_dedup_index.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools index "
        "-@ {resources.cpus_per_task} "
        "{input} "
        "{output}"

rule bam_to_bed_chip:
    input:
        "name_sort_dedup_chip/{sample}.bam"
    output:
        temp(expand("chip_bed_chip/{sample}.{ext}", ext= ["bed", "small.bed", "med.bed", "big.bed"], allow_missing= True)),
        "chip_bed_chip/{sample}.lengths"
    log: 
        "logs/{sample}_bam_to_bed.log"
    conda:
        "envs/bedtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    script:
        "scripts/bam_to_bed.py"

rule calc_genome_size:
    input:
    output:
        "genome_size.txt"
    log:
        "logs/calc_genome_size.log"
    conda:
        "envs/bedtools.yaml"
    params:
        genome_name = config["genome"]["name"]
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    script:
        "scripts/calc_genome_size.py"

rule spike_count_chip:
    input:
        unpack(get_spike_in_chip)
    output:
        "spikecounts_chip.csv"
    log: 
        "logs/spike_count.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    script:
        "scripts/spike_counts.py"

rule rust_bed_to_bedgraph_chip:
    input:
        bams = expand("sorted_chip/{sample}.bam", sample= IDS),
        spike_ins = "spikecounts_chip.csv",
        genome_size = "genome_size.txt"
    output:
        bedgraphs = temp(expand("bedgraphs_chip/{sample}.bg", sample= IDS)),
        bigwigs = expand("bigwigs_chip/{sample}.bw", sample= IDS),
        norm_csv = "chip_norm_values.csv"
    log: 
        "logs/bed_to_bedgraph_rust.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        chrom_info = workflow.basedir + "/etc/hg38_chromInfo/chromInfo.txt",
        bamtobigwig = workflow.basedir + "/etc/bamtobigwig"
    resources:
        account="gdtheisenlab",
        partition="himem,general",
        mem= "100G",
        cpus_per_task=24
    shell:
        "{params.bamtobigwig} "
        "--bams {input.bams} "
        "--counts {input.spike_ins} "
        "--bedgraphs {output.bedgraphs} "
        "--bigwigs {output.bigwigs} "
        "--chromeinfo {params.chrom_info} "
        "--norm {output.norm_csv} "


rule lib_bam_chip:
    input:
        "markduped_chip/{sample}.bam"
    output:
        temp("markduped_srt_chip/{sample}.bam")
    log:
        "logs/lib_bam_{sample}.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools sort -@ {resources.cpus_per_task} -n {input} -o {output}"

rule lib_bedpe_chip:
    input:
        "markduped_srt_chip/{sample}.bam"
    output:
        temp("lib_complexity_chip/{sample}.bedpe")
    log:
        "logs/lib_bedpe_rs_{sample}.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        buffout = workflow.basedir + "/etc/buffout"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "{params.buffout} -c '"
        "bedtools bamtobed -bedpe "
        "-i {input}' "
        "-o {output}"

rule lib_complexity_chip:
    input:
        "lib_complexity_chip/{sample}.bedpe",
    output:
        "lib_complexity_chip/{sample}.pbc.qc"
    log:
        "logs/lib_complexity_{sample}.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        libcomplex = workflow.basedir + "/etc/libcomplex"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "{params.libcomplex} -i {input} -o {output}"

rule tagAlign_chip:
    input:
        "name_sort_dedup_chip/{sample}.bam",
        "lib_complexity_chip/{sample}.pbc.qc"
    output:
        bedgz = "bedpe_chip/{sample}.bedpe.gz",
        tagalign = temp("tagalign_chip/{sample}.ta.gz")
    log:
        "logs/tagAlign_{sample}.log"
    conda:
        "envs/bed_to_bigwig_rs.yaml"
    params:
        bamToTagalign = workflow.basedir + "/etc/bamToTagalign"
    resources:
        account="gdtheisenlab",
        cpus_per_task=3
    shell:
        "{params.bamToTagalign} -i {input[0]} -b {output.bedgz} -t {output.tagalign}"


rule rust_downsamp_chip:
    input:
        bed = "bedpe_chip/{sample}.bedpe.gz",
        norm = "chip_norm_values.csv"
    output:
        "norm_bed_chip/{sample}.bedpe"
    log:
        "logs/{sample}_bed_norm.log"
    conda:
        "envs/macs2.yaml"
    params:
        scale = get_scale_factor,
        downsample = workflow.basedir + "/etc/downsample"
    resources:
        account="gdtheisenlab",
        partition = "himem,general",
        cpus_per_task=20
    shell:
        "{params.downsample} "
        "-i {input.bed} "
        "-f {params.scale} "
        "-s 7 "
        "-o {output} "
        


rule macs2_narrow_peak_chip:
    input:
        trx = "norm_bed_chip/{sample}.bedpe",
        control = check_control_chip
    output:
        directory("peak_calls_chip/{sample}"),
        "peak_calls_chip/{sample}/{sample}_control_lambda.bdg",
        "peak_calls_chip/{sample}/{sample}_treat_pileup.bdg"
    log:
        "logs/peak_calls_{sample}.log"
    conda:
        "envs/macs2.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "macs2 callpeak "
        "-t {input.trx} "
        "-c {input.control} "
        "-n {wildcards.sample} "
        "--outdir {output[0]} "
        "-f BEDPE "
        "-B"

rule macs2_broad_peak_chip:
    input:
        trx = "norm_bed_chip/{sample}.bedpe",
        control = check_control_chip
    output:
        directory("broad_peak_calls_chip/{sample}"),
        "broad_peak_calls_chip/{sample}/{sample}_control_lambda.bdg",
        "broad_peak_calls_chip/{sample}/{sample}_treat_pileup.bdg"
    log:
        "logs/peak_calls_{sample}.log"
    conda:
        "envs/macs2.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=1
    shell:
        "macs2 callpeak "
        "-t {input.trx} "
        "-c {input.control} "
        "-n {wildcards.sample} "
        "--outdir {output[0]} "
        "-f BEDPE "
        "-B "
        "--broad "

#rule dif_peak:
#    input:
#        ctrl1 = "peak_calls/A673_DMSO_H3K9me3_Rep1/A673_DMSO_H3K9me3_Rep1_control_lambda.bdg",
#        treat1 = "peak_calls/A673_DMSO_H3K9me3_Rep1/A673_DMSO_H3K9me3_Rep1_treat_pileup.bdg",
#        ctrl2 = "peak_calls/A673_SP-2509_H3K9me3_Rep1/A673_SP-2509_H3K9me3_Rep1_control_lambda.bdg",
#        treat2 = "peak_calls/A673_SP-2509_H3K9me3_Rep1/A673_SP-2509_H3K9me3_Rep1_treat_pileup.bdg"
#    output:
#        directory("dif_peaks/H3K9me3_Rep1")
#    log:
#        "logs/dif_peaks.log"
#    conda:
#        "envs/macs2.yaml"
#    cpus_per_task=1
#    resources:
#        account="gdtheisenlab",
#    shell:
#        "macs2 bdgdiff "
#        "--t1 {input.treat1} "
#        "--t2 {input.treat2} "
#        "--c1 {input.ctrl1} "
#        "--c2 {input.ctrl2} "
#        "--outdir {output} "
#        "--o-prefix H3K9me3_Rep1"

#rule sicer_test:
#    input:
#        "name_sort_dedup/A673_DMSO_H3K9me3_Rep2.bam",
#        "name_sort_dedup/A673_SP-2509_H3K9me3_Rep2.bam",
#        "name_sort_dedup/A673_DMSO_input.bam",
#        "name_sort_dedup/A673_SP-2509_input.bam"
#    output:
#        directory("sicer_test")
#    log:
#        "logs/sicer_test.log"
#    conda:
#        "envs/sicer.yaml"
#    cpus_per_task=32
#    resources:
#        account="gdtheisenlab",
#        #        nodes=1,
#        ntasks=1
#    shell:
#        "recognicer_df "
#        "-t {input[0]} {input[1]} "
#        "-c {input[2]} {input[3]} "
#        "-s hg38 "
#        "-o {output} "
#        "-fdr_df 0.001 "


       



#RNA-seq pipeline
rule star_2pass:
    input:
        read1 = get_trim1,
        read2 = get_trim2
    output:
        temp("star/{sample}_Aligned.out.bam"),
        temp("star/{sample}_Aligned.sortedByCoord.out.bam")
    log:
        "logs/{sample}_star_align.log"
    params:
        genome = config["genome"]["path"],
        annot = config["annotations"]
    conda:
        "envs/star.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "STAR --genomeDir {params.genome} "
        "--readFilesIn {input.read1} {input.read2} "
        "--runThreadN {resources.cpus_per_task} "
        "--readFilesCommand zcat "
        "--outFileNamePrefix star/{wildcards.sample}_ "
        "--twopassMode Basic "
        "--outSAMtype BAM Unsorted SortedByCoordinate "
        "--sjdbGTFfile {params.annot} "
        "--genomeLoad NoSharedMemory "
        "--quantMode GeneCounts "

rule mark_dups_rna:
    input:
        "star/{sample}_Aligned.out.bam"
    output:
        temp("markdup/{sample}.bam")
    log:
        "logs/{sample}_markdup.log"
    conda:
        "envs/samtools.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "samtools collate -@ {resources.cpus_per_task} -O -u {input} | "
        "samtools fixmate -@ {resources.cpus_per_task} -m -u - - | "
        "samtools sort -@ {resources.cpus_per_task} -u - | "
        "samtools markdup -s -@ {resources.cpus_per_task} - {output} "

rule featurecount:
    input:
        expand("markdup/{sample}.bam", sample=IDS)
    output:
        "featureCount/counts.tsv"
    log:
        "logs/featureCount.log"
    params:
        annot = config["annotations"]
    conda:
        "envs/featureCount.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "featureCounts -p "
        "--countReadPairs "
        "-a {params.annot} "
        "-t exon "
        "-g gene_id "
        "--ignoreDup "
        "-T {resources.cpus_per_task} "
        "-o {output} "
        "{input} "

rule featureCount_dup:
    input:
        expand("star/{sample}_Aligned.sortedByCoord.out.bam", sample=IDS)
    output:
        "featureCount/counts_dup.tsv"
    log:
        "logs/featureCount_dup.log"
    params:
        annot = config["annotations"]
    conda:
        "envs/featureCount.yaml"
    resources:
        account="gdtheisenlab",
        cpus_per_task=20
    shell:
        "featureCounts -p "
        "--countReadPairs "
        "-a {params.annot} "
        "-t exon "
        "-g gene_id "
        "-T {resources.cpus_per_task} "
        "-o {output} "
        "{input} "
