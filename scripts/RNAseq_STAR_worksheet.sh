#!/bin/bash
############ MAP fastq files by STAR
## Please include /home/jyang/local/bin into your PATH environment variable

## Please setup your directories:
# fastq_data_dir: data directory of fastq files
# STAR_out_dir: output directory of STAR
fastq_data_dir=/nfs/yaofss2/data/commons/ywa3222/RNA_test/Rawdata
STAR_out_dir=/nfs/yaofss2/data/commons/ywa3222/RNA_test/Output
mkdir $STAR_out_dir

###### Specify genome index
# genome_index="dm3" # fly
#genome_index="mm9" # mouse
#genome_index="hg19" # human
genome_index="hg38" # human

# output name
#outputname="D8vsD56"

## Revise the directory for GTF_file accordingly
GTF_file=/nfs/yaofss2/data/shared/YaoLab/GenomeIndex/GeneAnnotation_2025_UCSC/${genome_index}.ncbiRefSeq.gtf

## This is the corresponding genome directory file used in STAR
genomeDir=/nfs/yaofss2/data/shared/YaoLab/GenomeIndex/GeneAnnotation_2025_UCSC/star_indexes/${genome_index}

#Specify data format
#data_format=fq
data_format=fq.gz

###### Run STAR for all samples
## Please save your sample names in ${out_dir}/sample_names.txt (exclude .fastq, _1.fastq, _2.fastq); one row per sample

## Specify the number of cores you job will require, 25 is suggested
thread=16

## Specify if your samples were sequenced by pair_end
#pair_end="FALSE"
pair_end="TRUE"

sample_txt=$fastq_data_dir/sample_names.txt

## Submit your jobs on home node
cat ${sample_txt} | while read sample ;
do
echo $sample
sbatch -n 1 -t 24:00:00 -c $thread -J STAR_${sample} -o STAR_${sample}.out -e STAR_${sample}.error \
                                /nfs/yaofss2/data/shared/Worksheet_new_hgcc2025/Code/RNAseq_STAR.sh \
                                ${fastq_data_dir} ${STAR_out_dir} ${sample} ${genome_index} \
                                ${thread} ${genomeDir} ${pair_end} ${data_format}
done

