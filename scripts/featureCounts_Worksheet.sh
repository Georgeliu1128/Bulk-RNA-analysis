#!/bin/bash
##########################################################
# Run featureCounts on multiple BAM files from STAR output
##########################################################
spack load subread@2.0.6

### Please set up your directories:
# bam_dir: data directory of bam files from STAR output
# count_out_dir: output directory of featureCounts
# sample_names_dir: the directory to the sample_names.txt for your data (usually the raw data directory)

bam_dir=/nfs/yaofss2/data/commons/sshe227/test_Worksheet_yaofss2/RNAseq_pipeline/STAR_FC_DESeq2/star_Output
count_out_dir=/nfs/yaofss2/data/commons/sshe227/test_Worksheet_yaofss2/RNAseq_pipeline/STAR_FC_DESeq2/featureCounts_output
sample_names_dir=/nfs/yaofss2/data/commons/yhou30/RNAseq/AGS/D42.organoid.19122-130/Rawdata

sample_txt=${sample_names_dir}/sample_names.txt

### Please Specify genome index
#genome_index="mm10" #mouse
genome_index="hg38" #human
gtf_file=/nfs/yaofss2/data/shared/YaoLab/GenomeIndex/GeneAnnotation_2025_UCSC/${genome_index}.ncbiRefSeq.gtf

## Please Specify the number of cores you job will require, 25 is suggested
threads=20

# Please enter strand information, 0 = unstranded(default), 1 = forward stranded, 2 = reverse stranded
strandness=0

# Please enter TRUE = paired-end, FALSE = single-end
paired=TRUE

# Setup output directory
mkdir -p $count_out_dir

# Validate inputs
if [ ! -f "$gtf_file" ]; then echo "ERROR: GTF not found"; exit 1; fi
if [ ! -f "$sample_txt" ]; then echo "ERROR: sample_names.txt not found"; exit 1; fi

# === Build list of BAM files ===
bam_files=""
sample_names=()

while read -r sample; do
  bam_file=${bam_dir}/${sample}/${sample}Aligned.sortedByCoord.out.bam
  if [ ! -f ${bam_file} ]; then
    echo "WARNING: BAM not found for ${sample}, skipping."
    continue
  fi
  bam_files="$bam_files $bam_file"
  sample_names+=(${sample})
done < ${sample_txt}

# === run featureCounts ===
output_file=${count_out_dir}/combined_counts.txt

pair_flag=""
[ ${paired} = TRUE ] && pair_flag="-p --countReadPairs"

echo "Running featureCounts with:"
echo " featureCounts -T ${threads} -s ${strandness} ${pair_flag} -g gene_name -a ${gtf_file} -o ${output_file} ${bam_files}"

featureCounts -T ${threads} -s ${strandness} ${pair_flag} -g gene_name -a ${gtf_file} -o ${output_file} ${bam_files}

