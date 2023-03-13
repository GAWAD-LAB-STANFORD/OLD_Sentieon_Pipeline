#!/bin/bash
#
#SBATCH --job-name=get_recal_table
#SBATCH --time=6-23:00:00
#SBATCH --partition=cgawad
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --error=/scratch/users/sschulz/test_2021_PTA/get_recal_table.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sschulz@stanford.edu

ml biology gatk/4.1.4.1 bedtools/2.27.1 samtools/1.8 bwa/0.7.17 sentieon/202112.01
ml sentieon/202112.01
export SENTIEON_INSTALL_DIR=/share/software/user/restricted/sentieon/202112.01/ #your Sentieon package location
export SENTIEON_LICENSE=license4.stanford.edu:5443 #your license file location

REFERENCE_DIR="/oak/stanford/groups/cgawad/Reference_Files"
REF_FASTA="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta"
NUMBER_THREADS=16

REFERENCE_DIR="/oak/stanford/groups/cgawad/Reference_Files"
REF_FASTA="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta"
sentieon driver -t 16 -r $REF_FASTA \
            -i SJETV024_G_exome_sub_sample.realigned_deduped_sorted.bam --algo QualCal SJETV024_G_exome_sub_sample.realigned_deduped_sorted_recal_data.table


sentieon driver -t 16 -r $REF_FASTA \
            -i TB_04_2364_1_exome_sub_sample.realigned_deduped_sorted.bam --algo QualCal TB_04_2364_1_exome_sub_sample.realigned_deduped_sorted_recal_data.table


#csv should be unecessary bug can edit this to get it later

#sentieon driver -t $NUMBER_THREADS --algo QualCal --plot \
#    --before ${SAMPLE}_recal_data.table --after ${SAMPLE}_recal_data.table.after ${SAMPLE}_recal_result.csv
#sentieon plot QualCal -o ${SAMPLE}_BQSR_PDF ${SAMPLE}_recal_result.csv
