#!/bin/bash

#SBATCH --job-name=filter_annotated_variants
#SBATCH --cpus-per-task=8
#SBATCH --nodes=1
#SBATCH --time=6-23:00:00
#SBATCH --partition=cgawad
#SBATCH --mem=180G


#this is for debugging, when more detailed error logs not necessary comment set -x
set -x

echo "### Annotating SNPs and Indels ###: $(date)"
ml purge
ml gsl/2.3
ml java/1.8.0_131 perl/5.26.0 biology gatk/4.1.4.1 bedtools/2.27.1 samtools/1.8 vcftools/0.1.15
#export R_LIBS="/home/groups/cgawad/R_libs"
ml python/3.6.1 system ghostscript/9.53.2
ml math py-numpy/1.19.2_py36 py-pandas/1.0.3_py36
export PATH=${PYTHON_LIBS}:$PATH
export PYTHONPATH=${PYTHON_LIBS_SITE_PACKAGES}:$PYTHONPATH

echo DEBUG: 6_filter_annotated_variants.sh, printing modules on next line
module list

echo python libs is ${PYTHON_LIBS}
echo python libs site packages is ${PYTHON_LIBS_SITE_PACKAGES}

PROJECT=$1
RESULTS_DIR=$2
EMAIL=$3


	if [[ $EMAIL -eq 1 ]]; then
                # Email the user when the job is started if --email flag was set in submit_all
        echo "Scan2 job for ${PROJECT} has started, with job name: ${SLURM_JOB_NAME}, start time: ${SLURM_JOB_START_TIME}. Please see ${PROJECT} folders std_err_out folder for more details. " | mailx -s "Scan2 job for ${PROJECT}:${SLURM_JOB_ID} has started" "${USER}@stanford.edu"
        fi

cd $RESULTS_DIR

##### filter for final somatic calls

### Pull out sites from somatic file with 10 reads and AF>0.4
awk '$126>0.4 && $127>9' *_svc_merged_extract_snp.hg38_multianno.tsv | cut -f1-5  | sort > candidates

#this only pulls snp's is that okay?
## pull Mutect calls out of GATK file
grep -f candidates *_joint_germline_merged_extract_snp.hg38_multianno.tsv > 01_all_snv_variants.tsv

head -n 1 *_joint_germline_merged_extract_snp.hg38_multianno.tsv > 01_all_somatic_snvs_head.tsv
cat 01_all_somatic_snvs_head.tsv 01_all_snv_variants.tsv > 01_all_somatic_snvs.tsv

## find sites with >1 sample called
awk '$119 == "0/1" || $119 == "1/1"' 01_all_snv_variants.tsv | cut -f1-5 | sort | uniq -c | awk '$1>1' | cut -c9- | sort > multiple_cells

## pull out calls with >1 sample called
grep -f multiple_cells 01_all_snv_variants.tsv > candidates.tsv

## calculate allele frequency for each call
awk '{gsub(",","\t",$116)}1' candidates.tsv | sed 's/ /\t/g' | awk '{gsub("0","0.000001",$117)}1' | sed 's/ /\t/g' | awk '$118=$117/($116+$117)' | sed 's/ /\t/g' | awk '$123 = $1"_"$2"_"$3"_"$4"_"$5' | sed 's/ /\t/g'  > all_variants_AF.tsv

## calculate average allele frequency by location and base change
awk '$120 == "0/1" || $120 == "1/1"' all_variants_AF.tsv | sed 's/ /\t/g' | awk '{seen[$123]+=$118; count[$123]++} END{for (x in seen)print x, seen[x]/count[x]}' | sed 's/ /\t/g' > clonal_calls_pre.tsv

## keep calls with average AF > 0.4 in called cells
awk '$2 > 0.4' clonal_calls_pre.tsv | cut -f1 | sed 's/_/\t/g' > final_sites

## pull out those sites and keep GATK pass
grep -f final_sites *_joint_germline_merged_extract_snp.hg38_multianno.tsv | grep PASS > final_clonal_somatic_calls_pre.tsv

## add back header
head -n1 *_joint_germline_merged_extract_snp.hg38_multianno.tsv > header
