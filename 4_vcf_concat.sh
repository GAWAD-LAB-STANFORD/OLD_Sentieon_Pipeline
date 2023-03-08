#!/bin/bash
#
#SBATCH --job-name=vcf_merge
#SBATCH --nodes=1
#SBATCH --time=4-00:00:00
#SBATCH --partition=cgawad
#SBATCH --cpus-per-task=2
#SBATCH --mem=31G
#SBATCH --nice=[-20]

RESULTS_DIR=$1
PROJECT=$2
SAMPLE_PREFIX=$3
echo "about to make vcf_list"
echo "sample prefix: ${SAMPLE_PREFIX}"
echo "results dir: ${RESULTS_DIR}"

cd ${RESULTS_DIR}
VCF_LIST=( $(find ${RESULTS_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*variant.vcf" ) )

#GVCF_LIST=( $(find ${VCF_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*_variant.vcf.gz") )

#Currently major bugs i think from merging vcfs, transition to using gather vcf instead
ml biology bcftools/1.8 samtools/1.8

for vcf in ${VCF_LIST[@]}; do
	bcftools index $vcf
	bgzip -f $vcf
	tabix "${vcf}.gz"

done

echo "exited for loop"

#GVCF_LIST=( $(find ${VCF_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*_variant.vcf.gz") )

VCF_LIST=( $(find ${RESULTS_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*variant.vcf.gz" ! -name "*PBMC*") )

bcftools merge --force-samples -o "${RESULTS_DIR}/${PROJECT}_svc_merged.vcf" \
	${SAMPLE_PREFIX}*variant.vcf.gz
bcftools index ${PROJECT}_svc_merged.vcf
bgzip -f ${PROJECT}_svc_merged.vcf
tabix "${PROJECT}_svc_merged.vcf.gz"

echo "merging done"
