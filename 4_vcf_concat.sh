#!/bin/bash
#
#SBATCH --job-name=sentieon_joint_genotyping
#SBATCH --nodes=1
#SBATCH --time=4-00:00:00
#SBATCH --partition=cgawad

RESULTS_DIR=$1
SAMPLE_PREFIX=$2
echo "about to make vcf_list"
echo "sample prefix: ${SAMPLE_PREFIX}"
echo "results dir: ${RESULTS_DIR}"

cd ${RESULTS_DIR}
VCF_LIST=( $(find ${RESULTS_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*variant.vcf" ! -name "*PBMC*"! -name "*merged*" ! -name "*multianno*") )

#GVCF_LIST=( $(find ${VCF_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*_variant.vcf.gz") )
ml purge
ml biology bcftools
ml biology samtools
for vcf in ${VCF_LIST[@]}; do
	bcftools index $vcf
	bgzip $vcf
	tabix "${vcf}.gz"

done

echo "exited for loop"

#GVCF_LIST=( $(find ${VCF_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*_variant.vcf.gz") )

VCF_LIST=( $(find ${RESULTS_DIR} -maxdepth 1 -name "${SAMPLE_PREFIX}*variant.vcf.gz" ! -name "*PBMC*") )

bcftools merge --force-samples -o "${RESULTS_DIR}/${SAMPLE_PREFIX}_svc_merged.vcf" \
	${SAMPLE_PREFIX}*variant.vcf.gz
echo "merging done"
