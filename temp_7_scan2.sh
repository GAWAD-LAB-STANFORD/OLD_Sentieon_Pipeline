#!/bin/bash
#
#SBATCH --job-name=Scan2
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --time=3-00:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
TOOLS_DIR="/oak/stanford/groups/cgawad/Sequencing_Analysis_Tools/"
#BAM_REGEX=".*.bam"
#BAM_SUFFIX=".bam"

GENOME_VERSION="hg38"
REFERENCE_DIR="/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38"
REF_FASTA="${REFERENCE_DIR}/Homo_sapiens_assembly38.fasta"
DBSNP_VCF="${REFERENCE_DIR}/Homo_sapiens_assembly38.dbsnp138.vcf"
SHAPEIT_DIR="${REFERENCE_DIR}"
REGIONS_BED="${REFERENCE_DIR}/Homo_sapiens_assembly38_n22chr.bed"
GOLD_STANDARD="/oak/stanford/groups/cgawad/Reference_Files/T1200_hg38_BAMs/T1200-1.bam"
NORMAL_BAM_PATH="/oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/ANEU01_Bulk_WB_WES_Capt09_S26.realigned_deduped_sorted.bam"
SC_BAM="/oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/ANEU01_Bulk_EndovascularControl_WES_Capt09_S24.realigned_deduped_sorted.bam"
PANEL_OF_NORMAL="${REFERENCE_DIR}/1000g_pon.hg38.vcf.gz"
while [ "$1" != "" ]; do
    case $1 in
        --project )         shift
                            PROJECT=$1
                            ;;
        --results_dir )     shift
                            RESULTS_DIR=$1
                            ;;
        --genome_version )  shift
                            GENOME_VERSION=$1
                            ;;
        --script_dir )      shift
                            SCRIPT_DIR=$1
                            ;;       
        --sample_prefix )   shift
			    SAMPLE_PREFIX=$1
	 	  	    ;;
	--normal_path )     shift
			    NORMAL_BAM_PATH=$1
			    ;;
	--vcf_path )	    shift
			    VCF_PATH=$1
			    ;;
        --std_err_out )     shift
                            STD_ERR_OUT_DIR=$1
                            ;;
	--final_dir )	    shift
			    FINAL_DIR=$1
			    ;;
    esac
    shift
done


echo "ref fasta is ${REF_FASTA}"
echo "normal sample is ${NORMAL_BAM_PATH}"
echo "vcf_path is ${VCF_PATH}"



#echo "$deps" | sed 's/[^ ]* */prefix-&/g'
#prefix-word1 prefix-word2

cd $RESULTS_DIR

#SC_BAMS=echo $(find $RESULTS_DIR -maxdepth 1 -name "${SAMPLE_PREFIX}*.realigned_deduped_sorted.bam")
#SC_BAMS=echo $("${SC_BAMS}" | sed 's/[^ ]* */--sc-bam &/g')

#echo "sc-bams is ${SC_BAMS}"

#SC_BAMS=( "${SC_BAMS[@]/#/--sc-bam }" )
OPTIONS=()


if [ $GENOME_VERSION = "b37" ]; then
    REFERENCE_DIR="/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_b37"
    REF_FASTA="${REFERENCE_DIR}/human_g1k_v37.fasta"
    DBSNP_VCF="${REFERENCE_DIR}/Scan2/dbsnp_138.b37.vcf"
    SHAPEIT_DIR="${REFERENCE_DIR}/Scan2/1000GP_Phase3"
    REGIONS_BED="${REFERENCE_DIR}/Scan2/gatk_regions_example.txt"
    GOLD_STANDARD="/oak/stanford/groups/cgawad/Wet_Lab_Tech_Development/R2D2_First_PTA_Paper/PTA_MDA_LIANTI_Comparison/PTA_WGA_WGS_BAMS/T1200-1.bam"
    OPTIONS+=( "--b37" )
fi

#echo "For re-running this job:"
#echo "sbatch --dependency=afterany:${SLURM_JOB_ID} \
#    -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
#    --array=1-${JOB_COUNT} ${SCRIPT_DIR}/Scan2.sh \
#    --script_dir $SCRIPT_DIR --bam_dir $BAM_DIR \
#    --bam_suffix $BAM_SUFFIX --bam_regex $BAM_REGEX \
#    --project $PROJECT --bulk $BULK --genome_version $GENOME_VERSION  \
#    --std_err_out $STD_ERR_OUT_DIR --results_dir $RESULTS_DIR"

source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate test_scan2



#if [ -n $(ls /oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/Scan2_Results_) ]; then
    cd /oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/
    rm -R Scan2_Results_
#fi
cd $RESULTS_DIR

#if [ -d Scan2_Results_${SAMPLE} ]; then
#    echo "Folder exists, will validate and re-run any ended Scan2 processes with current configuration"
#    cd Scan2_Results_${SAMPLE}
#else
    echo "Folder does not exist. Will create folder and configure for Scan2 running"
    scan2 -d Scan2_Results_${SAMPLE} init
    cd Scan2_Results_${SAMPLE}
    echo "### Running Scan2 ### - START: $(date)"
#    scan2 config \
#	--gatk "gatk3_joint"
#        --dbsnp $DBSNP_VCF \
#        --shapeit-refpanel $SHAPEIT_DIR \
#	--ref $REF_FASTA \
#        --verbose \
#        --dbsnp $DBSNP_VCF \
#        --abmodel-chunks=4 \
#        --abmodel-samples-per-chunk=5000 \
#        --abmodel-steps=4 \
#        --callable-regions True \
#        --score-all-sites \
#        --regions-file $REGIONS_BED \
#        --bulk-bam $NORMAL_BAM_PATH \
# 	--sc-bam $SC_BAM
#    echo "Scan2 configured"


#	--gatk "gatk3_joint" \


#Pretty sure need to make panel first as they do in demo
#UNCOMMENT THIS LATER


    scan2 config --analysis makepanel \
	--ref $REF_FASTA \
	--verbose \
	--genome $GENOME_VERSION \
	--dbsnp $DBSNP_VCF \
	--bulk-bam $NORMAL_BAM_PATH \
	--regions $REGIONS_BED \
	--sc-bam $SC_BAM \
	--sc-bam /oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/ANEU01_Bulk_EndovascularLegion_WES_Capt09_S25.realigned_deduped_sorted.bam \
	--makepanel-metadata /oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/metadata.csv

scan2 validate

scan2 run --joblimit 20 --cluster 'sbatch -p cgawad --cpus-per-task=1 -t 24:00:00 -o %logdir/slurm-%A.log'

########UNCOMMENT END #####

#CROSS_SAMPLE_PANEL=/oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/Scan2_Results_/panel/panel.tab.gz

#Pretty sure if want to use gatk-vcf on a sentieon output will need to use "bcftools annotate" to add in header info
#included in Scan2 output vcf but not in sentieon output vcf              
#Try the following commands # do not replace TAG if already present

ml gsl/2.3
ml R/4.0.2 java perl biology gatk bedtools samtools
export R_LIBS="/home/groups/cgawad/R_libs"

#GATK_VCF="${RESULTS_DIR}/ANEU01_Bulk_EndovascularLegion_WES_Capt09_S25_mmq60_variant.vcf"

#SCAN2_REF_VCF="${RESULTS_DIR}/081222_Scan2_Results_/call_mutations/hc.mmq60.exnonvar_biallelic_bulkcalled.vcf"

#need to bgzip the vcf files first, also should make a scan2_ref_vcf for all regions not just chr 22
#may or may not need to uncompress files after annotating
#
#bgzip $GATK_VCF
#tabix ${GATK_VCF}.gz
#bgzip $SCAN2_REF_VCF
#tabix ${SCAN2_REF_VCF}.gz
#
#GATK_VCF="${RESULTS_DIR}/ANEU01_Bulk_EndovascularLegion_WES_Capt09_S25_mmq60_variant.vcf.gz"
#SCAN2_REF_VCF="${RESULTS_DIR}/081222_Scan2_Results_/call_mutations/hc.mmq60.exnonvar_biallelic_bulkcalled.vcf.gz"
#
#bcftools annotate -a "${SCAN2_REF_VCF}" -c ID,QUAL "${GATK_VCF}"
#
## overwrite existing TAG annotations
#bcftools annotate -a "${SCAN2_REF_VCF}" -c ID,QUAL "${GATK_VCF}"
#
##Carry over all INFO and FORMAT annotations except FORMAT/GT
#
#bcftools annotate -a "${SCAN2_REF_VCF}" -c INFO,^FORMAT/GT "${GATK_VCF}"
#
#gunzip $GATK_VCF
#gunzip $SCAN2_REF_VCF
#
#GATK_VCF="${RESULTS_DIR}/ANEU01_Bulk_EndovascularLegion_WES_Capt09_S25_mmq60_variant.vcf"
#SCAN2_REF_VCF="${RESULTS_DIR}/081222_Scan2_Results_/call_mutations/hc.mmq60.exnonvar_biallelic_bulkcalled.vcf"

    scan2 config \
	--eagle-refpanel "/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/eagle_1000g_panel" \
	--eagle-genmap "/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/genetic_map_hg38_withX.txt.gz" \
	--verbose \
	--genome $GENOME_VERSION \
	--phaser "eagle" \
	--gatk "gatk4_joint" \
	--ref $REF_FASTA \
	--dbsnp $DBSNP_VCF \
	--bulk-bam $NORMAL_BAM_PATH \
	--regions-file $REGIONS_BED \
	--sc-bam /oak/stanford/groups/cgawad/Nonmalignant_Tissue/Seizure_EEG_Probes/220628_EEG_Probe_Deep_Exome/2022-06-30_EEG_project_Results/ANEU01_Bulk_EndovascularLegion_WES_Capt09_S25.realigned_deduped_sorted.bam \
     echo "Scan2 configured"

### THESE THREE ARGUMENTS MAY NEED TO BE ADDED BACK AFTER TESTING ###
#--cross-sample-panel $CROSS_SAMPLE_PANEL
#--sc-bam $SC_BAM
#	--regions chr22:16000000-16999999,chr22:17000000-17999999,chr22:18000000-18999999,chr22:19000000-19999999,chr22:20000000-20999999,chr22:21000000-21999999,chr22:22000000-22999999,chr22:23000000-23999999,chr22:24000000-24999999,chr22:25000000-25999999,chr22:26000000-26999999,chr22:27000000-27999999,chr22:28000000-28999999,chr22:29000000-29999999,chr22:30000000-30999999,chr22:31000000-31999999,chr22:32000000-32999999,chr22:33000000-33999999,chr22:34000000-34999999,chr22:35000000-35999999,chr22:36000000-36999999,chr22:37000000-37999999,chr22:38000000-38999999,chr22:39000000-39999999,chr22:40000000-40999999,chr22:41000000-41999999,chr22:42000000-42999999,chr22:43000000-43999999,chr22:44000000-44999999,chr22:45000000-45999999,chr22:46000000-46999999,chr22:47000000-47999999,chr22:48000000-48999999,chr22:49000000-49999999 
scan2 validate
#echo "Scan2 validated"
scan2 run --joblimit 95 --cluster 'sbatch -p cgawad --cpus-per-task=4 --mem=64G -t 24:00:00 -o %logdir/slurm-%A.log' --snakemake-args ' --keep-going --max-status-checks-per-second 0.1'
echo "Scan2 ran"
echo "### Running Scan2 ### - END: $(date)"
#

echo "### Analyzing Scan2 mutational rates and true positives ### - START: $(date)"
RDA="${SAMPLE_DIR}/snv/${SAMPLE}/somatic_genotypes.rda"
if [ ! -f $RDA ]; then
    echo "RDA file does not exist. Exiting with code 1"
    exit 1
fi
Rscript ${SCRIPT_DIR}/Scan2_germline_control.R $RDA somatic_${SAMPLE}.csv germline_${SAMPLE}.csv
echo "True positive germline and somatic variants obtained"
REGIONS="${SAMPLE_DIR}/callable_regions/${SAMPLE}/summary.chunk*.bulk_intersect.rda"
Rscript ${SCRIPT_DIR}/Scan2_get_callable_bases.R callable_${SAMPLE}.csv $REGIONS
echo "Callable bases obtained"
Rscript ${SCRIPT_DIR}/Scan2_mutburden.R somatic_${SAMPLE}.csv germline_${SAMPLE}.csv callable_${SAMPLE}.csv burden_${SAMPLE}.csv
echo "Mutation burden analyzed"
head -n 1 germline_${SAMPLE}.csv | sed "s/chr/CHROM/" | sed "s/pos/POS/" | sed "s/refnt/REF/" | sed "s/altnt/ALT/" | tr ',' '\t' > ${RESULTS_DIR}/germline_${SAMPLE}.tsv
tail -n +2 germline_${SAMPLE}.csv | tr ',' '\t' >> ${RESULTS_DIR}/germline_${SAMPLE}.tsv
echo "Germline true positives formatted for SigProfiler script"
head -n 1 somatic_${SAMPLE}.csv | sed "s/chr/CHROM/" | sed "s/pos/POS/" | sed "s/refnt/REF/" | sed "s/altnt/ALT/" | tr ',' '\t' > ${RESULTS_DIR}/somatic_${SAMPLE}.tsv
tail -n +2 somatic_${SAMPLE}.csv | tr ',' '\t' >> ${RESULTS_DIR}/somatic_${SAMPLE}.tsv
echo "Somatic true positives formatted for SigProfiler script"
# cd $RESULTS_DIR
# rm -r Scan2_Results_${SAMPLE}
echo "### Analyzing Scan2 mutational rates and true positives ### - END: $(date)"

# echo "### Computing mutational signature with SigProfiler ### - START: $(date)"
# srun ${SCRIPT_DIR}/SigProfiler.sh --project $PROJECT \
#     --script_dir $SCRIPT_DIR --results_dir $RESULTS_DIR \
#     --tsv germline_${SAMPLE}.tsv \
#     ${OPTIONS[@]}
# echo "Germline true positives mutational signatures done"
# srun ${SCRIPT_DIR}/SigProfiler.sh --project $PROJECT \
#     --script_dir $SCRIPT_DIR --results_dir $RESULTS_DIR \
#     --tsv somatic_${SAMPLE}.tsv \
#     ${OPTIONS[@]}
# echo "Somatic true positives mutational signatures done"
# echo "### Computing mutational signature with SigProfiler ### - END: $(date)"

rm -rf $SCRATCH/$PROJECT/tmp*
echo results directory is $RESULTS_DIR
echo final directory is $FINAL_DIR
 
rsync -a $SCRATCH/$PROJECT/* $FINAL_DIR
 
 
echo "### GATK step 3 - Processing variants ### - END: $(date)" >> $PIPELINE_STATUS

echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"
