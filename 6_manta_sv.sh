#!/bin/bash
#
#SBATCH --job-name=manta_sv
#SBATCH --cpus-per-task=6
#SBATCH --nodes=1
#SBATCH --time=6-23:00:00
#SBATCH --partition=cgawad
#SBATCH --mem=90G

SAMPLE_STRING=$1
SAMPLE_ARRAY=( $(echo ${SAMPLE_STRING} | sed 's/:/ /g') )
SAMPLE=${SAMPLE_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}
REF_FASTA=$2
RESULTS_DIR=$3
FINAL_DIR=$4

ml purge
ml system xz/5.2.3
ml curl/7.54.0
ml php/7.3.0 gsl/2.3 R/4.0.2 biology bedtools/2.27.1 samtools/1.8 htslib/1.8
ml java/1.8.0_131
export R_LIBS="/home/groups/cgawad/R_LIBS"

export manta=/oak/stanford/groups/cgawad/Sequencing_Analysis_Tools/manta-1.6.0.centos6_x86_64/bin

#this isn't gonna work, gotta do one manta call for somatic, specifying --normalBam and --tumorBam, and one manta call for germline which is the same as what ur doing, can use normal_sample_name to figure out normal one, idk what best method for the others is, may want to do a step 6 instead and pass bams in yeah i think that works better

cd $RESULTS_DIR

if [ -z $NORMAL_SAMPLE_NAME]; then
	#ls "*.recalibrated_realigned_deduped_sorted.bam" | sed 's/^/--bam /' | tr '\n' ' ' | sed 's/ *$//' > bam_list

	input=$SAMPLE
	echo BAMs = ${input}
	echo running manta
	$manta/configManta.py --bam $input --referenceFasta $REF_FASTA --runDir $RESULTS_DIR --callRegions $manta/regions.bed.gz --outputContig
	./runWorkflow.py
	echo manta finished running
	mv results Manta_SV_Calls
	echo cleaning up and copying back files to oak
elif [[ ${SAMPLE} == ${NORMAL_SAMPLE_NAME}"*" ]]; then
	input="${RESULTS_DIR}${SAMPLE}"
        echo BAMs = ${input}
        echo running manta
        $manta/configManta.py --bam $input --referenceFasta $REF_FASTA --runDir $RESULTS_DIR --callRegions $manta/regions.bed.gz --outputContig
        ./runWorkflow.py
        echo manta finished running
        mv results Manta_SV_Calls
        echo cleaning up and copying back files to oak
else
	tumorBam="${RESULTS_DIR}${SAMPLE}"
	normalBam="${RESULTS_DIR}${NORMAL_SAMPLE_NAME}.realigned_deduped_sorted.bam"
	$manta/configManta.py  \
--normalBam $normalBam \
--tumorBam $tumorBam \
--referenceFasta $REF_FASTA \
--runDir $RESULTS_DIR \
--callRegions $manta/regions.bed.gz

fi

ml purge
ml system gsl/2.3 poppler/0.47.0
ml devel php R/4.0.2 biology bedtools/2.30.0 samtools/1.6 gatk/4.1.4.1 bedtools/2.27.1 samtools/1.8 vcftools/0.1.15
ml java/1.8.0_131 perl/5.26.0 python/3.6.1

mkdir SigProfiler_Germline_PDFs

find *_SigProfiler_Results -name '*pdf' -exec mv -t `pwd`/SigProfiler_Germline_PDFs {} +
pdfunite ./SigProfiler_Germline_PDFs/*.pdf ./SigProfiler_Germline_PDFs/01_Combined_Germline_Sigprofiler.pdf

find ./ -maxdepth 1 \( -name "*.pdf" ! -name "01_Com*" \) -exec mv {} `pwd`/*Multiple_Metric_Files \;
pdfunite `pwd`/*Multiple_Metric_Files/*.pdf `pwd`/01_Combined_Metric_Plots.pdf

mv ./SigProfiler_Germline_PDFs/01_Combined_Germline_Sigprofiler.pdf `pwd`

#calculate and combine persent of regions covered
cd $RESULTS_DIR

zcat `pwd`/Mosdepth_Results/*micro*thresholds.bed.gz | head -n1 | cut -f5- | sed "s/^/Sample\tRegion\t/g" > `pwd`/Mosdepth_Results/mos_header

cd Mosdepth_Results

ls *thresholds | parallel 'cat {} | sed "s/^/{}\t/g" | sed "s/.thresholds//g" | sed "s/\./\t/" ' > 01.Combined_Mosdepth_Region_Percent_pre.tsv

cat mos_header 01.Combined_Mosdepth_Region_Percent_pre.tsv > 01.Combined_Mosdepth_Region_Percent.tsv

mv 01.Combined_Mosdepth_Region_Percent.tsv ..

cd $RESULTS_DIR

# calculate variant class count for germline, somatic, and somatic clonal
cut -f4,5,115,119 *extract_snp.hg38_multianno.final.tsv | grep -E '0/1|1\|1|1/1|0\|1' | cut -f1-3 | sort | uniq -c | sort -k4,4 -k1,1nr | grep -v "*" > 01.germline.merged.variant_class_count.tsv
grep PASS *svc_merged_extract_snp.hg38_multianno.tsv | cut -f4,5,124,140 | grep -E '0/1|1\|1|1/1|0\|1' | cut -f1-3 | sort | uniq -c | sort -k4,4 -k1,1nr | grep -v "*" > 01.somatic.merged.variant_class_count.tsv
cut -f4,5,115,119 01_final_clonal_somatic_calls.tsv | grep -E '0/1|1\|1|1/1|0\|1' | cut -f1-3 | sort | uniq -c | sort -k4,4 -k1,1nr | grep -v "*" > 01.somatic.clonal.merged.variant_class_count.tsv

rm -rf $RESULTS_DIR/tmp*
echo "results directory is ${RESULTS_DIR}"
echo "final directory is ${FINAL_DIR}"

rm -rf $RESULTS_DIR/*output
mkdir -p $FINAL_DIR
rsync -a $RESULTS_DIR/* $FINAL_DIR

echo "current directory is `pwd`"
#rm -rf $RESULTS_DIR

echo "### Manta SV done  ###"
