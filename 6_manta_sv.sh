#!/bin/bash
#
#SBATCH --job-name=manta_sv
#SBATCH --cpus-per-task=6
#SBATCH --nodes=1
#SBATCH --time=95:00:00
#SBATCH --partition=cgawad
#SBATCH --mem=90G

SAMPLE_STRING=$1
SAMPLE_ARRAY=( $(echo ${SAMPLE_STRING} | sed 's/:/ /g') )
SAMPLE=${SAMPLE_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}
REF_FASTA=$2
RESULTS_DIR=$3
FINAL_DIR=$4

#ml biology
#ml samtools
#ml R/3.4.0
#ml system
#ml java
#ml xz


ml purge
ml system xz/5.2.3
ml curl/7.81.0
ml php/7.3.0 ghostscript/9.53.2 gsl/2.3 R/4.0.2 biology bedtools/2.27.1 samtools/1.8 htslib/1.8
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

gs -dNOPAUSE -sDEVICE=pdfwrite -sOUTPUTFILE=Combined_Metric_Plots1.pdf -dBATCH *.pdf
gs -dNOPAUSE -sDEVICE=pdfwrite -sOUTPUTFILE=Combined_Metric_Plots2.pdf -dBATCH ./*_Multiple_Metric_*/*.pdf
gs -dNOPAUSE -sDEVICE=pdfwrite -sOUTPUTFILE=01_Combined_Metric_Plots.pdf -dBATCH Combined_Metric_Plots*.pdf

gs -dNOPAUSE -sDEVICE=pdfwrite -sOUTPUTFILE=01_Combined_CNV_Plots.pdf -dBATCH ./*Ginkgo*/*CN.pdf
#cp 01_Combined_CNV_Plots.pdf ..
rm -rf *output
mkdir -p $FINAL_DIR
rsync -a * $FINAL_DIR
`pwd`
rm -rf `pwd`

#rsync -a $RESULTS_DIR $FINAL_DIR/

echo "### Manta SV done  ###"
