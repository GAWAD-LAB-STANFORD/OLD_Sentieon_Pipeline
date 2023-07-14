#!/bin/bash

#SBATCH --job-name=step5_annvoar
#SBATCH --cpus-per-task=8
#SBATCH --nodes=1
#SBATCH --time=1-00:00:00
#SBATCH --partition=cgawad
#SBATCH --mem=180G

set -x 

echo "### Annotating SNPs and Indels ###: $(date)"
ml purge
ml gsl/2.3
ml java/1.8.0_131 perl/5.26.0 biology gatk/4.1.4.1 bedtools samtools/1.8 vcftools/0.1.15
#export R_LIBS="/home/groups/cgawad/R_libs"
ml python/3.6.1 system ghostscript/9.53.2
ml math py-numpy/1.19.2_py36 py-pandas/1.0.3_py36
ml R/4.2
export PATH=${PYTHON_LIBS}:$PATH
export PYTHONPATH=${PYTHON_LIBS_SITE_PACKAGES}:$PYTHONPATH

echo python libs is ${PYTHON_LIBS}
echo python libs site packages is ${PYTHON_LIBS_SITE_PACKAGES}

SAMPLE_STRING=$1
SAMPLE_ARRAY=( $(echo ${SAMPLE_STRING} | sed 's/:/ /g') )
TRANCHE=$2
PIPELINE_DIR=$3
ANNOVAR_GENOME_VERSION=$4
ANNOVAR_DIR=$5
TOOLS_DIR=$6
RESULTS_DIR=$7
STD_ERR_OUT_DIR=$8
REFERENCE_DIR=$9
TARGETED=${10}
REF_FASTA=${11}
NORMAL_SAMPLE_NAME=${12}
EMAIL=${13}

if [ -z $TARGETED ]; then
	TARGETED=0
fi

	if [[ $EMAIL -eq 1 ]]; then
                # Email the user when the job is started if --email flag was set in submit_all
        echo "Scan2 job for ${PROJECT} has started, with job name: ${SLURM_JOB_NAME}, start time: ${SLURM_JOB_START_TIME}. Please see ${PROJECT} folders std_err_out folder for more details. " | mailx -s "Scan2 job for ${PROJECT}:${SLURM_JOB_ID} has started" "${USER}@stanford.edu"
        fi


SAMPLE=${SAMPLE_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}

echo "${SLURM_ARRAY_TASK_ID} is the task id"
echo "${SAMPLE_STRING} is the sample string"
echo "${SAMPLE} is the sample"
echo "${RESULTS_DIR} is the results_dir"

HAPMAP_VCF="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/hapmap_3.3.hg38.vcf.gz"
OMNI_VCF="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/1000G_omni2.5.hg38.vcf.gz"
ONEKG_VCF="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/1000G_phase1.snps.high_confidence.hg38.vcf.gz"
DBSNP_VCF="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.dbsnp138.vcf.gz"
MILLS_VCF="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
AXIOM_VCF="${REFERENCE_DIR}/GATK_Resource_Bundle_hg38/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz"
SNP_PREFIX=${SAMPLE%.vcf.gz}
VCF_FILE="${RESULTS_DIR}/${SAMPLE}"
SCRIPT_DIR="${PIPELINE_DIR}/scripts"

#This is a text file containing blacklisted mutations, edit this text file not stuff here to add or remove from blacklist
#Note I used wildcard with the text in this file, so make sure to be specific with your genes or be ready for classes
#of genes to be removed from the resulting tsv file.
BLACK_LIST="${PIPELINE_DIR}/mutation_blacklist.txt"

mkdir -p $RESULTS_DIR
cd $RESULTS_DIR

INDEL_PREFIX=${SNP_PREFIX}"_indel"


#TODO-One of these steps may be labeling mutations as germline mutations in the somatic called file, may need to edit this if still getting 
#Pretty sure somatic mutations are being labeled as coming from normal sample, despite normal sample not having mutations in its file
#hopefully can just remove the rows labeled as normal sample and should be all good

mkdir -p `pwd`/tmp7
mkdir -p `pwd`/tmp8
mkdir -p `pwd`/tmp9
mkdir -p `pwd`/tmp10

#if [ "$PANEL_BED" = "0" ]; then
    #SNP_PREFIX="${PROJECT}.merged.snp_vqsr.snp_only"
    #INDEL_PREFIX="${PROJECT}.merged.indel_vqsr.indel_only"
#fi

    if [ $TARGETED -eq 1 ]; then
        echo "### Running VQSR on SNPs and Indels ### - START: $(date)"

		#the USER ERROR that is raised here is perplexing but doesn't seem to stop from generating an output vcf file 

        gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx16G -Xms16G -Djava.io.tmpdir=`pwd`/tmp7" VariantRecalibrator \
            -V $VCF_FILE -O ${SNP_PREFIX}.merged.snp.recal \
            --tranches-file ${SNP_PREFIX}.merged.snp.recal.tranches \
            --resource:hapmap,known=false,training=true,truth=true,prior=15.0 $HAPMAP_VCF \
            --resource:omni,known=false,training=true,truth=true,prior=12.0 $OMNI_VCF \
            --resource:1000G,known=false,training=true,truth=true,prior=10.0 $ONEKG_VCF \
            --resource:dbsnp,known=true,training=false,truth=false,prior=7.0 $DBSNP_VCF \
            -an QD -an FS -an SOR -an MQ -an MQRankSum -an ReadPosRankSum --mode SNP \
            -tranche 100.0 -tranche 99.95 -tranche 99.9 \
    	    -tranche 99.5 -tranche 99.0 -tranche 97.0 -tranche 96.0 \
  	    -tranche 95.0 -tranche 94.0 -tranche 93.5 -tranche 93.0 \
  	    -tranche 92.0 -tranche 91.0 -tranche 90.0 \
            --max-gaussians 4 -R $REF_FASTA #--rscript-file "${SNP_PREFIX}.merged.snp.recal_plots.R"

	 gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx16G -Xms16G -Djava.io.tmpdir=`pwd`/tmp8" VariantRecalibrator \
            -V $VCF_FILE -O ${INDEL_PREFIX}.merged.indel.recal \
            --tranches-file ${INDEL_PREFIX}.merged.indel.recal.tranches \
            --resource:mills,known=false,training=true,truth=true,prior=12.0 $MILLS_VCF \
            --resource:axiomPoly,known=false,training=true,truth=false,prior=10 $AXIOM_VCF \
            --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 $DBSNP_VCF \
            -an QD -an FS -an SOR -an ReadPosRankSum -an MQRankSum --mode INDEL \
            -tranche 100.0 -tranche 99.95 -tranche 99.9 \
      	    -tranche 99.5 -tranche 99.0 -tranche 97.0 -tranche 96.0 \
 	    -tranche 95.0 -tranche 94.0 -tranche 93.5 -tranche 93.0 \
 	    -tranche 92.0 -tranche 91.0 -tranche 90.0 \
            --max-gaussians 4 -R $REF_FASTA \
            #--rscript-file "${SNP_PREFIX}.merged.indel.recal_plots.R"

     echo "### Running VQSR on SNPs and Indels ### - END: $(date)"

    else
        echo "### Running VQSR on SNPs and Indels ### - START: $(date)"

        gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx16G -Xms16G -Djava.io.tmpdir=`pwd`/tmp7" VariantRecalibrator \
            -V $VCF_FILE -O ${SNP_PREFIX}.merged.snp.recal \
            --tranches-file ${SNP_PREFIX}.merged.snp.recal.tranches \
            --resource:hapmap,known=false,training=true,truth=true,prior=15.0 $HAPMAP_VCF \
            --resource:omni,known=false,training=true,truth=true,prior=12.0 $OMNI_VCF \
            --resource:1000G,known=false,training=true,truth=true,prior=10.0 $ONEKG_VCF \
            --resource:dbsnp,known=true,training=false,truth=false,prior=7.0 $DBSNP_VCF \
            -an QD -an DP -an FS -an SOR -an MQ -an MQRankSum -an ReadPosRankSum --mode SNP \
	    -tranche 100.0 -tranche 99.95 -tranche 99.9 \
            -tranche 99.5 -tranche 99.0 -tranche 97.0 -tranche 96.0 \
            -tranche 95.0 -tranche 94.0 -tranche 93.5 -tranche 93.0 \
            -tranche 92.0 -tranche 91.0 -tranche 90.0 \
            --max-gaussians 4 -R $REF_FASTA #--rscript-file "${SNP_PREFIX}.merged.snp.recal_plots.R"

        gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx16G -Xms16G -Djava.io.tmpdir=`pwd`/tmp8" VariantRecalibrator \
            -V $VCF_FILE -O ${INDEL_PREFIX}.merged.indel.recal \
            --tranches-file ${INDEL_PREFIX}.merged.indel.recal.tranches \
            --resource:mills,known=false,training=true,truth=true,prior=12.0 $MILLS_VCF \
            --resource:axiomPoly,known=false,training=true,truth=false,prior=10 $AXIOM_VCF \
            --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 $DBSNP_VCF \
            -an QD -an DP -an FS -an SOR -an ReadPosRankSum -an MQRankSum --mode INDEL \
	    -tranche 100.0 -tranche 99.95 -tranche 99.9 \
            -tranche 99.5 -tranche 99.0 -tranche 97.0 -tranche 96.0 \
            -tranche 95.0 -tranche 94.0 -tranche 93.5 -tranche 93.0 \
            -tranche 92.0 -tranche 91.0 -tranche 90.0 \
            --max-gaussians 4 -R $REF_FASTA \
            #--rscript-file "${SNP_PREFIX}.merged.indel.recal_plots.R"

        echo "### Running VQSR on SNPs and Indels ### - END: $(date)"
    fi

    echo "### Applying VQSR to SNPs and Indels ### - START: $(date)"

#SNP_PREFIX="${PROJECT}.merged.snp_only"
#INDEL_PREFIX="${PROJECT}.merged.indel_only"


if [ -s ${PROJECT}.merged.indel.recal.tranches ]; then

      gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx16G -Xms16G -Djava.io.tmpdir=`pwd`/tmp9" ApplyVQSR \
        -R $REF_FASTA -V $VCF_FILE -O ${SNP_PREFIX}.merged.indel_vqsr.vcf.gz \
        --ts-filter-level $TRANCHE --tranches-file ${SNP_PREFIX}.merged.indel.recal.tranches \
        --recal-file ${INDEL_PREFIX}.merged.indel.recal -mode INDEL

else

 echo "Not enough Indels to Perform VQSR" >> $PIPELINE_STATUS
        cp  $VCF_FILE ${SNP_PREFIX}.merged.indel_vqsr.vcf.gz
        tabix ${SNP_PREFIX}.merged.indel_vqsr.vcf.gz

fi


if [ -s ${SNP_PREFIX}.merged.snp.recal.tranches ]; then


 gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx4G -Xms4G -Djava.io.tmpdir=`pwd`/tmp10" ApplyVQSR \
        -R $REF_FASTA -V $VCF_FILE -O ${SNP_PREFIX}.merged.snp_vqsr.vcf.gz \
        --ts-filter-level $TRANCHE --tranches-file ${SNP_PREFIX}.merged.snp.recal.tranches \
        --recal-file ${SNP_PREFIX}.merged.snp.recal -mode SNP

else

    echo "Not enough data, skipping SNP VQSR" >> $PIPELINE_STATUS
	cp $VCF_FILE ${SNP_PREFIX}.merged.snp_vqsr.vcf.gz
        tabix ${SNP_PREFIX}.merged.snp_vqsr.vcf.gz

fi


	echo "Indel VQSR Successfully Completed" >> $PIPELINE_STATUS
        echo "### Applying VQSR to SNPs and Indels ### - END: $(date)"


    echo "### Extracting SNPs and Indels ### - START: $(date)"
    SNP_EXTRACT=${SNP_PREFIX}_extract_snp
    INDEL_EXTRACT=${SNP_PREFIX}_extract_indel
    
	#entries get lost at this command for only porteus
	#--java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=2 -Xmx8G -Xms8G" <- removed this option from select variants in case this was causing the truncated file
	gatk  SelectVariants \
        -R $REF_FASTA -V ${SNP_PREFIX}.merged.snp_vqsr.vcf.gz \
        -O "${SNP_EXTRACT}.vcf.gz" -select-type SNP

    gatk SelectVariants \
        -R $REF_FASTA -V ${SNP_PREFIX}.merged.indel_vqsr.vcf.gz \
        -O "${INDEL_EXTRACT}.vcf.gz" -select-type INDEL
    echo "### Extracting SNPs and Indels ### - END: $(date)"

    echo "### Extracting SNPs and Indels ### - END: $(date)"
#For some files, after SNP_EXTRACT the resulting file has lost all chromosomes besides 1st one, which seems to mean that it simply isnt scannign passed some variant for these files




SNP_EXTRACT=${SNP_PREFIX}_extract_snp
INDEL_EXTRACT=${SNP_PREFIX}_extract_indel

perl ${ANNOVAR_DIR}/table_annovar.pl ${SNP_EXTRACT}.vcf.gz -vcfinput -operation g,f,f,f,f,f,f \
    ${ANNOVAR_DIR}/humandb -buildver $ANNOVAR_GENOME_VERSION \
    -out ${SNP_EXTRACT} -nastring . -remove -otherinfo \
    -protocol refGene,avsnp150,dbnsfp35c,clinvar_20221231,cosmic91_coding,cosmic91_noncoding,gnomad211_exome



perl ${ANNOVAR_DIR}/table_annovar.pl ${INDEL_EXTRACT}.vcf.gz -vcfinput -operation g,f,f,f,f,f,f \
    ${ANNOVAR_DIR}/humandb -buildver $ANNOVAR_GENOME_VERSION \
    -out ${INDEL_EXTRACT} -nastring . -remove -otherinfo \
    -protocol refGene,avsnp150,dbnsfp35c,clinvar_20221231,cosmic91_coding,cosmic91_noncoding,gnomad211_exome



bgzip ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.vcf

tabix ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.vcf.gz

bgzip ${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.vcf

tabix ${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.vcf.gz
echo "### Annotating SNPs and Indels ###"

echo "### Convert annotated VCF to TSV ###"
${TOOLS_DIR}/vcflib/bin/vcf2tsv \
    -g ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.vcf.gz > \
    ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv

${TOOLS_DIR}/vcflib/bin/vcf2tsv \
    -g ${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.vcf.gz > \
    ${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv


#sed -i "s/#CHROM/CHROM/" ${SNP_PREFIX}.${ANNOVAR_GENOME_VERSION}_multianno.temp.tsv
#${TOOLS_DIR}/vcflib/bin/vcf2tsv \
#    -g ${INDEL_PREFIX}.${ANNOVAR_GENOME_VERSION}_multianno.vcf.gz > \
#    ${INDEL_PREFIX}.${ANNOVAR_GENOME_VERSION}_multianno.temp.tsv
#sed -i "s/#CHROM/CHROM/" ${INDEL_PREFIX}.${ANNOVAR_GENOME_VERSION}_multianno.temp.tsv

echo "### Convert annotated VCF to TSV ###"

echo "### Recalculate VAF ###"


#ml python/3.6.1
#ml math py-numpy/1.19.2_py36 py-pandas/1.0.3_py36
#ml py-pandas/1.0.3_py36
#ml java/1.8.0_131
export PATH=${PYTHON_LIBS}:$PATH
export PYTHONPATH=${PYTHON_LIBS_SITE_PACKAGES}:$PYTHONPATH

## this was a workaround to calculate the VAF we wanted in the old script, leaving it in for posterity but prob not exactly what you want now
## now tho we'll want a way to calculate VAF probably right? currently this pipeline doesn't do that for you
#python3 ${SCRIPT_DIR}/split_add_VAF.py \
#    -i ${RESULTS_DIR}/${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv \
#    -o ${RESULTS_DIR}/${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.final.tsv
#
#python3 ${SCRIPT_DIR}/split_add_VAF.py \
#    -i ${RESULTS_DIR}/${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv \
#    -o ${RESULTS_DIR}/${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.final.tsv
#
rm ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.temp.tsv
rm ${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.temp.tsv
echo "### Recalculate VAF ###"

echo "### Computing mutational signature with SigProfiler ###"
OPTIONS=()
if [ "$GENOME_VERSION" = "b37" ]; then
    OPTIONS+=( "--b37" )
fi

#ml system ghostscript

#PROJECT="EEG_project"

#ml system ghostscript

#if [ -f 01_Ginko_CNV.pdf ]; then
#	mv 01_Ginko_CNV.pdf 01_${PROJECT}_Ginko_CNV
#fi

#gs -dNOPAUSE -sDEVICE=pdfwrite -sOUTPUTFILE=01_Combined_CNV_Plots.pdf -dBATCH *CN.pdf

#if [ -f 01_${PROJECT}_Ginko_CNV ]; then
#        mv 01_${PROJECT}_Ginko_CNV 01_${PROJECT}_Ginko_CNV.pdf
#fi

SNP_EXTRACT=${SNP_PREFIX}_extract_snp
    INDEL_EXTRACT=${SNP_PREFIX}_extract_indel

sed -i "s/#CHROM/CHROM/" ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv
sed -i "s/#CHROM/CHROM/" ${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv
#PROJECT="EEG_project"


if [[ ${SAMPLE} != *"joint_germline"* ]]; then
	ml math py-numpy/1.19.2_py36
	ml py-pandas/1.0.3_py36
	python3 ${SCRIPT_DIR}/remove_control_rows.py \
	    -d ${RESULTS_DIR}/${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv \
	    -p ${RESULTS_DIR}/${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.no_germline.tsv \
	    -n ${NORMAL_SAMPLE_NAME}

	python3 ${SCRIPT_DIR}/remove_control_rows.py \
            -d ${RESULTS_DIR}/${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.tsv \
            -p ${RESULTS_DIR}/${INDEL_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.no_germline.tsv \
            -n ${NORMAL_SAMPLE_NAME}


fi


srun -e ${STD_ERR_OUT_DIR}/%A_%x.err -o ${STD_ERR_OUT_DIR}/%A_%x.out \
    ${SCRIPT_DIR}/SigProfiler.sh --project "all_non_germline_calls" \
    --tsv ${SNP_EXTRACT}.${ANNOVAR_GENOME_VERSION}_multianno.no_germline.tsv \
    --script_dir ${SCRIPT_DIR} --results_dir ${RESULTS_DIR} ${OPTIONS[@]}
# rm -rf $SCRATCH/$SLURM_JOB_ID


if [ "$PANEL_BED" = "0" ]; then

    rm ${PROJECT}.merged.snp.recal ${PROJECT}.merged.snp.recal.idx
    rm ${PROJECT}.merged.indel.recal ${PROJECT}.merged.indel.recal.idx
    rm ${PROJECT}.merged.snp_vqsr.vcf.gz* ${PROJECT}.merged.indel_vqsr.vcf.gz*
    rm ${SNP_PREFIX}.avinput ${INDEL_PREFIX}.avinput
else
    rm ${SNP_PREFIX}.avinput ${INDEL_PREFIX}.avinput
fi


##### filter for final somatic calls

###functions###

make_unique_col_names(){
	#takes a *text file* with the header and replaces
    #all non-unique occurences of a word with
	#a unique version
	local header=$1
	local counter=1
	local stack=()
	sed 's/\t/\n/g' $header > temp_header.tsv
    cat temp_header.tsv > temp_tracker.tsv
	while IFS="" read -r p || [ -n "$p" ]
		do
		  line=$( (printf '%s\n' "$p") )
		  sed "s/$line//" temp_tracker.tsv > temp_tracker.tsv 
		  if [ grep temp_tracker.tsv $line ]; then
			sed "s/$line/${line}.${counter}/"
			let "counter+=1"
		  fi
		done < new_header.tsv
	
}

### Pull out sites from somatic file with 10 reads and AF>0.4
VAF_COL_NUM=$( ($PIPELINE_DIR/colnum.sh *_svc_merged_extract_snp.hg38_multianno.no_germline.tsv AF.1) )
DP_COL_NUM=$( ($PIPELINE_DIR/colnum.sh *_svc_merged_extract_snp.hg38_multianno.no_germline.tsv AFDP) )

echo VAF col number is ${VAF_COL_NUM}

#awk '$126>0.4 && $127>9' *_svc_merged_extract_snp.hg38_multianno.tsv | cut -f1-5  | sort > candidates

awk -v VAF="$VAF_COL_NUM" -v DP="$DP_COL_NUM" '$VAF>0.4 && $DP>9' *_svc_merged_extract_snp.hg38_multianno.no_germline.tsv | cut -f1-5  | sort > candidates

#this only pulls snp's is that okay?
## pull Mutect calls out of GATK file
grep -f candidates *_joint_germline_merged_extract_snp.hg38_multianno.tsv > 01_all_snv_variants.tsv

head -n 1 *_joint_germline_merged_extract_snp.hg38_multianno.tsv > 01_all_somatic_snvs_head.tsv
cat 01_all_somatic_snvs_head.tsv 01_all_snv_variants.tsv > 01_all_somatic_snvs.tsv

## find sites with >1 sample called
awk '$119 == "0/1" || $119 == "1/1"' 01_all_somatic_snvs.tsv | cut -f1-5 | sort | uniq -c | awk '$1>1' | cut -c9- | sort > multiple_cells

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
cat header final_clonal_somatic_calls_pre.tsv >  01_final_clonal_somatic_snvs.tsv
cat 01_final_clonal_somatic_snvs.tsv > no_black_list_clonal_snvs.tsv

## remove mutations from blacklist
#looks like this black listing thing is completley broken 
input_file="01_final_clonal_somatic_snvs.tsv"
filter_file=$BLACK_LIST
while IFS= read -r value
do
  if [[ ! -z "$value" ]]; then
      awk -v filter_value="$value" '!(($49 ~ ("^" filter_value)))' "$input_file" > tmp_snvs.txt
        fi
        done < "$filter_file"
mv tmp_snvs.txt 01_black_listed_final_clonal_somatic_snvs.tsv

##### filter for final indel somatic calls
### Pull out sites from somatic file with 10 reads and AF>0.4

INDEL_VAF_COL_NUM=$( ($PIPELINE_DIR/colnum.sh *_svc_merged_extract_indel.hg38_multianno.no_germline.tsv AF.1) ) 
INDEL_DP_COL_NUM=$( ($PIPELINE_DIR/colnum.sh *_svc_merged_extract_indel.hg38_multianno.no_germline.tsv AFDP) ) 

awk -v DP="$INDEL_DP_COL_NUM" -v VAF="$INDEL_VAF_COL_NUM" '$VAF>0.4 && $DP>9' *_svc_merged_extract_indel.hg38_multianno.no_germline.tsv | cut -f1-5  | sort > indel_candidates
## pull Mutect calls out of GATK file
grep -f indel_candidates *_joint_germline_merged_extract_indel.hg38_multianno.tsv > all_indel_variants.tsv

head -n 1 *_joint_germline_merged_extract_indel.hg38_multianno.tsv > 01_all_somatic_indels.tsv
cat all_indel_variants.tsv >> 01_all_somatic_indels.tsv

## find sites with >1 sample called
awk '$114 == "0/1" || $114 == "1/1"' all_indel_variants.tsv | cut -f1-5 | sort | uniq -c | awk '$1>1' | cut -c9- | sort > multiple_indel_cells
## pull out calls with >1 sample called
##DP FOR INDELS IS col 112, but for SNPs its 117, 
grep -f multiple_indel_cells all_indel_variants.tsv > indel_candidates.tsv
## calculate allele frequency for each call, 
## SNPS: 116=AD, 117=DP, 118=GQ
##INDELS: 111=AD, 112=DP, 113=GQ
## awk '{gsub(",","\t",$116)}1' candidates.tsv | sed 's/ /\t/g' | awk '{gsub("0","0.000001",$117)}1' | sed 's/ /\t/g' | awk '$118=$117/($116+$117)' | sed 's/ /\t/g' | awk '$123 = $1"_"$2"_"$3"_"$4"_"$5' | sed 's/ /\t/g'  > all_variants_AF.tsv 
awk '{gsub(",","\t",$111)}1' indel_candidates.tsv | sed 's/ /\t/g' | awk '{gsub("0","0.000001",$112)}1' | sed 's/ /\t/g' | awk '$113=$112/($111+$112)' | sed 's/ /\t/g' | awk '$118 = $1"_"$2"_"$3"_"$4"_"$5' | sed 's/ /\t/g'  > all_indels_AF.tsv

## calculate average allele frequency by location and base change
awk '$115 == "0/1" || $115 == "1/1"' all_indels_AF.tsv | sed 's/ /\t/g' | awk '{seen[$118]+=$113; count[$118]++} END{for (x in seen)print x, seen[x]/count[x]}' | sed 's/ /\t/g' > clonal_indel_calls_pre.tsv
## keep calls with average AF > 0.4 in called cells
awk '$2 > 0.4' clonal_indel_calls_pre.tsv | cut -f1 | sed 's/_/\t/g' > final_indel_sites
## pull out those sites and keep GATK pass
## There's no PASS in the file? did VQSR not get performed on it?
#grep -f final_indel_sites *_joint_germline_merged_extract_indel.hg38_multianno.tsv | grep PASS > final_clonal_indel_calls_pre.tsv
grep -f final_indel_sites *_joint_germline_merged_extract_indel.hg38_multianno.tsv > final_clonal_indel_calls_pre.tsv
## add back header
head -n1 *_joint_germline_merged_extract_indel.hg38_multianno.tsv > indel_header
cat indel_header final_clonal_indel_calls_pre.tsv >  01_final_clonal_indel_calls.tsv

cp 01_final_clonal_indel_calls.tsv no_black_list_clonal_indels.tsv

input_file="01_final_clonal_indel_calls.tsv"
filter_file=$BLACK_LIST
while IFS= read -r value
do
  if [[ ! -z "$value" ]]; then
      awk -v filter_value="$value" '!(($48 ~ ("^" filter_value)))' "$input_file" > tmp_indels.txt
        fi
        done < "$filter_file"

mv tmp_indels.txt 01_final_clonal_indel_calls.tsv

cat final_clonal_* > 01_final_clonal_snp_indel_calls.tsv

C_TSV_NAME="All_somatic_calls"

sbatch -c 2 --mem=32G -p cgawad --time=24:00:00 -e $STD_ERR_OUT_DIR/%A_${TSV_NAME}_sigprofile_%x.err -o $STD_ERR_OUT_DIR/%A_${TSV_NAME}_sigprofile_%x.out ${SCRIPT_DIR}/Scan2_SigProfiler.sh --tsv 01_final_clonal_somatic_snvs.tsv --script_dir ${SCRIPT_DIR} --results_dir ${RESULTS_DIR} --project ${C_TSV_NAME}

awk '$126>0.4 && $127>9' *_svc_merged_extract_snp.hg38_multianno.tsv | cut -f1-5  | sort > nc_candidates

#wait why do we need this step?
grep -f nc_candidates *_joint_germline_merged_extract_snp.hg38_multianno.tsv > all_nc_variants.tsv

## generate a non clonal calls file
awk '$119 == "0/1" || $119 == "1/1"' all_nc_variants.tsv | cut -f1-5 | sort | uniq -c | awk '$1==1' | cut -c9- | sort > one_cell

grep -f one_cell all_nc_variants.tsv > non_clonal_candidates.tsv

## calculate allele frequency for each call
awk '{gsub(",","\t",$116)}1' non_clonal_candidates.tsv | sed 's/ /\t/g' | awk '{gsub("0","0.000001",$117)}1' | sed 's/ /\t/g' | awk '$118=$117/($116+$117)' | sed 's/ /\t/g' | awk '$123 = $1"_"$2"_"$3"_"$4"_"$5' | sed 's/ /\t/g'  > nc_all_variants_AF.tsv

## calculate average allele frequency by location and base change
awk '$120 == "0/1" || $120 == "1/1"' nc_all_variants_AF.tsv | sed 's/ /\t/g' | awk '{seen[$123]+=$118; count[$123]++} END{for (x in seen)print x, seen[x]/count[x]}' | sed 's/ /\t/g' > non_clonal_calls_pre.tsv

## keep calls with average AF > 0.4 in called cells
awk '$2 > 0.4' non_clonal_calls_pre.tsv | cut -f1 | sed 's/_/\t/g' > nc_final_sites

## pull out those sites and keep GATK pass
grep -f nc_final_sites *_joint_germline_merged_extract_snp.hg38_multianno.tsv | grep PASS > final_non_clonal_somatic_calls_pre.tsv

## add back header
head -n1 *_joint_germline_merged_extract_snp.hg38_multianno.tsv > header
cat header final_non_clonal_somatic_calls_pre.tsv >  01_final_non_clonal_somatic_snvs.tsv


NC_TSV_NAME="non_clonal_calls"

sbatch -c 2 --mem=32G -p cgawad --time=24:00:00 -e $STD_ERR_OUT_DIR/%A_${TSV_NAME}_sigprofile_%x.err -o $STD_ERR_OUT_DIR/%A_${TSV_NAME}_sigprofile_%x.out ${SCRIPT_DIR}/Scan2_SigProfiler.sh --tsv 01_final_non_clonal_somatic_snvs.tsv --script_dir ${SCRIPT_DIR} --results_dir ${RESULTS_DIR} --project ${NC_TSV_NAME}


## generate a file with all MUTECT calls but quality filtered such that user can look at and compare potential germline calls
##currently this awk doesn't work and produces an empty tsv 2/14/2023
#awk '$62 > 40' *_joint_germline_merged_extract_snp.hg38_multianno.tsv > temp_mq40.tsv
#awk '$33 > 0' temp_mq40.tsv > 01_all_mutect_germline_included.tsv


## this file is very big but creates a conveniently named germline file with all mutation calls for the user to look through, might have a
## header missmatch problem tho

cat indel_header > 01_all_germline_snp_indel.tsv 
cat *_joint_germline_merged_extract_*.hg38_multianno.tsv >> 01_all_germline_snp_indel.tsv


####### filter for clonal indels

### Pull out sites from somatic file with 10 reads and AF>0.4
#awk '$126>0.4 && $127>9' *_svc_merged_extract_indel.hg38_multianno.tsv | cut -f1-5  | sort > candidates

## pull Mutect calls out of GATK file
#grep -f candidates *_joint_germline_merged_extract_indel.hg38_multianno.tsv > all_variants.tsv

## find sites with >1 sample called
#awk '$119 == "0/1" || $119 == "1/1"' all_variants.tsv | cut -f1-5 | sort | uniq -c | awk '$1>1' | cut -c9- | sort > multiple_cells

## pull out calls with >1 sample called
#grep -f multiple_cells all_variants.tsv > candidates.tsv

## calculate allele frequency for each call
#awk '{gsub(",","\t",$116)}1' candidates.tsv | sed 's/ /\t/g' | awk '{gsub("0","0.000001",$117)}1' | sed 's/ /\t/g' | awk '$118=$117/($116+$117)' | sed 's/ /\t/g' | awk '$123 = $1"_"$2"_"$3"_"$4"_"$5' | sed 's/ /\t/g'  > all_variants_AF.tsv

## calculate average allele frequency by location and base change
#awk '$120 == "0/1" || $120 == "1/1"' all_variants_AF.tsv | sed 's/ /\t/g' | awk '{seen[$123]+=$118; count[$123]++} END{for (x in seen)print x, seen[x]/count[x]}' | sed 's/ /\t/g' > clonal_calls_pre.tsv

## keep calls with average AF > 0.4 in called cells
#awk '$2 > 0.4' clonal_calls_pre.tsv | cut -f1 | sed 's/_/\t/g' > final_sites

## pull out those sites and keep GATK pass
#grep -f final_sites *_joint_germline_merged_extract_indel.hg38_multianno.tsv | grep PASS > final_clonal_indel_calls_pre.tsv

## add back header
#head -n1 *_joint_germline_merged_extract_snp.hg38_multianno.tsv > header
#cat header final_clonal_somatic_calls_pre.tsv >  01_final_clonal_indel_calls.tsv


I_TSV_NAME="All_indel_calls"

sbatch -c 2 --mem=32G -p cgawad --time=24:00:00 -e $STD_ERR_OUT_DIR/%A_${TSV_NAME}_sigprofile_%x.err -o $STD_ERR_OUT_DIR/%A_${TSV_NAME}_sigprofile_%x.out ${SCRIPT_DIR}/Scan2_SigProfiler.sh --tsv 01_final_clonal_indel_calls.tsv --script_dir ${SCRIPT_DIR} --results_dir ${RESULTS_DIR} --project ${I_TSV_NAME}

grep athogenic *germline_merged_extract*.tsv > known_pathogenic.tsv
#head -n1 *snp*final.tsv > header2
cat header known_pathogenic.tsv > 01_germline_known_pathogenic.tsv

grep athogenic *germline_merged_extract_snp*.tsv > snp_known_pathogenic.tsv
cat header snp_known_pathogenic.tsv > 01_snp_germline_known_pathogenic.tsv

grep athogenic *germline_merged_extract_indel*.tsv > indel_known_pathogenic.tsv
cat indel_header indel_known_pathogenic.tsv > 01_indel_germline_known_pathogenic.tsv

### run deconstructSigs for clonal and non-clonal snv calls, note if something errored in scan2 doing this u have to fix it here too

## load the conda env

source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh

conda deactivate

conda activate /home/groups/cgawad/miniconda3/envs/scan2_sigs 


echo after activating conda, the packages are:
conda list
echo python libs is ${PYTHON_LIBS}
echo python libs site packages is ${PYTHON_LIBS_SITE_PACKAGES}

SIGS_OUTPUTS=$RESULTS_DIR/deconstructSigsOutputs
mkdir -p $SIGS_OUTPUTS

echo making the directories
NON_CLONAL_DS=$SIGS_OUTPUTS/non_clonal_deconstructSigs
CLONAL_DS=$SIGS_OUTPUTS/clonal_deconstructSigs
mkdir -p $NON_CLONAL_DS 
mkdir -p $CLONAL_DS

Rscript --verbose $PIPELINE_DIR/deconstructSigs.R $CLONAL_DS/ $RESULTS_DIR/01_final_clonal_somatic_snvs.tsv > $STD_ERR_OUT_DIR/deconstructSigs_clonal.Rout 2>&1
Rscript --verbose $PIPELINE_DIR/deconstructSigs.R $NON_CLONAL_DS/ $RESULTS_DIR/01_final_non_clonal_somatic_snvs.tsv > $STD_ERR_OUT_DIR/deconstructSigs_nc.Rout 2>&1

#sbatch -c 2 --mem=32G --time=24:00:00 -p cgawad -o "$STD_ERR_OUT_DIR/%A_deconstructSigs_clonal.out" --wrap="Rscript $PIPELINE_DIR/deconstructSigs.R $SIGS_OUTPUTS/ 01_final_clonal_somatic_calls.tsv" 
#mv $SIGS_OUTPUTS/01_combined_stacked_mutsig_plot.pdf $SIGS_OUTPUTS/01_combined_clonal_stacked_mutsig_plot.pdf
#sbatch -c 2 --mem=32G --time=24:00:00 -p cgawad -o "$STD_ERR_OUT_DIR/%A_deconstructSigs_non_clonal.out" --wrap="Rscript $PIPELINE_DIR/deconstructSigs.R $SIGS_OUTPUTS/ 01_final_non_clonal_somatic_calls.tsv"  
#mv $SIGS_OUTPUTS/01_combined_stacked_mutsig_plot.pdf $SIGS_OUTPUTS/01_combined_non_clonal_stacked_mutsig_plot.pdf

## use pdfunite now to merge the graphs

echo pdf uniting
ml system poppler/0.47.0

#pdfunite $SIGS_OUTPUTS/mutsig_plot_bar* $RESULTS_DIR/01_individual_bar_signatures.pdf
pdfunite $CLONAL_DS/mutsig_plot_stacked* $RESULTS_DIR/01_clonal_individual_stacked_signatures.pdf
cp $CLONAL_DS/01_combined*_stacked_mutsig_plot.pdf $RESULTS_DIR/01_clonal_combined_stacked_mutsig_plot.pdf

pdfunite $NON_CLONAL_DS/mutsig_plot_stacked* $RESULTS_DIR/01_non_clonal_individual_stacked_signatures.pdf
cp $NON_CLONAL_DS/01_combined*_stacked_mutsig_plot.pdf $RESULTS_DIR/01_non_clonal_combined_stacked_mutsig_plot.pdf

##get the functional mutations 
grep -E "nonsyn|stop|splic" 01_final_clonal_somatic_snvs.tsv > functional_snvs

#get the header
head -n 1 header > 01_functional_clonal_somatic_snvs.tsv
cat functional_snvs >> 01_functional_clonal_somatic_snvs.tsv


grep -E "insert|delet|frameshift|exonic" 01_final_clonal_indel_calls.tsv > functional_indels
grep -v ncRNA functional_indels > functional_indels2

#get the header
head -n 1 indel_header > 01_functional_clonal_somatic_indels.tsv
cat functional_indels2 >> 01_functional_clonal_somatic_indels.tsv


Rscript --verbose $PIPELINE_DIR/post_pipeline_heatmap.R --project snv_indel --directory $RESULTS_DIR --snv_filename 01_final_clonal_somatic_snvs.tsv --indel_filename 01_final_clonal_indel_calls.tsv > $STD_ERR_OUT_DIR/post_pipeline_heatmaps.Rout 2>&1


# this way of doing things is deprecated
mkdir -p 01_final_outputs
rsync -a --exclude '01_final_outputs' ${RESULTS_DIR}/01* 01_final_outputs/

#PLEASE JUST PUT IT IN THE FOLDER WHY DOES THE PDF RANDOMLY GET DELTED WTF
rsync -a *vaf_heatmap.pdf 01_final_outputs/

if [[ $EMAIL -eq 1 ]]; then
                # Email the user when the job is started if --email flag was set in submit_all
        echo "Scan2 job for ${PROJECT} has ended, with job name: ${SLURM_JOB_NAME}, start time: ${SLURM_JOB_START_TIME}. Please see ${PROJECT} folders std_err_out folder for more details. " | mailx -s "Scan2 job for ${PROJECT}:${SLURM_JOB_ID} has ended" "${USER}@stanford.edu"
        fi


#######

rm temp_mq40.tsv

#mkdir -p mutation_calls/
#mv *multianno* mutation_calls/
#mv *vqsr.vcf* mutation_calls/
#mv *.g.vcf* mutation_calls/
#mv candidates* mutation_calls/
#mv final_sites* mutation_calls/
#mv all_variants* mutation_calls/
#mv *calls_pre* mutation_calls/

rm *bed
rm *.g.vcf.gz*
rm -rf *gdb
#rm -rf tmp*
#rm $RESULTS_DIR/*allsample*
rm *marked.bam*
rm *list
rm *chrM
rm *location
rm *allsample*gz*
rm *.deduped_sorted.bam
rm *.sorted.bam
rm *.deduped_sorted.bam.bai
rm *.sorted.bam.bai

echo "ANNOTATION DONE: $(date)"
