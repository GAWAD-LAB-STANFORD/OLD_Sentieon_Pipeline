#!/bin/bash
#
#SBATCH --job-name=submit_all
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=5:00:00
#SBATCH --partition=cgawad

PIPELINE_DIR="$( cd "$( dirname "$0" )" && pwd )"
HELP="\
Purpose: \n\t\
    This pipeline is built to run Sentieon \n\n\
Required arguments: \n\
Optional arguments: \n\
Defaults: \n\t\
     \n\n\
Run after demultiplexing: \n\t\
    sh ${PIPELINE_DIR}/submit_all.sh --fastq_dir /oak/stanford/groups/cgawad/MRD_project/ --project MRD_project \n\n\
Run with demultiplexing: \n\t\
    sh ${PIPELINE_DIR}/submit_all.sh --run_dir /oak/stanford/groups/cgawad/Illumina_Data/MiniSeq/191126_MN01236_0003_A000H2WWHT --fastq_dir /oak/stanford/groups/cgawad/MRD_project/ --project MRD_project \n\n\
For more information, read the README.md"

# Reads in command line option arguments and assigns them to variables
RNA=0
SKIP_TRIMMOMATIC=0
VARIANT_CLASS=1
BAM_SUFFIX=".bqsr.marked.bam"
SCAN2_BULK=0
SCAN2=1
METHYLATION=1
CIRCLE_MAP=1
STEP=0
DEPENDENCIES=()
while [ "$1" != "" ]; do
    case $1 in
        -h | --help )           echo -e $HELP
                                exit 0
                                ;;
        -b | --run_dir )        shift
                                RUN_DIR=$1
                                ;;
        --sample_sheet )        shift
                                SAMPLE_SHEET=$1
                                ;;
        --R1_suffix )           shift
                                R1_SUFFIX=$1
                                ;;
        --R2_suffix )           shift
                                R2_SUFFIX=$1
                                ;;
        --err_out_dir )         shift
                                STD_ERR_OUT_DIR=$1
                                ;;
        -f | --fastq_dir )      shift
                                FASTQ_DIR=$1
                                ;;
        -r | --results_dir )    shift
                                RESULTS_DIR=$1
                                ;;
        -p | --project )        shift
                                PROJECT=$1
                                ;;
        -d | --pipeline_dir )   shift
                                PIPELINE_DIR=$1
                                ;;
        --rna )                 RNA=1
                                ;;
        --skip_trimming )       SKIP_TRIMMOMATIC=1
                                ;;
        --no_variant_class )    VARIANT_CLASS=0
                                ;;
        --bam_suffix )          shift
                                BAM_SUFFIX=$1
                                ;;
        --scan2_bulk )          shift
                                SCAN2_BULK=$1
                                ;;
        --skip_scan2 )          SCAN2=0
                                ;;
        --skip_methylation )    METHYLATION=0
                                ;;
        --monovar )             MONOVAR=1
                                ;;
        --gatk )                GATK=1
                                ;;
        --skip_circle_map )     CIRCLE_MAP=0
                                ;;
        --step1 )               STEP=1
                                ;;
        --step2 )               STEP=2
                                ;;
        --step3 )               STEP=3
                                ;;
        --slurm )               shift
                                SLURM_OPTIONS=${@:1}
                                ;;
    esac
    shift
done

# Hardcoded paths and variables
PYTHON_LIBS="/home/groups/cgawad/python_libs/bin"
PYTHON_LIBS_SITE_PACKAGES="/home/groups/cgawad/python_libs/lib/python3.6/site-packages"
READS_PER_SPLIT=5000000
TEMP_ARRAY_INCREMENT=1000
SCRIPT_DIR="${PIPELINE_DIR}/scripts"
TOOLS_DIR="/oak/stanford/groups/cgawad/Sequencing_Analysis_Tools"
ANNOVAR_DIR="/oak/stanford/groups/cgawad/Reference_Files/ANNOVAR"
CLEAN_DEEP_SEQ_TOOL_DIR="${PIPELINE_DIR}/CleanDeepSeq_Tool"

# hg38 reference files
REFERENCE_DIR="/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38"
BISMARK_GENOME="/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Bismark"
REF_FASTA="${REFERENCE_DIR}/Homo_sapiens_assembly38.fasta"
REF_GENOME="${REFERENCE_DIR}/Homo_sapiens_assembly38_bedtools.genome"
N25CHR_INTERVAL_LIST="${REFERENCE_DIR}/Homo_sapiens_assembly38_n25chr.interval_list"
N25CHR_BED="${REFERENCE_DIR}/Homo_sapiens_assembly38_n25chr.bed"
DBSNP_VCF="${REFERENCE_DIR}/Homo_sapiens_assembly38.dbsnp138.vcf.gz"
WGS_SCATTERED_CALLINGS="${REFERENCE_DIR}/wgs_calling_regions.hg38.interval_list"
INTERVAL_STRING="chr1_chr2_chr3_chr4_chr5_chr6_chr7_chr8_chr9_chr10_chr11_chr12_chr13_chr14_chr15_chr16_chr17_chr18_chr19_chr20_chr21_chr22_chrX_chrY_chrM"
SCATTERED_CALLING_DIR="${REFERENCE_DIR}/scattered_calling_intervals"
EXOME_TARGETS_BED="${REFERENCE_DIR}/xgen-exome-research-panel-targets_grch38_3col.bed"
EXOME_INTERVAL_LIST="${REFERENCE_DIR}/xgen-exome-research-panel-targets_grch38_5col.interval_list"
INTERVAL_ARRAY=( $(echo $INTERVAL_STRING | sed 's/_/ /g') )

# Ensure we have the requires variables set and set other variables
if ([ -z $FASTQ_DIR ] && [ -z $RESULTS_DIR ]) || [ -z $PROJECT ] || [ -z $PIPELINE_DIR ]; then
    echo "Variables not supplied correctly. Use -h/--help options for assistance. Exiting with code 1"
    exit 1
fi
if [ -z $FASTQ_DIR ]; then
    FASTQ_DIR="$RESULTS_DIR"
elif [ -z $RESULTS_DIR ]; then
    RESULTS_DIR="${FASTQ_DIR}/$(date '+%Y-%m-%d')_${PROJECT}_Results"
fi
if [ -z $STD_ERR_OUT_DIR ]; then
    STD_ERR_OUT_DIR="${RESULTS_DIR}/std_err_out_files"
fi
# Make results and std error output directories if they don't exist
if [ ! -d $FASTQ_DIR ]; then
    mkdir $FASTQ_DIR
fi
if [ ! -d $RESULTS_DIR ]; then
    mkdir $RESULTS_DIR
fi
if [ ! -d $STD_ERR_OUT_DIR ]; then
    mkdir $STD_ERR_OUT_DIR
fi
OPTIONS=( "--err_out_dir $STD_ERR_OUT_DIR -f $FASTQ_DIR -r $RESULTS_DIR -d $PIPELINE_DIR -p $PROJECT" )
if [ ! -z $RUN_DIR ] && [ $ONLY_VARIANT_CALL -eq 1 ]; then
    echo "Variables not supplied correctly. Cannot perform demultiplexing while only calling variants. Exiting with code 1"
    exit 1
fi
if [ ! -z $RUN_DIR ] && [ -z $SAMPLE_SHEET ]; then
    SAMPLE_SHEET="${RUN_DIR}/SampleSheet.csv"
elif [ ! -z $SAMPLE_SHEET ]; then
    echo "Variables not supplied correctly. Please specify a run diretory for demultiplexing with --run_dir. Exiting with code 1"
    exit 1
fi
if [ ! -z $RUN_DIR ] && [ ! -z $SAMPLE_SHEET ]; then
    if [ ! -f $SAMPLE_SHEET ]; then
        echo "Sample sheet $SAMPLE_SHEET not found. Exiting with code 1"
        exit 1
    fi
    OPTIONS+=( "--run_dir $RUN_DIR --sample_sheet $SAMPLE_SHEET" )
fi
if [ ! -z $R1_SUFFIX ]; then
    OPTIONS+=( "--R1_suffix $R1_SUFFIX" )
fi
if [ ! -z $R2_SUFFIX ]; then
    OPTIONS+=( "--R2_suffix $R2_SUFFIX" )
fi
if [ $RNA -eq 1 ]; then
    OPTIONS+=( "--rna" )
    if [ "$BAM_SUFFIX" == ".bqsr.marked.bam" ]; then
        BAM_SUFFIX=".rna.bam"
    fi
    SKIP_TRIMMOMATIC=1
    SKIP_VARIANT_CALL=1
fi
if [ $SKIP_TRIMMOMATIC -eq 1 ]; then
    OPTIONS+=( "--skip_trimming" )
fi
if [ $VARIANT_CLASS -eq 0 ]; then
    OPTIONS+=( "--no_variant_class" )
fi
if [ $BAM_SUFFIX != ".bqsr.marked.bam" ]; then
    OPTIONS+=( "--bam_suffix $BAM_SUFFIX" )
fi
if [ $CIRCLE_MAP -eq 0 ]; then
    OPTIONS+=( "--skip_circle_map" )
fi
if [ $METHYLATION -eq 0 ]; then
    OPTIONS+=( "--skip_methylation" )
fi
if [ $MONOVAR -eq 1 ]; then
    OPTIONS+=( "--monovar" )
fi
if [ $STEP -eq 0 ] && [ -z $RUN_DIR ]; then
    STEP=1
fi


TEMP_PIPELINE_DIR="$( cd "$( dirname "$0" )" && pwd )"
PIPELINE_STATUS=${STD_ERR_OUT_DIR}/${PROJECT}_pipeline_status.txt
cd $RESULTS_DIR
if [ "$TEMP_PIPELINE_DIR" = "$PIPELINE_DIR" ]; then
    echo -e "\nSTART: $(date)\nSentieon Pipeline\nErr out dir: $STD_ERR_OUT_DIR\nResults dir: $RESULTS_DIR\nProject: $PROJECT" >> $PIPELINE_STATUS
    echo "Fastq dir: $FASTQ_DIR" >> $PIPELINE_STATUS >> $PIPELINE_STATUS
    if [ ! -z $R1_SUFFIX ]; then
        echo "Option: R1 and R2 fastq pattern: $R1_SUFFIX $R2_SUFFIX" >> $PIPELINE_STATUS
    fi
    if [ $RNA -eq 1 ]; then
        echo "Option: Analyze RNA data instead of DNA data" >> $PIPELINE_STATUS
    fi
    if [ $SKIP_TRIMMOMATIC -eq 1 ]; then
        echo "Option: Skip trimming - will not run trimmomatic" >> $PIPELINE_STATUS
    fi
    if [ $CIRCLE_MAP -eq 0 ]; then
        echo "Option: Circle map search for possible circular DNA regions" >> $PIPELINE_STATUS
    fi
    if [ $METHYLATION -eq 0 ]; then
        echo "Option: Skip methylation analysis" >> $PIPELINE_STATUS
    fi
    if [ $MONOVAR -eq 1 ]; then
        echo "Option: Monovar variant calling" >> $PIPELINE_STATUS
    fi
    if [ $GATK -eq 1 ]; then
        echo "Default: GATK variant calling" >> $PIPELINE_STATUS
    fi
    if [ $SKIP_VARIANT_CALL -eq 1 ]; then
        echo "Option: Skip variant calling" >> $PIPELINE_STATUS
    fi
    echo " " >> $PIPELINE_STATUS
fi


if [ ! -z $SLURM_OPTIONS ]; then
    echo "Option: Slurm - entire pipeline run will be queued with user parameters" >> $PIPELINE_STATUS
    sbatch -J $PROJECT ${SLURM_OPTIONS[@]} \
        -e ${STD_ERR_OUT_DIR}/%A_submit_all_%x.err -o ${STD_ERR_OUT_DIR}/%A_submit_all_%x.out \
        ${PIPELINE_DIR}/submit_all.sh ${OPTIONS[@]}
    exit 0
fi


if [ $STEP -ne 0 ] && [ $ONLY_VARIANT_CALL -eq 0 ]; then
    if [ -z $R1_SUFFIX ] || [ -z $R2_SUFFIX ]; then
        R1_SUFFIX="_L001_R1_001.fastq.gz"
        R2_SUFFIX="_L001_R2_001.fastq.gz"
        if [ $(find ${FASTQ_DIR} -maxdepth 1 -name "*${R1_SUFFIX}" | wc -l) -eq 0 ]; then
            R1_SUFFIX="_R1_001.fastq.gz"
            R2_SUFFIX="_R2_001.fastq.gz"
        fi
    fi
    SAMPLE_ARRAY=( $(find ${FASTQ_DIR} -maxdepth 1 -name "*${R1_SUFFIX}" -exec basename {} \; | \
        grep -v "Undetermined" | sed "s/${R1_SUFFIX}//") )
    if [ ${#SAMPLE_ARRAY[@]} -eq 0 ]; then
        echo "No fastq.gz files found in the fastq directory. Exiting with code 1"
        echo "No fastq.gz files found in the fastq directory. Exiting with code 1" >> $PIPELINE_STATUS
        echo -e "END: $(date)" >> $PIPELINE_STATUS
        exit 1
    fi
    if [ $STEP -eq 1 ]; then
        echo -e "Number of samples: ${#SAMPLE_ARRAY[@]}\nSamples: ${SAMPLE_ARRAY[@]}" >> $PIPELINE_STATUS
    fi
fi


if [ $STEP -eq 0 ]; then
    echo "### Fastq processing step 0 - Demultiplexing ### - START: $(date)" >> $PIPELINE_STATUS
    echo -e "Run dir: $RUN_DIR\nSample sheet: $SAMPLE_SHEET" >> $PIPELINE_STATUS
    DEPENDENCIES+=( $(sbatch --parsable -e ${STD_ERR_OUT_DIR}/%A_%x.err -o ${STD_ERR_OUT_DIR}/%A_%x.out \
        ${SCRIPT_DIR}/0_demultiplexer.sh --run_dir $RUN_DIR --sample_sheet $SAMPLE_SHEET --fastq_dir $FASTQ_DIR \
        --pipeline_status $PIPELINE_STATUS) )
    echo -e "\nsbatch --dependency=afterok:${DEPENDENCIES[0]} -J $PROJECT \
        -e ${STD_ERR_OUT_DIR}/%A_submit_all_%x.err -o ${STD_ERR_OUT_DIR}/%A_submit_all_%x.out \
        ${PIPELINE_DIR}/submit_all.sh --step1 ${OPTIONS[@]}\n" >> $PIPELINE_STATUS
    sbatch --dependency=afterok:${DEPENDENCIES[0]} -J $PROJECT \
        -e ${STD_ERR_OUT_DIR}/%A_submit_all_%x.err -o ${STD_ERR_OUT_DIR}/%A_submit_all_%x.out \
        ${PIPELINE_DIR}/submit_all.sh --step1 ${OPTIONS[@]}
elif [ $STEP -eq 1 ]; then
    echo "### Step 1 - BAM construction ### - START: $(date)" >> $PIPELINE_STATUS
    echo -e "\nsbatch --parsable -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        --array=1-${TEMP_JOB_COUNT} ${SCRIPT_DIR}/sentieon_runner.sh \
        $FASTQ_DIR $RESULTS_DIR $R1_SUFFIX $R2_SUFFIX\n" >> $PIPELINE_STATUS
    DEPENDENCIES=$(sbatch --parsable -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        --array=1-${TEMP_JOB_COUNT} ${SCRIPT_DIR}/sentieon_runner.sh \
        $FASTQ_DIR $RESULTS_DIR $R1_SUFFIX $R2_SUFFIX)
    
    echo -e "\nsbatch --dependency=afterany:$( IFS=$':'; echo "$DEPENDENCIES" ) -J $PROJECT \
        -e ${STD_ERR_OUT_DIR}/%A_submit_all_%x.err -o ${STD_ERR_OUT_DIR}/%A_submit_all_%x.out \
        ${PIPELINE_DIR}/submit_all.sh --step2 ${OPTIONS[@]}\n" >> $PIPELINE_STATUS
    sbatch --dependency=afterany:$( IFS=$':'; echo "${DEPENDENCIES[*]}" ) -J $PROJECT \
        -e ${STD_ERR_OUT_DIR}/%A_submit_all_%x.err -o ${STD_ERR_OUT_DIR}/%A_submit_all_%x.out \
        ${PIPELINE_DIR}/submit_all.sh --step2 ${OPTIONS[@]}
elif [ $STEP -eq 2 ]; then
    SAMPLE_COUNT=1
    MISSING_BAMS=0
    BAMS_FOUND=0
    for SAMPLE in ${SAMPLE_ARRAY[@]}; do
        if [ ! -f ${SAMPLE}${BAM_SUFFIX} ]; then
            echo "Sample number ${SAMPLE_COUNT} not found - ${SAMPLE}${BAM_SUFFIX} file not found"
            echo "Sample number ${SAMPLE_COUNT} not found - ${SAMPLE}${BAM_SUFFIX} file not found" >> $PIPELINE_STATUS
            MISSING_BAMS=$((MISSING_BAMS+1))
        else
            BAMS_FOUND=$((BAMS_FOUND+1))
        fi
        SAMPLE_COUNT=$((SAMPLE_COUNT+1))
    done
    if [ $MISSING_BAMS -ne 0 ]; then
        echo "$BAMS_FOUND BAM files found but expected ${#SAMPLE_ARRAY[@]}"
        echo "$BAMS_FOUND BAM files found but expected ${#SAMPLE_ARRAY[@]}" >> $PIPELINE_STATUS
    fi
    echo "### Step 2 - Sentieon runner ### - END: $(date)" >> $PIPELINE_STATUS
    
    echo "### Step 3 - Analyze Sentieon results ### - START: $(date)" >> $PIPELINE_STATUS

    # TODO script for QC metric code from 3_process_samples.sh
    # TODO follow that script up with a script for the code below that summarizes those metrics

    mkdir -p ${PROJECT}_Multiple_Metric_Files
    echo -e "\nsbatch -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/summarize_metrics.sh $RESULTS_DIR $SCRIPT_DIR $PROJECT $TARGETED \
        $CELL_BARCODES $UMI_PATTERN $RUN_DIR $SAMPLE_SHEET\n" >> $PIPELINE_STATUS
    sbatch -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/summarize_metrics.sh $RESULTS_DIR $SCRIPT_DIR $PROJECT $TARGETED \
        $CELL_BARCODES $UMI_PATTERN $RUN_DIR $SAMPLE_SHEET
    echo "Submitted asynchronous summarize metrics job" >> $PIPELINE_STATUS
    
    BAM_5M_SUFFIX=$(echo $BAM_SUFFIX | sed "s/.bam/.5M.bam/")
    GINKGO_OPTIONS=()
    if [ "$GENOME_VERSION" = "b37" ]; then
        GINKGO_OPTIONS+=( "--b37" )
    fi
    mkdir -p ${PROJECT}_Ginkgo_CNV_Analysis
    echo -e "\nsbatch -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/ginkgo_cnv.sh --bam_dir $RESULTS_DIR \
        --bam_regex .*${BAM_SUFFIX}$ --bam_regex ${BAM_SUFFIX} \
        --results_dir $RESULTS_DIR/${PROJECT}_Ginkgo_CNV_Analysis ${GINKGO_OPTIONS[@]}\n" >> $PIPELINE_STATUS
    sbatch -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/ginkgo_cnv.sh --bam_dir $RESULTS_DIR \
        --bam_regex .*${BAM_SUFFIX}$ --bam_regex ${BAM_SUFFIX} \
        --results_dir $RESULTS_DIR/${PROJECT}_Ginkgo_CNV_Analysis ${GINKGO_OPTIONS[@]}
    if [ $(ls *${BAM_5M_SUFFIX} | wc -l) -gt 0 ]; then
        mkdir -p ${PROJECT}_5M_Read_BAM_Files
        echo -e "\nsbatch -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
            ${SCRIPT_DIR}/ginkgo_cnv.sh --bam_dir $RESULTS_DIR \
            --bam_regex .*${BAM_5M_SUFFIX}$ --bam_regex ${BAM_5M_SUFFIX} \
            --results_dir $RESULTS_DIR/${PROJECT}_Ginkgo_CNV_Analysis \
            --new_5M_folder $RESULTS_DIR/${PROJECT}_5M_Read_BAM_Files ${GINKGO_OPTIONS[@]}\n" >> $PIPELINE_STATUS
        sbatch -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
            ${SCRIPT_DIR}/ginkgo_cnv.sh --bam_dir $RESULTS_DIR \
            --bam_regex .*${BAM_5M_SUFFIX}$ --bam_regex ${BAM_5M_SUFFIX} \
            --results_dir $RESULTS_DIR/${PROJECT}_Ginkgo_CNV_Analysis \
            --new_5M_folder $RESULTS_DIR/${PROJECT}_5M_Read_BAM_Files ${GINKGO_OPTIONS[@]}
    fi
    echo "Submitted asynchronous Ginkgo CNV analysis job" >> $PIPELINE_STATUS
    
    if [ $SCAN2 -eq 1 ] && [ "$GENOME_VERSION" = "b37" ]; then
        if [ -z $SCAN2_BULK ]; then
            if [ $GENOME_VERSION = "b37" ]; then
                SCAN2_BULK="/oak/stanford/groups/cgawad/Wet_Lab_Tech_Development/R2D2_First_PTA_Paper/PTA_MDA_LIANTI_Comparison/PTA_WGA_WGS_BAMS/T1200-1.bam"
            else
                SCAN2_BULK="/oak/stanford/groups/cgawad/Wet_Lab_Tech_Development/R2D2_First_PTA_Paper/PTA_MDA_LIANTI_Comparison/PTA_WGA_WGS_BAMS/T1200-1.bam"
            fi
        fi
        SCAN2_ARRAY=()
        SCAN2_BULK_SAMPLE=$(basename $SCAN2_BULK | sed "s/${BAM_SUFFIX}//" | sed 's/.bqsr.marked.bam//' | sed 's/.bam//')
        for SAMPLE in ${SAMPLE_ARRAY[@]}; do
            if [ "$SAMPLE" != "$SCAN2_BULK_SAMPLE" ]; then
                SCAN2_ARRAY+=( "$SAMPLE" )
            fi
        done
        JOB_COUNT=${#SCAN2_ARRAY[@]}
        mkdir -p ${PROJECT}_Scan2_Results
        echo -e "\nsbatch -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
            --array=1-${JOB_COUNT} ${SCRIPT_DIR}/Scan2.sh \
            --script_dir $SCRIPT_DIR --bam_dir $RESULTS_DIR \
            --bam_regex $BAM_SUFFIX  --bam_suffix $BAM_SUFFIX \
            --project $PROJECT --bulk $SCAN2_BULK --genome_version $GENOME_VERSION  \
            --std_err_out $STD_ERR_OUT_DIR --results_dir $RESULTS_DIR\n" >> $PIPELINE_STATUS
        sbatch -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
            --array=1-${JOB_COUNT} ${SCRIPT_DIR}/Scan2.sh \
            --script_dir $SCRIPT_DIR --bam_dir $RESULTS_DIR \
            --bam_regex $BAM_SUFFIX --bam_suffix $BAM_SUFFIX \
            --project $PROJECT --bulk $SCAN2_BULK --genome_version $GENOME_VERSION  \
            --std_err_out $STD_ERR_OUT_DIR --results_dir $RESULTS_DIR
        echo "Submitted asynchronous Scan2 analysis job" >> $PIPELINE_STATUS
    fi
    
    if [ $METHYLATION -eq 1 ]; then
        METHYLATION_OPTIONS=()
        JOB_COUNT=${#SAMPLE_ARRAY[@]}
        mkdir -p ${PROJECT}_mosdepth_Results
        if [ "$GENOME_VERSION" = "b37" ]; then
            METHYLATION_OPTIONS=( "--b37" )
        fi
        echo -e "\nsbatch -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
            --array=1-${JOB_COUNT} ${SCRIPT_DIR}/mosdepth.sh \
            --bam_dir $RESULTS_DIR --bam_suffix $BAM_SUFFIX \
            --results_dir ${RESULTS_DIR}/${PROJECT}_mosdepth_Results ${METHYLATION_OPTIONS[@]}\n" >> $PIPELINE_STATUS
        sbatch -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
            --array=1-${JOB_COUNT} ${SCRIPT_DIR}/mosdepth.sh \
            --bam_dir $RESULTS_DIR --bam_suffix $BAM_SUFFIX \
            --results_dir ${RESULTS_DIR}/${PROJECT}_mosdepth_Results ${METHYLATION_OPTIONS[@]}
        echo "Submitted asynchronous Scan2 analysis job" >> $PIPELINE_STATUS
    fi
fi

# TODO clean up the rest of the code below this line. These analyses can be run right after the Sentieon runner finishes. They will run on the VCF files
# TODO Circle Map should be left for future implementation. Add a script for the code at the end of GATK_3_process_variants.sh that will have Scan2 followed by SigProfiler utilizing the resulting VCF files

if [ $STEP -eq 4 ] || [ $STEP -eq 5 ]; then
    if [ $SKIP_VARIANT_CALL -eq 1 ]; then
        echo "Ending without variant calling" >> $PIPELINE_STATUS
        echo -e "END: $(date)" >> $PIPELINE_STATUS
        exit 0
    fi
    SAMPLE_ARRAY=( $(ls *${BAM_SUFFIX} | sed "s/${BAM_SUFFIX}//") )
    if [ ${#SAMPLE_ARRAY[@]} -eq 0 ]; then
        echo "No BAM files found in the results directory. Exiting with code 1"
        echo "No BAM files found in the results directory. Exiting with code 1" >> $PIPELINE_STATUS
        echo -e "END: $(date)" >> $PIPELINE_STATUS
        exit 1
    fi
fi


if [ $STEP -eq 4 ]; then
    echo -e "\nsbatch --parsable -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/GATK_3_process_variants.sh \
        $RESULTS_DIR $GENOME_VERSION $PROJECT $TARGETED $TOOLS_DIR $INTERVAL_STRING $REFERENCE_DIR \
        $ANNOVAR_DIR $PANEL_BED $TRANCHE $PIPELINE_STATUS $PYTHON_LIBS $PYTHON_LIBS_SITE_PACKAGES $SCRIPT_DIR\n" >> $PIPELINE_STATUS
    DEPENDENCIES+=( $(sbatch --parsable -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/GATK_3_process_variants.sh \
        $RESULTS_DIR $GENOME_VERSION $PROJECT $TARGETED $TOOLS_DIR $INTERVAL_STRING $REFERENCE_DIR \
        $ANNOVAR_DIR $PANEL_BED $TRANCHE $PIPELINE_STATUS $PYTHON_LIBS $PYTHON_LIBS_SITE_PACKAGES $SCRIPT_DIR) )
        
    if [ $CIRCLE_MAP -eq 1 ]; then
        if [ "$GENOME_VERSION" = "b37" ]; then
            ANNOVAR_GENOME_VERSION="hg19"
        else
            ANNOVAR_GENOME_VERSION="hg38"
        fi
        if [ "$PANEL_BED" = "0" ]; then
            FINAL_SNPS="${PROJECT}.merged.snp_vqsr.snp_only.${ANNOVAR_GENOME_VERSION}_multianno.final.tsv"
            FINAL_INDELS="${PROJECT}.merged.indel_vqsr.indel_only.${ANNOVAR_GENOME_VERSION}_multianno.final.tsv"
        else
            FINAL_SNPS="${PROJECT}.merged.snp_only.${ANNOVAR_GENOME_VERSION}_multianno.final.tsv"
            FINAL_INDELS="${PROJECT}.merged.indel_only.${ANNOVAR_GENOME_VERSION}_multianno.final.tsv"
        fi
        SAMPLES_STRING=$( IFS=$':'; echo "${SAMPLE_ARRAY[*]}" )
        echo -e "\nsbatch --dependency=afterany:${DEPENDENCIES[0]} \
            -e ${STD_ERR_OUT_DIR}/%A_%a_%x.err -o ${STD_ERR_OUT_DIR}/%A_%a_%x.out \
            --array=1-${JOB_COUNT} \
            ${SCRIPT_DIR}/circle_map_runner.sh \
            $RESULTS_DIR $REF_FASTA $BAM_SUFFIX $SAMPLES_STRING $FINAL_SNPS $FINAL_INDELS\n" >> $PIPELINE_STATUS
        sbatch --dependency=afterany:${DEPENDENCIES[0]} \
            -e ${STD_ERR_OUT_DIR}/%A_%a_%x.err -o ${STD_ERR_OUT_DIR}/%A_%a_%x.out \
            --array=1-${JOB_COUNT} \
            ${SCRIPT_DIR}/circle_map_runner.sh \
            $RESULTS_DIR $REF_FASTA $BAM_SUFFIX $SAMPLES_STRING $FINAL_SNPS $FINAL_INDELS
        echo "Submitted asynchronous Circle Map analysis job" >> $PIPELINE_STATUS
    fi
    echo -e "END: $(date)" >> $PIPELINE_STATUS
fi