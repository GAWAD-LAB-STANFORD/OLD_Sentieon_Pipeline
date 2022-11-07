#!/bin/bash
#
#SBATCH --job-name=Scan2_call_mutations
#SBATCH --time=6-23:00:00
#SBATCH --partition=cgawad
#SBATCH --cpus-per-task=10
#SBATCH --mem=150G

#i have to make this stupid script because I can't think of an easier way to wait to run this until the makepanel is done


while [ "$1" != "" ]; do
    case $1 in
        --normal-path )     shift
                            NORMAL_BAM_PATH=$1
                            ;;
	--cross-panel )	    shift
			    CROSS_SAMPLE_PANEL=$1
			    ;;
	--ref )		    shift
			    REF_FASTA=$1
			    ;;
	--dbsnp )           shift
			    DBSNP_VCF=$1
			    ;;
	--regions-bed )     shift
			    REGIONS_BED=$1
			    ;;
	--scan2-bam-args )  shift
			    SCAN2_BAM_ARGS=$1
			    ;;
	--results-dir )     shift
			    RESULTS_DIR=$1
			    ;;
	--scan2-results )   shift
			    SCAN2_RESULTS=$1
    esac
    shift
done


scan2 config --analysis makepanel \
        --ref $REF_FASTA \
        --verbose \
        --genome "hg38" \
        --dbsnp $DBSNP_VCF \
        --bulk-bam $NORMAL_BAM_PATH \
        --regions-file $REGIONS_BED \
        --eagle-refpanel "/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/eagle_1000g_panel" \
        --eagle-genmap "/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/genetic_map_hg38_withX.txt.gz" \
        --phaser "eagle" \
        --gatk "gatk3_joint" \
        --makepanel-metadata metadata.csv \
        $SCAN2_BAM_ARGS

scan2 validate

scan2 run --joblimit 95 --snakemake-args "--unlock --keep-going --max-status-checks-per-second 0.1" --cluster 'sbatch -p cgawad -c {threads} --mem={resources.mem}  -t 7-00:00:00 -o %logdir/slurm-%A.log'

until [ -f $RESULTS_DIR/$SCAN2_RESULTS/panel/panel.tab.gz ]; do
	sleep 5
done
exit
