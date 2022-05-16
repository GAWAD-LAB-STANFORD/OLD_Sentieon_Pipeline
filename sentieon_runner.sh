#!/bin/bash
#
#SBATCH --job-name=1_split_fastqs
#SBATCH --cpus-per-task=2
#SBATCH --nodes=1
#SBATCH --time=4-00:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)

echo -e "START: $(date)\nSentieon Pipeline\nResults dir: $RESULTS_DIR"
cd $RESULTS_DIR

module load biology sentieon/202112.01
export SENTIEON_INSTALL_DIR=/home/release/sentieon-genomics-201808.06 #your Sentieon package location
export SENTIEON_LICENSE=/home/bundle/sentieon.lic #your license file location

echo "START: $(date)"


echo "### Running sentieon ### - START: $(date)"
sh dnascope.sh
echo "### Running sentieon ### - END: $(date)"


echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"
if [ ~ -f resulting_file.vcf ]; then
    echo "No resulting_file.vcf found. Exiting with code 1"
    exit 1
fi