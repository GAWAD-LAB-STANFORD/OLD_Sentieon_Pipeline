This is a WIP directory for the sentieon pipeline, all scripts with "test" prefixes will likely be replaced by equivalent code in submit_all.sh when I figure out how to get it to run through the main script. Other scripts have descriptions in them of what they are meant to accomplish, some may or may not need to be removed later.

The important files that are called on by submit_all.sh are labelled with the prefixes 1-5, you can skip steps by calling --step# to go to the step you care about, i.e. if you wanted to just run annotations on a file you could call --step5 to run annotations on files. Note that the scripts are designed to be used with the pipeline, run straight through, so if you want to skip steps you need to know how to lable files for the pipeline to work appropriately.
A sample_prefix, a unique prefix for the sample you are working with, is now required for each call to submit_all.sh. If you need to run for multiple samples, run submit_all.sh from step 0 for the first sample you are working with, then for subsequent runs use --step3 with your command, since you do not need to make germline calls or bam files again. 

Currently, in order to do somatic variant calling, you need to supply --fastq_dir, --normal_sample_name (the name of the normal control sample to compare suspected mutated samples with), --sample_prefix (an identifier for the sample you are using, doesn't matter that much if all the fastq files in the directory are from the same sample but still necessary to supply). If you do not supply --normal_sample_name, somatic variant calling will be skipped but a germline variant call will still be done, which will attempt joint genotyping as well.

Step1: Bam construction | 1_sentieon_bam_construction
Inputs: fastq directory with fastq files with correct R1 and R2_suffixes
Outputs: Deduped realigned recaliberated Bam files with the suffix: .recalibrated_realigned_deduped_sorted.bam, germline call files with the suffix .g.vcf

Step2: Germline variant calling | (Currently done in 1_sentieon_bam_construction, will likely change this later!)
Inputs: Deduped realigned recaliberated bam files
Outputs: .g.vcf files from germline calling, need to be joint genotyped

Step3: Somatic variant calling | 3_somatic_variant_calling.sh
Inputs: Deduped realigned recaliberated bam files, the sample prefix
Outputs: _variant.vcf files from somatic calling

Step4: Merging variant called files | 4_vcf_concat.sh and 4_joint_genotyping.sh
Inputs: either all files with sample prefix and _variant.vcf as a suffix, or all files with sample prefix and .g.vcf suffix for joint genotyping
Outputs: Merged vcf file

Step5: Annotating | 5_annovar.sh
Inputs: Merged vcf files, labeled with *merged* somewhere in the name
Outputs: Various, most important is _multianno.tsv which will have your info about variants
