#!/bin/bash

# Project: Trout linkage map
# Created: 2025_09_17
# Creator: Oliver Stuart

# Script to go from reads to SNPs for the trout linkage map.

# Variables

HOME_DIR=/workspace/home/ostuart/Trout_Linkage_Map
READS=${HOME_DIR}/Reads
ALIGNMENTS=${HOME_DIR}/Alignments
LOGS=${HOME_DIR}/Logs
VARIANTS=${HOME_DIR}/Variants
DATA=${HOME_DIR}/Data
SCRIPTS=${HOME_DIR}/Scripts

REF=/workspace/home/ostuart/References/GCF_901001165.1_fSalTru1.1_genomic.fna

cd ${HOME_DIR}

mkdir -p ${LOGS}
mkdir -p ${ALIGNMENTS}
mkdir -p ${VARIANTS}
mkdir -p ${LOGS}
mkdir -p ${VARIANTS}/GVCFs
mkdir -p ${VARIANTS}/GenomicsDBs


############################################
############################################
#######      DOWNLOADING READS       #######
############################################
############################################


# The reads need to first be downloaded from the SRA. This is not
# difficult but it is time consuming.

conda activate alignment
cd ${READS}

# Step 1. Download .sra file using prefetch
# This requires prefetch in PATH

# Get accessions from table and write file of download commands
# We have pre-rmoved SRR5236756 as this has no quality scores for some reason
awk -F"\t" 'NR > 1 {print "prefetch " $2}' ${DATA}/leitwein_sample_name_map.txt > download_commands.txt

# Run in parallel with download script (arguments are $1=list of accessions, $2=threads)
# (Good to nohup ... & this)
parallel -j 8 bash -c :::: download_commands.txt

# Step 2. Convert to sam file with header using sam-dump, and process into name sorted bam

# Get accession list and write commands using processing script
awk -F"\t" 'NR > 1 {print "bash ../Scripts/process_sra.bash "$2}' ${DATA}/leitwein_sample_name_map.txt > process_commands.txt

# Run processing script on all accessions
# (Also nohup ... & this)
parallel -j 8 bash -c :::: process_commands.txt

cd ..


############################################
############################################
#######          ALIGNMENT           #######
############################################
############################################


# Loop over sample names to align, sort, and index
# Align paired end, and single end, then merge

for SAMPLE in $(awk -F"\t" 'NR > 1 {print $2}' ${DATA}/leitwein_sample_name_map.txt)
do

  # Check if this alignment and index is done already
  if [[ ! -f "${ALIGNMENTS}/${SAMPLE}.bam" || ! -f "${ALIGNMENTS}/${SAMPLE}.bam.bai" ]]; then

    ( bwa mem \
    -t 2 -R "@RG\\tID:${SAMPLE}\\tSM:${SAMPLE}\\tLB:ILLUMINA\\tPL:ILLUMINA" \
    ${REF} \
    ${READS}/${SAMPLE}_1.fastq.gz \
    ${READS}/${SAMPLE}_2.fastq.gz | \
    samtools sort -@ 2 | \
    samtools view -bh > ${ALIGNMENTS}/${SAMPLE}_P.bam ) 2> ${LOGS}/${SAMPLE}.alignment_pair.log

    ( bwa mem \
    -t 2 -R "@RG\\tID:${SAMPLE}\\tSM:${SAMPLE}\\tLB:ILLUMINA\\tPL:ILLUMINA" \
    ${REF} \
    ${READS}/${SAMPLE}.fastq.gz | \
    samtools sort -@ 2 | \
    samtools view -bh > ${ALIGNMENTS}/${SAMPLE}_S.bam ) 2> ${LOGS}/${SAMPLE}.alignment_single.log

    samtools index ${ALIGNMENTS}/${SAMPLE}_P.bam
    samtools index ${ALIGNMENTS}/${SAMPLE}_S.bam

    samtools merge ${ALIGNMENTS}/${SAMPLE}.bam ${ALIGNMENTS}/${SAMPLE}_P.bam ${ALIGNMENTS}/${SAMPLE}_S.bam
    samtools index ${ALIGNMENTS}/${SAMPLE}.bam

    rm ${ALIGNMENTS}/${SAMPLE}_*

      fi

done

############################################
############################################
#######        SNP DISCOVERY         #######
############################################
############################################


conda activate gatk

# Set up directories and parallelisation file for just parents
rm ${VARIANTS}/GVCFs/*
[ -f gatk_parallel.txt ] && rm gatk_parallel.txt
awk -F"\t" 'NR > 1 {print $2}' ${DATA}/leitwein_sample_name_map.txt > alignment_list.txt

# Run GATK Haplotype caller in parallel
cat alignment_list.txt | \
while read -r SAMPLE; do
  echo "gatk --java-options "-Xmx2g" HaplotypeCaller -R ${REF} -I ${ALIGNMENTS}/${SAMPLE}.bam -O ${VARIANTS}/GVCFs/${SAMPLE}.vcf.gz -ip 200 -ERC GVCF 2> ${LOGS}/${SAMPLE}.haplotypecaller_round1.log" >> gatk_parallel.txt
done
parallel -j 8 bash -c :::: gatk_parallel.txt
rm gatk_parallel.txt alignment_list.txt

# Make sample name file for GenomicsDBImport
ls ${VARIANTS}/GVCFs | grep "vcf.gz$" | awk -v DIR=${VARIANTS}/GVCFs '{print substr($0, 1, length($0)-7) "\t" DIR "/" $0}' > sample_file

# Alternatively, run this getting names from the sample map
awk -v DIR=${VARIANTS} -F"\t" 'NR > 1 {print $2"\t"DIR"/GVCFs/"$2".vcf.gz"}' ${DATA}/leitwein_sample_name_map.txt > sample_file

# Make chromosome bed files and also parallel files for GenomicsDB and GenotypeGVCFs
for CHROM in {1..40}
do
awk -v LINE=${CHROM} 'NR == LINE {print $1"\t"0"\t"$2}' ${REF}.fai > CHR_${CHROM}.bed
echo "gatk --java-options -Xmx16g GenomicsDBImport --tmp-dir ${VARIANTS} --genomicsdb-workspace-path ${VARIANTS}/GenomicsDBs/CHR_${CHROM} --sample-name-map sample_file --reader-threads 8 -L CHR_${CHROM}.bed 2> ${LOGS}/CHR_${CHROM}.genomicsDB.log" >> genomicsdb_parallel.txt
echo "gatk --java-options -Xmx16g GenotypeGVCFs -R ${REF} -V gendb://${VARIANTS}/GenomicsDBs/CHR_${CHROM} -O ${VARIANTS}/CHR_${CHROM}_Raw.vcf.gz 2> ${LOGS}/CHR_${CHROM}.genotypegvcfs.log" >> genotypegvcfs_parallel.txt
done
# Remember to give lots of memory, 303 samples, high depth, whole chromosomes going in

# Run genomicsdb importing
parallel -j 3 bash -c :::: genomicsdb_parallel.txt

# Run joint genotyping
parallel -j 3 bash -c :::: genotypegvcfs_parallel.txt

# Cleanup now
rm CHR*bed *parallel* sample_file

conda deactivate

conda activate variant # Environment with bcftools and vcftools

# First filter all files to remove useless variants, mac=3, max-missing=0.5

cd ${VARIANTS}

for file in $(ls | grep _Raw.vcf.gz$)
do
vcftools \
--gzvcf ${file} \
--mac 3 \
--max-missing 0.5 \
--recode \
--recode-INFO-all \
--out ${file%%.*}_filt1 ; done

# bgzip and tabix all files
for file in $(ls ${VARIANTS} | grep _filt1.recode.vcf$)
do
bgzip ${file}
tabix ${file}.gz
done

# Combine into one file
ls . | grep _filt1.recode.vcf.gz$ > vcf_list
bcftools concat -a -O v --threads 16 -f vcf_list -o All_CHRs_filt1.vcf
bcftools sort All_CHRs_filt1.vcf -O v -o All_CHRs_filt1_Sorted.vcf

rm *Raw_filt1* All_CHRs_filt1.vcf *tbi vcf_list

cd ..

############################################
############################################
#######       SNP PROCESSING         #######
############################################
############################################

cd ${VARIANTS}

# Filtering and processing the SNPs

# We first separate out a file of just the adults
awk -F"\t" '$1 ~ /Parents/ {print $2}' ${DATA}/leitwein_sample_name_map.txt > parent_samples.txt

# Then select only good biallelic SNPs and print out genotype depths for the parents
vcftools \
--vcf All_CHRs_filt1_Sorted.vcf \
--keep parent_samples.txt \
--minQ 300 \
--min-alleles 2 \
--max-alleles 2 \
--remove-indels \
--geno-depth
# Produces file call out.gdepth

# Now run a script to analyse depth, make figures, and produce a list of good SNPs to use
Rscript ${SCRIPTS}/linkage_parent_depths.R
# Produces file called "good_depth_vars"

# Now produce a smaller file of just these good sites in all individuals
# Remove low depth genotypes in all offspring as well
vcftools \
--vcf All_CHRs_filt1_Sorted.vcf \
--positions good_depth_vars \
--minDP 10 \
--recode --recode-INFO-all --out All_CHRs_filt2_Sorted

# Now identify any offspring that sequenced poorly at our good loci
# Also only consider genotypes with depth >= 10
vcftools \
--vcf All_CHRs_filt2_Sorted.recode.vcf \
--missing-indv
awk '$5 < 0.25 && NR > 1 {print $1}' out.imiss > good_depth_samples

# Now do a test for Mendelian segregation using the pedigree
vcftools \
--vcf All_CHRs_filt2_Sorted.recode.vcf \
--keep good_depth_samples \
--mendel ${DATA}/leitwein.ped
# Produces file called out.mendel

# Now run another Rscript to analyse these errors
Rscript ${SCRIPTS}/linkage_mendel.R
# Produces a file called bad_mendel_loci
# These are loci with more than 1 Mendelian violation, meaning we have a per
# SNP genotyping error of 1/221, less than 0.5 % error.

# Finally, filter with this list, by maf of 0.05, and missing < 10 %
vcftools \
--vcf All_CHRs_filt2_Sorted.recode.vcf \
--keep good_depth_samples \
--exclude-positions bad_mendel_loci \
--maf 0.05 \
--max-missing 0.9 \
--recode --recode-INFO-all --out Final_SNPs_LepMap


############################################
############################################
#######       LINKAGE MAPPING        #######
############################################
############################################


# This may be done on a different machine