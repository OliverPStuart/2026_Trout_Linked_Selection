#!/bin/bash

# Project: Trout linked selection
# Created: 2025-02-04
# Creator: Oliver Stuart

# Script to get coding sequence density from fasta and gff in windows
# Requires bedtools and samtools

# List of commands to check
commands=("awk" "bedtools" "samtools")

# Loop through each command and check if it's available
for cmd in "${commands[@]}"; do
    if ! command -v "$cmd" &>/dev/null; then
        echo "Error: $cmd not found in PATH. Exiting."
        exit 1
    fi
done

# Get arguments
length=100000
out=cds_out.txt

while getopts "g:l:a:o:" opt; do
  case "$opt" in
    g) genome=$OPTARG ;;
    l) length=$OPTARG ;;
    a) annotation=$OPTARG ;;
    o) out=$OPTARG ;;
  esac
done

# Extract CDS coordinates
gzcat ${annotation} | \
awk '!/#/ && $3 == "CDS" {print $1"\t"$4"\t"$5}' | \
sort -k1,1 -k2,2n | \
bedtools merge -i - > cds.bed

# Create table for bedtools
samtools faidx ${genome}
cut -f1,2 ${genome}.fai > tmp_genome

# Make windows
bedtools makewindows -g tmp_genome -w ${length} > windows.bed

# Compute overlap
echo "chr\tstart\tend\tcoding_density" > ${out}
bedtools coverage -a windows.bed -b cds.bed | \
cut -f1,2,3,7 >> ${out}

# Cleanup
rm tmp_genome windows.bed cds.bed
