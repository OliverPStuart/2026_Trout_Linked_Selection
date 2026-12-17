#!/bin/bash

SFS=$1

# Estimation parameters we need to get are
# POPID: What is the population
# NSEQ: Number of sequences
# LEN: Total length of sequence analysed (sum of SFS entries)
# SFS_REAL: SFS for singleton to NSEQ/2 bin, separated by whitespace
# BREAKS: number of random breakpoints to try, depends on NSEQ

POPID=$(echo "${SFS##*/}" | cut -c1-4)
NSEQ=$(cat $SFS | tr " " "\n" | awk 'END {print NR-2}')
LEN=$(cat $SFS | tr " " "\n" | awk '{LEN+=$1} END {print LEN}')
SFS_REAL=$(cat $SFS | tr " " "\n" | awk 'NR > 1 && $1 != 0' | tr "\n" " " | awk '{print $0}')
BREAKS=$(awk -v NSEQ=$NSEQ '{print int((NSEQ-2)/4)"\t"int((NSEQ-2)/2)"\t"int((NSEQ-2)*3/4)"\t"NSEQ-2}' $SFS)

# Add them into the blueprint file

sed "s/SFS_REAL/${SFS_REAL}/g" two-epoch_fold.blueprint | \
sed "s/POPID/${POPID}/g" | \
sed "s/NSEQ/${NSEQ}/g" | \
sed "s/LEN/${LEN}/g" | \
sed "s/BREAKS/${BREAKS}/g" | \
awk '{print $0}' > ${POPID}_fold.blueprint
