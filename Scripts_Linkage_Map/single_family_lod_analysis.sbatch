#!/bin/bash
#SBATCH --partition=cpuq-long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --time=04:00:00
#SBATCH --mem=24G
#SBATCH --output=job_%j.out
#SBATCH --error=job_%j.err

cd /home/OStuart/Linkage_Map

LEPMAP="java -cp ../LepMap3/bin/"

#rm lod_testing.txt
#rm js_testing.txt

# For each family separately
for FAMILY in family_2 #family_4
do

# Convert to LepMap3.0 format
${LEPMAP} ParentCall2 \
data=lepmap_${FAMILY}.txt \
vcfFile=Final_SNPs_LepMap_Filt3.recode.vcf \
removeNonInformative=1 > data_${FAMILY}.call 2> ${FAMILY}_format.log

# Filtering with relatively low distortion tolerance
${LEPMAP} Filtering2 \
data=data_${FAMILY}.call \
dataTolerance=0.0001 > data_${FAMILY}_filt.call 2> ${FAMILY}_filter.log

# Test many LOD limits with a minimum of 50 markers and distortionLod=1
for LOD in 6
do
${LEPMAP} SeparateChromosomes2  \
data=data_${FAMILY}_filt.call \
lodLimit=${LOD} \
sizeLimit=50 \
numThreads=36 > map_${FAMILY}_lod${LOD}.txt 2> map_${FAMILY}_lod${LOD}.log

# Print the number of markers mapped to top 40 linkage groups to file
#N_TOP_40=$(awk 'NR > 1'  map_${FAMILY}_lod${LOD}.txt | sort | uniq -c | tr -s " \t" "\t" | awk '$2 > 0 && $2 < 41' | awk '{sum+=$1}END{print sum}')
#echo "${FAMILY} ${LOD} ${N_TOP_40}" >> lod_testing.txt
# Makes zero difference, so let's just go with 5

done

# Get SNPs for each family for analysis later
awk 'NR > 6' data_${FAMILY}_filt.call > snps_${FAMILY}.txt

done

# For both families, lodLimit=6 produces 40 linkage groups with more than 50 markers
# Using this, let's test JoinSingles2All

for FAMILY in family_2 #family_4
do
for LOD in 10
do
#
${LEPMAP} JoinSingles2All \
map=map_${FAMILY}_lod6.txt \
data=data_${FAMILY}_filt.call \
lodLimit=${LOD} \
lodDifference=10 \
iterate=1 > map_${FAMILY}_lod6_js${LOD}.txt
#
#N_TOP_40=$(awk 'NR > 1' map_${FAMILY}_lod6_js${LOD}.txt | sort | uniq -c | tr -s " \t" "\t" | awk '$2 > 0 && $2 < 41' | awk '{sum+=$1}END{print sum}')
#echo "${FAMILY} ${LOD} ${N_TOP_40}" >> js_testing.txt
#
done
done

# Almost no difference, so no point
# Let's just choose the one with the most markers mapped and estimate order using the Kosambi function

for FAMILY in family_2
do

for LG in {1..23}
do

${LEPMAP} OrderMarkers2 \
map=map_${FAMILY}_lod6_js10.txt \
data=data_${FAMILY}_filt.call \
useKosambi=1 \
sexAveraged=0 \
chromosome=${LG} > order_${FAMILY}_lg_${LG}.txt 2> order_${FAMILY}_lg_${LG}.log

done
done
