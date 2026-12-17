#!/bin/bash
#SBATCH --partition=cpuq-long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --time=08:00:00
#SBATCH --mem=24G
#SBATCH --output=job_%j.out
#SBATCH --error=job_%j.err

cd /home/OStuart/Linkage_Map

# Estimate LGs with LOD limit of 4, tested previously
# We don’t want any LGs with a small number of markers, they’re not important
java -cp ../LepMap3/bin/ SeparateChromosomes2  \
data=data_filtered.call lodLimit=4 sizeLimit=30 numThreads=24 > map.txt 2> map.log

# Get the number of LGs, 38
lgs=$(awk 'NR > 1 && $1 > 0' map_js.txt | sort | uniq | sort -k1,1n | wc -l)

# Now for all linkage groups in the map, estimate marker order
# 37 LGs, they do not correspond to the chromosomes, but that’s alright

for LG in $(seq 1 "$lgs"); do
java -cp ../LepMap3/bin OrderMarkers2 \
map=map.txt data=data_filtered.call chromosome=${LG} numThreads=36 > order_${LG}.txt 2> order_${LG}.log
done

# Afterwards, check the logs to see if there are any individuals that consistently show too many recombination events
# We then rerun everything after excluding them from the vcf file and pedigree
# And then finally check the number
