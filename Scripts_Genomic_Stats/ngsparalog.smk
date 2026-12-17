# Project: Trout linked selection
# Date: 2025-04-04
# Author: Oliver Stuart

# Snakefile to analyse populations with ngsparalog / produce masking bed files.
# At completion, there will be a single file for all pairwise combinations of
# population and chromosome called "/masks/{pop}-{chrom}.regions". These files
# are bed files indicating regions accessible to our analysis using short-read
# sequences. This is recommended in Dallaire et al. (2023) GBE. All mask files
# are also indexed with angsd to be used in subsequent analyses.

# I do not detail conda environments for each rule, because I honestly find this
# quite clunky and I rarely write snakefiles that are so complex that they
# require rules that end up having conflicting software requirements. Instead
# my strategy is just to run the snakefile inside an activate conda environment
# that has all of the software installed. In this case:

# bedtools
# mosdepth
# samtools

# Directories
HOME_DIR="/workspace/home/ostuart"
REF_DIR=HOME_DIR + "/References"
OUT_DIR=HOME_DIR + "/Trout_Linked_Selection"
BAM_DIR="/usbstorage2/bams"
ANGSD_DIR=HOME_DIR + "/Software/angsd"
NGSPARALOG_DIR=HOME_DIR + "/ngsParalog"

# Objects
REF=REF_DIR + "/GCF_901001165.1_fSalTru1.1_genomic.fna"

# Arrays for expansion
POPS = ["RO_B", "RO_A", "EF_A", "EF_B", "CT_B", "CT_A", "RY_A", "RY_B", "WE_A", "WE_B"]
CHROMS = ["NC_042957.1", "NC_042958.1", "NC_042959.1", "NC_042960.1", "NC_042961.1", "NC_042962.1", "NC_042963.1", "NC_042964.1", "NC_042965.1", "NC_042966.1", "NC_042967.1", "NC_042968.1", "NC_042969.1", "NC_042970.1", "NC_042971.1", "NC_042972.1", "NC_042973.1", "NC_042974.1", "NC_042975.1", "NC_042976.1", "NC_042977.1", "NC_042978.1", "NC_042979.1", "NC_042980.1", "NC_042981.1", "NC_042982.1", "NC_042983.1", "NC_042984.1", "NC_042985.1", "NC_042986.1", "NC_042987.1", "NC_042988.1", "NC_042989.1", "NC_042990.1", "NC_042991.1", "NC_042992.1", "NC_042993.1", "NC_042994.1", "NC_042995.1", "NC_042996.1"]

# Test arrays
#POPS = ["RY_B", "EF_B"]
#CHROMS = ["NC_042995.1", "NC_042996.1"]

# Expand to all outputs
REGIONS_PATTERN = OUT_DIR + "/masks/{chrom}.regions.idx"
REGIONS_OUT = expand(REGIONS_PATTERN, chrom=CHROMS)

ACCESS_PATTERN = OUT_DIR + "/masks/{chrom}.access"
ACCESS_OUT = expand(ACCESS_PATTERN, chrom=CHROMS)

# Fst out array, not sure how to implement yet
#COMBS = ["RO_A-RO_B" "RO_A-EF_A" "RO_A-EF_B" "RO_A-WE_A" "RO_A-WE_B" "RO_A-CT_A" "RO_A-CT_B" "RO_A-RY_A" "RO_A-RY_B" "RO_B-EF_A" "RO_B-EF_B" "RO_B-WE_A" "RO_B-WE_B" "RO_B-CT_A" "RO_B-CT_B" "RO_B-RY_A" "RO_B-RY_B" "EF_A-EF_B" "EF_A-WE_A" "EF_A-WE_B" "EF_A-CT_A" "EF_A-CT_B" "EF_A-RY_A" "EF_A-RY_B" "EF_B-WE_A" "EF_B-WE_B" "EF_B-CT_A" "EF_B-CT_B" "EF_B-RY_A" "EF_B-RY_B" "WE_A-WE_B" "WE_A-CT_A" "WE_A-CT_B" "WE_A-RY_A" "WE_A-RY_B" "WE_B-CT_A" "WE_B-CT_B" "WE_B-RY_A" "WE_B-RY_B" "CT_A-CT_B" "CT_A-RY_A" "CT_A-RY_B" "CT_B-RY_A" "CT_B-RY_B" "RY_A-RY_B"]

# Final rule
rule all:
    input:
        REGIONS_OUT,
        ACCESS_OUT

# Rule to take pop-specific list of bams
rule list:
    output: OUT_DIR + "/{pop}.list"
    params: BAM_DIR = BAM_DIR
    shell:
        """
        find {params.BAM_DIR} -name *{wildcards.pop}*.bam > {output}
        """

# Get positions for ngsParalog
rule sites:
    input: lambda wildcards: OUT_DIR + f"/{wildcards.pop}.list"
    output: temp(OUT_DIR + "/{pop}-{chrom}.sites")
    threads: 8
    log: "logs/{pop}-{chrom}.maf_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF
    shell:
        """
        # Use file list to get max/min depth
        NSAMS=$(cat {input} | wc -l)
        MIN_DEPTH=$NSAMS
        MAX_DEPTH=$((NSAMS * 10))
        MIN_IND=$((NSAMS / 2))

        # Get MAFs
        {params.ANGSD_DIR}/angsd \
        -bam {input} \
        -anc {params.REF} \
        -ref {params.REF} \
        -GL 1 \
        -P {threads} \
        -r {wildcards.chrom}:1- \
        -uniqueOnly 1 \
        -remove_bads 1 \
        -only_proper_pairs 1 \
        -trim 0 \
        -C 50 \
        -baq 1 \
        -minMapQ 20 \
        -minQ 20 \
        -minInd ${{MIN_IND}} \
        -doCounts 1 \
        -doMajorMinor 1 \
        -doMaf 1 \
        -skipTriallelic 1 \
        -SNP_pval 1e-6 \
        -setMaxDepth ${{MAX_DEPTH}} \
        -setMinDepth ${{MIN_DEPTH}} \
        -out {wildcards.pop}-{wildcards.chrom} 2> {log}

        # Print sites
        zcat {wildcards.pop}-{wildcards.chrom}.mafs.gz | awk 'NR > 1 {{print $1"\t"$2}}' > {output}

        # Remove temporary files
        rm {wildcards.pop}-{wildcards.chrom}.mafs.gz
        """

# Get depths at these sites
rule depth:
    input: list = lambda wildcards: OUT_DIR + f"/{wildcards.pop}.list", lr = OUT_DIR + "/{pop}-{chrom}.lr"
    output: temp(OUT_DIR + "/{pop}-{chrom}.depth")
    threads: 8
    log: "logs/{pop}-{chrom}.depth_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF, NGSPARALOG_DIR = NGSPARALOG_DIR
    shell:
        """
        # Make input bed
        awk '{{print $1"\t"$2-1"\t"$2}}' {input.lr} > {wildcards.pop}-{wildcards.chrom}.bed

        # Loop over files in input list
        for file in $(cat {input.list}) ; do
            # Compute mean depth at sites
            mosdepth -t {threads} --by {wildcards.pop}-{wildcards.chrom}.bed -n ${{file##*/}} $file
            # Extract depths
            zcat ${{file##*/}}.regions.bed.gz | cut -f4 > ${{file##*/}}-{wildcards.chrom}_depth.tmp
            # Remove temporary files
            rm ${{file##*/}}*regions* ${{file##*/}}*mosdepth*
        done

        # Remove temporary depth files
        rm {wildcards.pop}-{wildcards.chrom}.bed

        # Paste together and get rowmeans
        paste *{wildcards.pop}*{wildcards.chrom}_depth.tmp | \
        awk '{{sum = 0; for (i = 1; i <= NF; i++) sum += $i; sum /= NF; print sum}}' > {wildcards.pop}-{wildcards.chrom}_tmp_1

        # Get CHROM and POS columns for the cov file required by dupHMM
        awk '{{print $1"\t"$2}}' {input.lr} > {wildcards.pop}-{wildcards.chrom}_tmp_2

        # Paste into output
        paste {wildcards.pop}-{wildcards.chrom}_tmp_2 {wildcards.pop}-{wildcards.chrom}_tmp_1 > {output}

        # Remove all temporary files
        rm {wildcards.pop}*-{wildcards.chrom}_depth.tmp {wildcards.pop}-{wildcards.chrom}_tmp_1 {wildcards.pop}-{wildcards.chrom}_tmp_2
        """

# Run mpileup
rule mpileup:
    input: sites = OUT_DIR + "/{pop}-{chrom}.sites", list = lambda wildcards: OUT_DIR + f"/{wildcards.pop}.list"
    output: temp(OUT_DIR + "/{pop}-{chrom}.mpileup")
    log: "logs/{pop}-{chrom}.mpileup_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF
    shell:
        """
        # Get final position for bounding mpileup to the chromosome
        END=$(grep {wildcards.chrom} {params.REF}.fai | cut -f2)

        samtools mpileup -b {input.list} -l {input.sites} -r {wildcards.chrom}:1-${{END}}  -R -q 0 -Q 0--ff UNMAP,DUP > {output} 2> {log}
        """

# Run both steps of ngs paralog
rule ngsparalog:
    input: mpileup = OUT_DIR + "/{pop}-{chrom}.mpileup", list = lambda wildcards: OUT_DIR + f"/{wildcards.pop}.list"
    output: temp(OUT_DIR + "/{pop}-{chrom}.lr")
    log: "logs/{pop}-{chrom}.lr_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF, NGSPARALOG_DIR = NGSPARALOG_DIR
    shell:
        """
        # Get minimum number of individuals
        NSAMS=$(cat {input.list} | wc -l)
        MIN_IND=$((NSAMS / 2))

        # Calculate likelihood ratios
        {params.NGSPARALOG_DIR}/ngsParalog calcLR -infile {input.mpileup} -outfile {output} -minQ 30 -minind ${{MIN_IND}} -mincov 1 2> {log}
        """

# Train hmm by combining all contig estimates
rule hmm_train:
    input:
        lr = lambda wildcards: expand(OUT_DIR + "/{pop}-{chrom}.lr",pop=wildcards.pop, chrom=CHROMS),
        depth = lambda wildcards: expand(OUT_DIR + "/{pop}-{chrom}.depth",pop=wildcards.pop, chrom=CHROMS),
        list = lambda wildcards: OUT_DIR + f"/{wildcards.pop}.list"
    output: temp(OUT_DIR + "/{pop}.par")
    log: "logs/{pop}.par_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF, NGSPARALOG_DIR = NGSPARALOG_DIR
    shell:
        """
        # Make lr and depth inputs
        cat {input.lr} > {wildcards.pop}.all_lr
        cat {input.depth} > {wildcards.pop}.all_depth

        # Get N
        NSAMS=$(cat {input.list} | wc -l)

        Rscript {params.NGSPARALOG_DIR}/dupHMM.R  \
        --lrfile {wildcards.pop}.all_lr \
        --outfile {wildcards.pop} \
        --covfile {wildcards.pop}.all_depth \
        --n ${{NSAMS}} \
        --paramOnly 1 \
        --lrquantile 0.98 &> {log}

        # Remove temporary files
        rm {wildcards.pop}.all_lr {wildcards.pop}.all_depth
        """

# Rule to run dupHMM per chromosome
rule hmm_execute:
    input:
        lr = OUT_DIR + "/{pop}-{chrom}.lr",
        depth = OUT_DIR + "/{pop}-{chrom}.depth",
        par = lambda wildcards: OUT_DIR + f"/{wildcards.pop}.par",
        list = lambda wildcards: OUT_DIR + f"/{wildcards.pop}.list"
    output: OUT_DIR + "/masks/{pop}-{chrom}.rf"
    log: "logs/{pop}-{chrom}.rf_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF, NGSPARALOG_DIR = NGSPARALOG_DIR
    shell:
        """
        # Get N
        NSAMS=$(cat {input.list} | wc -l)

        # Run dupHMM
        Rscript {params.NGSPARALOG_DIR}/dupHMM.R  \
        --lrfile {input.lr} \
        --outfile {wildcards.pop}-{wildcards.chrom} \
        --covfile {input.depth} \
        --n ${{NSAMS}} \
        --paramfile {input.par} \
        --lrquantile 0.98 &> {log}
        """

# Rule to use dupHMM results to mask chromosome and output usable regions
# At this step we also combine the per population inputs into a single global mask
rule mask:
    input: lambda wildcards: expand(OUT_DIR + "/masks/{pop}-{chrom}.rf",pop=POPS,chrom=[wildcards.chrom])
    output: OUT_DIR + "/masks/{chrom}.regions"
    log: "logs/{chrom}.regions_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF, NGSPARALOG_DIR = NGSPARALOG_DIR
    shell:
        """
        # Dallaire et al. 2024 biorxiv, we take all deviant regions and pad them by 150 bp
        cat {input} | sort -k1,1 -k2,2n | awk '{{
        START = $2-150 ; if (START < 1) START = 1 ;
        print $1"\t"START"\t"$3+150 }}' > {wildcards.chrom}_regions_tmp

        # Use reference index to get bed for whole chromosome
        grep {wildcards.chrom} {params.REF}.fai | awk '{{print $1 "\t1\t" $2}}' > {wildcards.chrom}_chrom_tmp

        # Take inverse of regions over chrom to get accessible regions
        bedtools subtract -a {wildcards.chrom}_chrom_tmp -b {wildcards.chrom}_regions_tmp > {output}

        # Cleanup
        rm {wildcards.chrom}_regions_tmp {wildcards.chrom}_chrom_tmp
        """

# Rule to index regions files for use by angsd later
rule index:
    input: OUT_DIR + "/masks/{chrom}.regions"
    output: OUT_DIR + "/masks/{chrom}.regions.idx"
    log: "logs/{chrom}.index_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF, NGSPARALOG_DIR = NGSPARALOG_DIR
    shell:
        """
        {params.ANGSD_DIR}/angsd sites index {input} 2> {log}
        sleep 1
        """

# Rule to make windows
rule make_windows:
    input: REF
    output: OUT_DIR + "/masks/windows.bed",
    shell:
        """
        set +o pipefail
        # Get genome file from fasta index
        cut -f1,2 {input}.fai | head -n 40 > genome
        # Make windows of 100kb for it
        bedtools makewindows -g genome -w 100000 > {output}
        """

# Rule to calculate accessible sites per window with bedtools
rule window_access:
    input:
        regions = OUT_DIR + "/masks/{chrom}.regions",
        windows = OUT_DIR + "/masks/windows.bed"
    output: OUT_DIR + "/masks/{chrom}.access"
    shell:
        """
        # Now, intersect that over the genomic windows, outputting the amount of overlap
        bedtools coverage -hist -a {input.windows} -b {input.regions} | \
        grep -v "all" | \
        awk '$4 == 1' | \
        cut -f1,2,3,5 > {output}
        """
