# Project: Trout linked selection
# Date: 2025-03-31
# Author: Oliver Stuart

# Snakefile to calculate genomic stats from bam files. Some of the input files are
# created by Scripts/ngsparalog.smk: namely the chromosome masks. Future versions of
# this pipeline will probably incorporate these two snakefiles into one. This
# file begins by defining two arrays, one of prefixes for all populations to be
# analysed and one for all chromosomes to be analysed. The following outputs are
# generated for all {population}*{chrom} combination in 100 kb windows:
    # Diversity statistics: pi, theta, D
# For every unique {population} pair and {chrom}, also in 100 kb windows:
    # Differentiation: Fst
    # Divergence: Dxy, also produced as per-site estimates

# For full explanations of all steps, you can check the documentation from the
# angsd website:
    # Diversity: https://www.popgen.dk/angsd/index.php/Thetas,Tajima,Neutrality_tests
    # Fst: https://www.popgen.dk/angsd/index.php/Fst
    # Allele frequencies: https://www.popgen.dk/angsd/index.php/Allele_Frequencies
    # Genotype likelihoods: https://www.popgen.dk/angsd/index.php/Genotype_Likelihoods
    # Site masking: https://www.popgen.dk/angsd/index.php/Sites
    # Filters: https://www.popgen.dk/angsd/index.php/Filters
# Calculating dxy using per site allele frequencies:
    # https://github.com/mfumagalli/ngsPopGen/blob/master/scripts/calcDxy.

    
###########################################################
###########################################################
###                 VARIABLES AND ARRAYS                ###
###########################################################
###########################################################


# Directories
HOME_DIR="/workspace/home/ostuart"
REF_DIR=HOME_DIR + "/References"
OUT_DIR=HOME_DIR + "/Trout_Linked_Selection"
BAM_DIR=HOME_DIR + "/Trout_BAMs"
ANGSD_DIR=HOME_DIR + "/Software/angsd"

# Objects
REF=REF_DIR + "/GCF_901001165.1_fSalTru1.1_genomic.fna"

# Arrays for expansion
POPS = [
    "RO_A", "RO_B",
    "EF_A", "EF_B",
    "CT_A", "CT_B",
    "RY_A", "RY_B",
    "WE_A", "WE_B"
    ]

CHROMS = [
    "NC_042957.1", "NC_042958.1", "NC_042959.1", "NC_042960.1",
    "NC_042961.1", "NC_042962.1", "NC_042963.1", "NC_042964.1",
    "NC_042965.1", "NC_042966.1", "NC_042967.1", "NC_042968.1",
    "NC_042969.1", "NC_042970.1", "NC_042971.1", "NC_042972.1",
    "NC_042973.1", "NC_042974.1", "NC_042975.1", "NC_042976.1",
    "NC_042977.1", "NC_042978.1", "NC_042979.1", "NC_042980.1",
    "NC_042981.1", "NC_042982.1", "NC_042983.1", "NC_042984.1",
    "NC_042985.1", "NC_042986.1", "NC_042987.1", "NC_042988.1",
    "NC_042989.1", "NC_042990.1", "NC_042991.1", "NC_042992.1",
    "NC_042993.1", "NC_042994.1", "NC_042995.1", "NC_042996.1"
    ]

# Test arrays
#POPS = ["CT_A","RO_B","WE_A"]
#CHROMS = ["NC_042996.1"]


###########################################################
###########################################################
###                   OUTPUT VARIABLES                  ###
###########################################################
###########################################################


# Expand pi outputs
PI_PATTERN = OUT_DIR + "/{population}-{chrom}.pestPG"
PI_OUT = expand(PI_PATTERN, population=POPS, chrom=CHROMS)

# Use itertools to get pair variable defining non-redundant pairs of populations
import itertools
POP_PAIRS = ["{}-{}".format(*sorted(pair)) for pair in itertools.combinations(POPS, 2)]

# Expand fst outputs
FST_PATTERN = OUT_DIR + "/{pop_pair}-{chrom}.fst_window"
FST_OUT = expand(FST_PATTERN, pop_pair=POP_PAIRS,chrom=CHROMS)

# Expand dxy outputs
METHODS = ["site", "window"]
DXY_PATTERN = OUT_DIR + "/{pop_pair}-{chrom}.{method}_dxy"
DXY_OUT = expand(DXY_PATTERN, pop_pair=POP_PAIRS, chrom=CHROMS, method=METHODS)

# Expand neutral SAF outputs
SAF_PATTERN = OUT_DIR + "/{population}-{chrom}_neutral.sfs"
SAF_OUT = expand(SAF_PATTERN, population=POPS, chrom=CHROMS)

# Expand SFS outputs
SFS_PATTERN = OUT_DIR + "/{population}_neutral_global.sfs"
SFS_OUT = expand(SFS_PATTERN, population=POPS)

###########################################################
###########################################################
###                    WORKFLOW SETUP                   ###
###########################################################
###########################################################


# Constrain wildcards to avoid anything expanding in ways it shouldn't
wildcard_constraints:
    chrom = "NC_.*.1",
    population = r"[a-zA-Z]{2}_[AB]",
    pop_pair = r"[a-zA-Z]{2}_[AB]-[a-zA-Z]{2}_[AB]"

# Final rule
rule all:
    input:
#        PI_OUT,
#        SAF_OUT,
        SFS_OUT,
#        FST_OUT,
#        DXY_OUT,

# Rule to take find all bams for each population and produce lists
rule list:
    output: OUT_DIR + "/{population}.list"
    params: BAM_DIR = BAM_DIR
    shell:
        """
        find {params.BAM_DIR} -name *{wildcards.population}*.bam > {output}
        """


###########################################################
###########################################################
###                   SAF PREPARATION                   ###
###########################################################
###########################################################


# Make SAF files per population
# Do NOT fold here, we need sites unfolded before we intersect them for each population pair
rule saf:
    input:
        list = OUT_DIR + "/{population}.list",
        mask = OUT_DIR + "/masks/{chrom}.regions"
    output: OUT_DIR + "/{population}-{chrom}.saf.idx"
    threads: 8
    log: OUT_DIR + "/logs/{population}-{chrom}.saf_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF
    shell:
        """
        # Use file list to get max/min depth
        NSAMS=$(cat {input.list} | wc -l)
        MIN_DEPTH=$NSAMS
        MAX_DEPTH=$((NSAMS * 10))


        {params.ANGSD_DIR}/angsd \
        -bam {input.list} \
        -doSaf 1 \
        -anc {params.REF} \
        -ref {params.REF} \
        -GL 1 \
        -P {threads} \
        -r {wildcards.chrom}:1- \
        -sites {input.mask} \
        -uniqueOnly 1 \
        -remove_bads 1 \
        -only_proper_pairs 1 \
        -trim 0 \
        -C 50 \
        -baq 1 \
        -minMapQ 20 \
        -minQ 20 \
        -minInd 5 \
        -doCounts 1 \
        -setMaxDepth ${{MAX_DEPTH}} \
        -setMinDepth ${{MIN_DEPTH}} \
        -out {wildcards.population}-{wildcards.chrom} 2> {log}
        """


###########################################################
###########################################################
###               NUCLEOTIDE DIVERSITY                  ###
###########################################################
###########################################################


# Estimate sfs as input for theta estimation
# Fold HERE
rule sfs:
    input: OUT_DIR + "/{population}-{chrom}.saf.idx"
    output: OUT_DIR + "/{population}-{chrom}.sfs"
    threads: 8
    log: OUT_DIR + "/logs/{population}-{chrom}.sfs_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    shell:
        """
        {params.ANGSD_DIR}/misc/realSFS {input} \
        -P {threads} \
        -fold 1 \
        -maxIter 100 > {output} 2> {log}
        """

# Combine all chromosome SAF files per population into single global SFS
rule sfs_combine:
    input: lambda wildcards: expand(OUT_DIR + "/{population}-{chrom}.sfs", population=[wildcards.pop], chrom=CHROMS)
    output: OUT_DIR + "/{population}_global.sfs"
    params: OUT_DIR = OUT_DIR
    shell:
        """
        cat {input} | awk '
        {{
            for (i=1; i<=NF; i++) sum[i]+=$i
        }}
        END {{
            for (i=1; i<=length(sum); i++) printf "%s ", sum[i];
            print ""
        }}' > {output}
        """

# Use global SFS to calculate per site thetas
rule thetas:
    input:
        SFS = OUT_DIR + "/{population}_global.sfs",
        SAF = OUT_DIR + "/{population}-{chrom}.saf.idx"
    output: OUT_DIR + "/{population}-{chrom}.thetas.idx", OUT_DIR + "/{population}-{chrom}.thetas.gz"
    log: OUT_DIR + "/logs/{population}-{chrom}.theta_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    shell:
        """
        {params.ANGSD_DIR}/misc/realSFS saf2theta {input.SAF} \
        -sfs {input.SFS} \
        -outname {wildcards.population}-{wildcards.chrom} 2> {log}
        """

# Use thetas output to get windowed estimates
rule theta_windows:
    input: idx = OUT_DIR + "/{population}-{chrom}.thetas.idx", gz = OUT_DIR + "/{population}-{chrom}.thetas.gz"
    output: OUT_DIR + "/{population}-{chrom}.pestPG"
    log: OUT_DIR + "/logs/{population}-{chrom}.window_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    shell:
        """
        {params.ANGSD_DIR}/misc/thetaStat do_stat {input.idx} \
        -win 10000 \
        -step 10000 \
        -outnames {wildcards.population}-{wildcards.chrom} 2> {log}
        """


###########################################################
###########################################################
###                       FST                           ###
###########################################################
###########################################################


# Get 2D SFS for all chroms for all population pairs defined
# Fold HERE
rule sfs_pairwise:
    input:
        pop1_saf = lambda wildcards: OUT_DIR + f"/{wildcards.pop_pair.split('-')[0]}-{wildcards.chrom}.saf.idx",
        pop2_saf = lambda wildcards: OUT_DIR + f"/{wildcards.pop_pair.split('-')[1]}-{wildcards.chrom}.saf.idx"
    output: OUT_DIR + "/{pop_pair}-{chrom}.sfs"
    log: OUT_DIR + "/logs/{pop_pair}-{chrom}.sfs_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    threads: 12
    shell:
        """
        {params.ANGSD_DIR}/misc/realSFS \
        {input.pop1_saf} \
        {input.pop2_saf} \
        -fold 1 \
        -cores {threads} \
        -r {wildcards.chrom} > {output} 2> {log}
        """

# Combine 2D SFS per pair across all chroms
rule sfs_pairwise_global:
    input: lambda wc: [f"{OUT_DIR}/{wc.pop_pair}-{chrom}.sfs" for chrom in CHROMS]
    output: OUT_DIR + "/{pop_pair}-global.sfs"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    shell:
        """
        cat {input} | awk '
        {{
            for (i=1; i<=NF; i++) sum[i]+=$i
        }}
        END {{
            for (i=1; i<=length(sum); i++) printf "%s ", sum[i];
            print ""
        }}' > {output}
        """

# Use global sfs as prior to produce angsd fst files
rule fst_input:
    input:
        pop1_saf = lambda wildcards: OUT_DIR + f"/{wildcards.pop_pair.split('-')[0]}-{wildcards.chrom}.saf.idx",
        pop2_saf = lambda wildcards: OUT_DIR + f"/{wildcards.pop_pair.split('-')[1]}-{wildcards.chrom}.saf.idx",
        global_sfs = OUT_DIR + "/{pop_pair}-global.sfs"
    output: temp(OUT_DIR + "/{pop_pair}-{chrom}.fst.idx")
    log: OUT_DIR + "/logs/{pop_pair}-{chrom}.fst_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    threads: 1
    shell:
        """
        {params.ANGSD_DIR}/misc/realSFS fst index \
        {input.pop1_saf} \
        {input.pop2_saf} \
        -sfs {input.global_sfs} \
        -fstout {wildcards.pop_pair}-{wildcards.chrom} 2> {log}
        """

# Produce windowed fst files for all pairs and all chroms
rule fst_windows:
    input: OUT_DIR + "/{pop_pair}-{chrom}.fst.idx"
    output: OUT_DIR + "/{pop_pair}-{chrom}.fst_window"
    log: OUT_DIR + "/logs/{pop_pair}-{chrom}.fst_window_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    threads: 1
    shell:
        """
        {params.ANGSD_DIR}/misc/realSFS fst stats2 \
        {input} \
        -win 100000 -step 100000 > {output} 2> {log}
        """


###########################################################
###########################################################
###                         DXY                         ###
###########################################################
###########################################################


# Produce allele frequency estimates for all individuals simultaneously
rule all_freqs:
    input: expand(OUT_DIR + "/{population}.list",population=POPS)
    output: temp(OUT_DIR + "/combined_{chrom}.mafs.gz")
    threads: 8
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF
    log: OUT_DIR + "/logs/combined_{chrom}.mafs_log"
    shell:
        """
        # Combine all lists into one big list
        cat {input} > combined.list

        # Use file list to get max/min depth
        NSAMS=$(cat combined.list | wc -l)
        MIN_DEPTH=$NSAMS
        MAX_DEPTH=$((NSAMS * 10))

        {params.ANGSD_DIR}/angsd \
        -bam combined.list \
        -doMaf 1 \
        -doMajorMinor 1 \
        -anc {params.REF} \
        -ref {params.REF} \
        -GL 1 \
        -P {threads} \
        -r {wildcards.chrom}:1- \
        -rmTriallelic \
        -SNP_pval 1e-6 \
        -uniqueOnly 1 \
        -remove_bads 1 \
        -only_proper_pairs 1 \
        -trim 0 \
        -C 50 \
        -baq 1 \
        -minMapQ 20 \
        -minQ 20 \
        -minInd 50 \
        -doCounts 1 \
        -setMaxDepth ${{MAX_DEPTH}} \
        -setMinDepth ${{MIN_DEPTH}} \
        -out combined_{wildcards.chrom} 2> {log}
        """

# Use population masks to select specific sites and index
rule sites_index:
    input:
        all_mafs = OUT_DIR + "/combined_{chrom}.mafs.gz",
        mask = OUT_DIR + "/masks/{chrom}.regions"
    output: OUT_DIR + "/{chrom}.sites"
    threads: 1
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    log: OUT_DIR + "/logs/{chrom}.sites.log"
    shell:
        """
        # Extract sites for this chromosome
        zcat {input.all_mafs} | \
        awk 'NR > 1 {{print $1 "\t" $2-1 "\t" $2 "\t" $3 "\t" $4}}' > tmp_{wildcards.chrom}

        # Remove sites in this population's mask
        bedtools intersect -a tmp_{wildcards.chrom} -b {input.mask} | \
        cut -f1,3,4,5 > {wildcards.chrom}.sites

        # Now use angsd to index
        {params.ANGSD_DIR}/angsd sites index {wildcards.chrom}.sites 2> {log}

        # Clean up
        rm tmp_{wildcards.chrom}
        """

# Use these to produce allele frequency estimates per population
rule pop_freqs:
    input:
        list = OUT_DIR + "/{population}.list",
        sites = OUT_DIR + "/{chrom}.sites"
    output: OUT_DIR + "/{population}-{chrom}.mafs.gz"
    threads: 8
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF
    log: OUT_DIR + "/logs/{population}_{chrom}.mafs.log"
    shell:
        """
        # Use file list to get max/min depth
        NSAMS=$(cat {input.list} | wc -l)
        MIN_DEPTH=$NSAMS
        MAX_DEPTH=$((NSAMS * 10))

        {params.ANGSD_DIR}/angsd \
        -bam {input.list} \
        -doMaf 1 \
        -doMajorMinor 3 \
        -anc {params.REF} \
        -ref {params.REF} \
        -GL 1 \
        -P {threads} \
        -r {wildcards.chrom}:1- \
        -sites {input.sites} \
        -rmTriallelic \
        -uniqueOnly 1 \
        -remove_bads 1 \
        -only_proper_pairs 1 \
        -trim 0 \
        -C 50 \
        -baq 1 \
        -minMapQ 20 \
        -minQ 20 \
        -minInd 5 \
        -doCounts 1 \
        -setMaxDepth ${{MAX_DEPTH}} \
        -setMinDepth ${{MIN_DEPTH}} \
        -out {wildcards.population}-{wildcards.chrom} 2> {log}
        """

# Rule to calculate Dxy with a custom script
rule dxy:
    input:
        pop1_mafs = lambda wildcards: OUT_DIR + f"/{wildcards.pop_pair.split('-')[0]}-{wildcards.chrom}.mafs.gz",
        pop2_mafs = lambda wildcards: OUT_DIR + f"/{wildcards.pop_pair.split('-')[1]}-{wildcards.chrom}.mafs.gz",
        windows = OUT_DIR + "/masks/{chrom}.access",
        script = OUT_DIR + "/Scripts/calc_dxy.R"
    output: OUT_DIR + "/{pop_pair}-{chrom}.site_dxy", OUT_DIR + "/{pop_pair}-{chrom}.window_dxy"
    log: OUT_DIR + "/logs/{pop_pair}-{chrom}.dxy.log"
    shell:
        """
        Rscript {input.script} -a {input.pop1_mafs} -b {input.pop2_mafs} -w {input.windows} -o {wildcards.pop_pair}-{wildcards.chrom} &> {log}
        """


###########################################################
###########################################################
###               NEUTRAL SAF PREPARATION               ###
###########################################################
###########################################################


# Make SAF neutral files per population
rule neutral_saf:
    input:
        list = OUT_DIR + "/{population}.list",
        mask = OUT_DIR + "/masks/{chrom}_neutral.regions"
    output: OUT_DIR + "/{population}-{chrom}_neutral.saf.idx"
    threads: 8
    log: OUT_DIR + "/logs/{population}-{chrom}_neutral.saf_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR, REF = REF
    shell:
        """
        # Use file list to get max/min depth
        NSAMS=$(cat {input.list} | wc -l)
        MIN_DEPTH=$NSAMS
        MAX_DEPTH=$((NSAMS * 10))


        {params.ANGSD_DIR}/angsd \
        -bam {input.list} \
        -doSaf 1 \
        -anc {params.REF} \
        -ref {params.REF} \
        -GL 1 \
        -P {threads} \
        -r {wildcards.chrom}:1- \
        -sites {input.mask} \
        -uniqueOnly 1 \
        -remove_bads 1 \
        -only_proper_pairs 1 \
        -trim 0 \
        -C 50 \
        -baq 1 \
        -minMapQ 20 \
        -minQ 20 \
        -minInd 5 \
        -doCounts 1 \
        -setMaxDepth ${{MAX_DEPTH}} \
        -setMinDepth ${{MIN_DEPTH}} \
        -out {wildcards.population}-{wildcards.chrom}_neutral 2> {log}

        sleep 3s
        """

# Use SAF files to estimate neutral SFS
rule sfs_neutral:
    input: OUT_DIR + "/{population}-{chrom}_neutral.saf.idx"
    output: OUT_DIR + "/{population}-{chrom}_neutral.sfs"
    threads: 8
    log: OUT_DIR + "/logs/{population}-{chrom}_neutral.sfs_log"
    params: OUT_DIR = OUT_DIR, ANGSD_DIR = ANGSD_DIR
    shell:
        """
        {params.ANGSD_DIR}/misc/realSFS {input} \
        -P {threads} \
        -fold 1 \
        -maxIter 250 > {output} 2> {log}
        """

# Combine all neutral SAFs
rule sfs_neutral_combine:
    input: lambda wildcards: expand(OUT_DIR + "/{population}-{chrom}_neutral.sfs", population=[wildcards.population], chrom=CHROMS)
    output: OUT_DIR + "/{population}_neutral_global.sfs"
    shell:
        """
        cat {input} | awk '
        {{
            for (i=1; i<=NF; i++) sum[i]+=$i
        }}
        END {{
            for (i=1; i<=length(sum); i++) printf "%s ", sum[i];
            print ""
        }}' > {output}
        """
