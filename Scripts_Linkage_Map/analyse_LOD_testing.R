
setwd("/Volumes/Synclair/Trout_Linked_Selection/Analysis/linkage_map")
library(ggplot2)
library(magrittr)
library(dplyr)

data<-read.table("LOD_testing.txt",header=F) 
colnames(data) <- c("snps","chrom","lg","lod")
lengths <- read.table("../References/GCF_901001165.1_fSalTru1.1_genomic.fna.fai")[1:40,1:2]
colnames(lengths) <- c("chrom","length")

# How many chromosomes with multiple LGs for this LOD

data %>%
  filter(lg != 0) %>%
  group_by(lod) %>%
  count(lg) %>% 
  filter(n>1) %>%
  ungroup() %>%
  group_by(lod) %>%
  dplyr::summarise(doubles=n())
# So an LOD of 4 is enough to remove anything suspicious

# At 4, what coverage do we get of each chromosome
data %>%
  filter(lod==4,lg!=0) %>%
  group_by(chrom) %>%
  dplyr::summarise(snps=sum(snps)) %>%
  merge(.,lengths) %>%
  mutate(snps_per_mb=snps/length*1e6) %>%
  ggplot(aes(x=snps_per_mb)) + geom_histogram()

# So realistically, we will be getting at least 3 markers per mb
# Great!

# How many markers are not in a linkage group?
data %>%
  filter(lod==4) %>%
  mutate(NotIn=ifelse(lg==0,T,F)) %>%
  group_by(NotIn) %>%
  dplyr::summarise(sum(snps))
# So 49/9576 (0.51 %) of SNPs are in no linkage group, we can skip joinsingles2all step
