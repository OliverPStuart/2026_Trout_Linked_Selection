# Script to analyse depth in parental genotypes for S. trutta linkage map

setwd("/Volumes/Synclair/Trout_Linked_Selection/")

library(ggplot2)
library(magrittr)
library(dplyr)

# Read in depth file
depths <- read.table("Variants/out.gdepth",header=T,stringsAsFactors = F) %>%
  filter(SRR5236905 > 9 &
           SRR5236906 > 9 &
           SRR5236907 > 9 &
           SRR5236908 > 9)

# Make small metadata table
metadata <- data.frame(Sample=paste0("SRR523690",c(5:8)),
                       Family=c(4,2,4,2),
                       Facet_ID=c("Male - Atlantic","Male - Mediterranean",
                                  "Female - Mediterranean", "Female - Atlantic"))

# Plot per sample genotype depth
depth_plot <- depths %>%
  tidyr::pivot_longer(.,starts_with("SRR523690"),
                      names_to="Sample",values_to="Depth") %>%
  merge(.,metadata,by="Sample") %>%
  ggplot(aes(x=Depth)) + 
  geom_histogram(colour="black",aes(fill=as.factor(Family)),
                 bins=70) + 
  scale_x_continuous(limits=c(0,200),expand=c(0,0)) + 
  facet_wrap(~Facet_ID,ncol=1) + 
  theme_bw() + 
  scale_fill_manual(values=c("cornflowerblue","turquoise3"),
                    breaks=c(2,4),
                    labels=c("Family 2","Family 4")) + 
  labs(x="Genotype depth",
       y=expression(Count ~ "(" %*% 1000 ~ ")")) + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.title = element_blank()) + 
  scale_y_continuous(breaks=10000*0:5,
                     labels=c(0:5)) + 
  geom_vline(xintercept=c(40,60),linetype="dashed")

png("Figures/linkage_parent_depths.png",res=300,width=6,height=6,units='in')
plot(depth_plot)
dev.off()

# How many variants are actually in this range
variants <- depths %>%
  tidyr::pivot_longer(.,starts_with("SRR523690"),
                      names_to="Sample",values_to="Depth") %>%
  filter(Depth > 39 & Depth < 61) %>%
  group_by(CHROM,POS) %>%
  mutate(N_Sample=n()) %>%
  ungroup %>% filter(N_Sample == 4) %>%
  select(CHROM,POS) %>% unique 
#nrow(variants) # [1] 28965

# Write this list of variants
write.table(variants,"Variants/good_depth_vars",
            col.names=F,row.names=F,sep="\t",quote=F)
