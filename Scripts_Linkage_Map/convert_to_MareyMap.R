
# Using the final lgs from LepMap3 to prepare a data table for MareyMap

setwd("/Volumes/Synclair/Trout_Linked_Selection/Analysis/linkage_map")
library(ggplot2)
library(magrittr)
library(dplyr)
library(patchwork)

# Functions
`%ni%` <- Negate(`%in%`)

# Get chromosome metadata
lengths <- read.table("../../References/GCF_901001165.1_fSalTru1.1_genomic.fna.fai")[1:40,1:2]
colnames(lengths) <- c("CHR","LEN")

# Get number of lgs
n_lgs <- length(list.files(pattern="order_family_2.*txt"))

# Get SNPs
snps <- read.table("snps_family_2.txt",header=F,skip=1)
snps$NUM=1:nrow(snps)
colnames(snps)[1:2] <- c("CHR","POS")

# List of mismapped ones
remove <- c(1363,1361,1360,1359,700,684,400,401,805,809,791,723,2008,1597,1598,
            1671,1641,1133,1674,1742,2228,2302,1804,1805,2155,2133,165,148,919,
            898,910,534,542,1159,1160,1357,1366,1369:1373,1376,1378,1381,1382,
            1384,1389,1391,627,637,638,639,640,642,643,1001,90,396,404,416,
            705,730,763,764,766,769,771,773,774,777,778,780,781,782,784,1341,
            1142,1688,2278,194,151,841)

for(i in 1:n_lgs){

# Which LG
lg=i

# Get distances
dist <- read.table(paste0("order_family_2_lg_",lg,".txt"),skip=2)[,c(1,2,3)]
colnames(dist) <- c("NUM","MALE_POS","FEMALE_POS")
dist <- dist %>% filter(NUM %ni% remove)

# Which chrom is it?
CHR <- merge(dist,snps) %>%
  # Filter out any likely errors
  group_by(CHR) %>% 
  mutate(N=n()) %>%
  ungroup %>%
  filter(N > 30) %>%
  pull(CHR) %>% unique

# Get markers on this chrom
markers <- merge(dist,snps) %>%
  # Filter out any likely errors
  group_by(CHR) %>% 
  mutate(N=n()) %>%
  ungroup %>%
  filter(N > 30,
         NUM %ni% remove) %>%
  mutate(AVE=(MALE_POS+FEMALE_POS)/2) %>%
  mutate(AVE=AVE-min(AVE))

# Check if order is decreasing, if it is, then flip it around
if(markers$AVE[1] > markers$AVE[nrow(markers)]){
  
  markers$AVE <- (markers$AVE * - 1) + max(markers$AVE)
  
}

# Now map the actual markers to the chromosomes
plot_dist <- markers %>%
  ggplot(aes(x=POS)) +
  geom_point(aes(y=AVE),colour="purple") + 
  facet_wrap(~CHR,ncol=1) + 
  theme_bw() + 
  labs(x="Location",y="Distance") +
  scale_x_continuous(limits=c(0,lengths$LEN[lengths$CHR==CHR])) + 
  theme(legend.position="none")

# Now make a plot of the positions on the chromosome
plot_location <- ggplot() + 
  geom_rect(data=data.frame(xmin=0,xmax=lengths$LEN[lengths$CHR==CHR],ymin=0,ymax=1),
            aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
            fill="lightgrey",
            colour="black") +
  scale_x_continuous(limits=c(0,lengths$LEN[lengths$CHR==CHR])) +
  geom_segment(data=markers,
               mapping=aes(x=POS,xend=POS,y=0,yend=1),colour="black") +
  theme_void() + 
  theme(legend.position="none")

final_plot <- plot_location + plot_spacer() + plot_dist + plot_layout(ncol=1,heights=c(1,-0.2,10))


png(paste0("../../Figures/lgs/lg_",i,"_pruned.png"),
    res=300,width=6,height=6,units='in')
plot(final_plot)
dev.off()

#markers %>% select(NUM,CHR,POS,AVE) %>% arrange(POS) %>% mutate(DIFF=lead(AVE)-AVE) %>% print(n=Inf)
  
}

# These are all good, so let's format all the data into a single table for MareyMap

# However, some need to be flipped, genetic and physical distance have to be both increasing

for(i in 1:n_lgs){
  
  # Get distances
  dist <- read.table(paste0("order_family_2_lg_",i,".txt"),skip=2)[,c(1,2,3)]
  colnames(dist) <- c("NUM","MALE_POS","FEMALE_POS")
  dist <- dist %>% filter(NUM %ni% remove)
  
  # Get markers on this chrom
  markers <- merge(dist,snps) %>%
    # Filter out any likely errors
    group_by(CHR) %>% 
    mutate(N=n()) %>%
    ungroup %>%
    filter(N > 30,
           NUM %ni% remove) %>%
    mutate(AVE=(MALE_POS+FEMALE_POS)/2) %>%
    mutate(AVE=AVE-min(AVE)) %>%
    select(CHR,POS,NUM,AVE)
  
  # Check if order is decreasing, if it is, then flip it around
  if(markers$AVE[1] > markers$AVE[nrow(markers)]){
    
    markers$AVE <- (markers$AVE * - 1) + max(markers$AVE)
    
  }
  
  # Tmp file
  assign(paste0("lg_data_",i),markers)

}

all_lgs <- as.data.frame(do.call(rbind,mget(ls(pattern="^lg_data_"))))
rm(list=ls(pattern="^lg_data_"))

# Now format this into a MareyMap file following the vignette 

all_lgs %>%
  mutate(set="Salmo trutta",
         map=CHR,
         mkr=paste0("SNP",NUM),
         phys=POS,
         gen=AVE) %>%
  select(set,map,mkr,phys,gen) %>%
  write.table(.,"marey_data.txt",quote=T,sep=" ",col.names=T,row.names=F)

# Also generate the list of positions (window midpoints) to estimate rates for
midpoints <- data.frame(map=character(),
                        phys=numeric())

scale=1e6
options(scipen = 999)

for(i in 1:nrow(lengths)){
  
  if(lengths$CHR[i] %ni% all_lgs$CHR){next}
  
  # Make data.frame
  tmp <- data.frame(map=lengths$CHR[i],
                    phys=seq(scale/2,lengths$LEN[i],scale))
  
  # Get min and max marker positions for this chromosome
  min_ <- all_lgs %>% filter(CHR == lengths$CHR[i]) %>% slice_min(POS) %>% pull(POS)
  max_ <- all_lgs %>% filter(CHR == lengths$CHR[i]) %>% slice_max(POS) %>% pull(POS)
  
  # Remove any midpoint that falls outside these windows
  tmp <- tmp %>% filter(phys > min_, phys < max_)
  
  # Attach to existing data
  midpoints <- rbind(midpoints,tmp)
  
}

write.table(midpoints,paste0("window_midpoints_",scale,".txt"),
            quote=T,sep=" ",col.names=T,row.names=F)
