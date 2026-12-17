
setwd("/Volumes/Synclair/Trout_Linked_Selection/Analysis/linkage_map")
library(ggplot2)
library(magrittr)
library(dplyr)
library(patchwork)

# Functions
`%ni%` <- Negate(`%in%`)

# Make figure directory
dir.create("../../Figures/lgs",showWarnings = F)

# Get chromosome metadata
lengths <- read.table("../../References/GCF_901001165.1_fSalTru1.1_genomic.fna.fai")[1:40,1:2]
colnames(lengths) <- c("CHR","LEN")

# Get number of lgs
n_lgs <- length(list.files(pattern="order_family_2.*txt"))

# Get SNPs
snps <- read.table("snps_family_2.txt",header=F,skip=1)
snps$NUM=1:nrow(snps)
colnames(snps)[1:2] <- c("CHR","POS")

# Initialise list of markers to be removed?
removed <- c()

for(lg in 1:n_lgs){
  
  # Get distances
  dist <- read.table(paste0("order_family_2_lg_",lg,".txt"),skip=2)[,c(1,2,3)]
  colnames(dist) <- c("NUM","MALE_POS","FEMALE_POS")
  dist$ORD=1:nrow(dist)
  dist <- dist %>% mutate(AVE_POS=(MALE_POS+FEMALE_POS)/2)
  
  # Do the LepWrap inspired check for too much distance between markers
  dist$Pass_M<-T
  dist$Pass_F<-T
  
  # if the percent threshold is given as an integer, convert it to a decimal
  dist_thresh <- 0.10 # How distant must two markers be to flag a problem?
  edge_length <- 0.10 # How much of the ends of chromosomes are we looking at here?
  
  for(sex in c(2,3)){
    
    dist_thresh_all <- c(
      abs(max(dist[, sex]) - min(dist[, sex])) * dist_thresh
    )
    
    n_markers <- nrow(dist)
    forward_start <- round(n_markers * edge_length, digits = 0)
    reverse_start <- round(n_markers - forward_start, digits = 0)
    
    # trim beginning
    for(a in forward_start:2){ #first n% of total markers from the beginning
      # difference between two points
      diff <- abs(dist[a-1,sex]-dist[a,sex]) # difference between two points
      if( diff > dist_thresh_all ){ # is the difference between the two points > distance argument?
        dist[(a-1):1, sex+4] <- FALSE # all markers BEFORE it as FAIL
        break()
      }
    }
    # trim end
    for(z in reverse_start:(n_markers-1)){ #last n% total markers starting from the back edge going out
      diff <- abs(dist[z+1,sex]-dist[z,sex]) # difference between two points
      if( diff > dist_thresh_all ){ # is the difference between the two points > distance argument?
        dist[(z+1):n_markers, sex+4] <- FALSE # all markers AFTER it as FAIL
        break()
      }
    }
    
  }
  
  
  # Plot distances of sequentially ordered markers
  ge_dist <- ggplot(dist,aes(x=ORD)) +
    geom_point(aes(y=MALE_POS,shape=Pass_M),colour="red") + 
    geom_point(aes(y=FEMALE_POS,shape=Pass_F),colour="blue") + 
    theme_bw() + 
    labs(x="Order",y="Distance") + 
    scale_shape_manual(breaks=c(T,F),values=c(1,4)) + 
    theme(legend.position="none")
  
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
    filter(N > 30)
  
  # Make plot of marker locations
  marker_location <- ggplot() + 
    geom_rect(data=data.frame(xmin=0,xmax=lengths$LEN[lengths$CHR==CHR],ymin=0,ymax=1),
              aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
              fill="lightgrey",
              colour="black") +
    scale_x_continuous(limits=c(0,lengths$LEN[lengths$CHR==CHR])) +
    geom_segment(data=markers,
                 mapping=aes(x=POS,xend=POS,y=0,yend=1,colour=(Pass_M+Pass_F)!=2)) +
    theme_void() + 
    theme(legend.position="none") +
    scale_colour_manual(values=c("black","red"))
  
  # Now map the actual markers to the chromosomes
  bp_dist <- markers %>%
    ggplot(aes(x=POS)) +
    geom_point(aes(y=MALE_POS,shape=Pass_M),colour="red") + 
    geom_point(aes(y=FEMALE_POS,shape=Pass_F),colour="blue") + 
    facet_wrap(~CHR,ncol=1) + 
    theme_bw() + 
    labs(x="Location",y="Distance") +
    scale_x_continuous(limits=c(0,lengths$LEN[lengths$CHR==CHR])) + 
    scale_shape_manual(breaks=c(T,F),values=c(1,4)) + 
    theme(legend.position="none")
  
  p_ <- plot_spacer() + marker_location + 
    ge_dist + bp_dist + plot_layout(nrow=2,axes="collect",heights=c(1,20))
  
  # What chromosome is it?
  chrom <- markers %>% pull(CHR) %>% unique
  
  # Save figure
  png(paste0("../../Figures/lgs/",chrom,"_marker_plot_family_2_lg_",lg,".png"),res=300,
      width=8,height=5,units='in')
  plot(p_)
  dev.off()
  
  # Now which markers don't pass?
  removed <- c(removed,
               markers$NUM[markers$Pass_M==F | markers$Pass_M==F])
  
}

write.table(snps[sort(removed),c(1,2)],
            file="snps_to_remove.txt",
            sep="\t",col.names=F,row.names=F,quote=F)


# Now analyse the stderr of the order process, looking for samples that consistently have lots of recombination
results <- data.frame(Sample=character(),
                      N=numeric(),
                      Prob=numeric())
for(lg in 1:n_lgs){
  
  # Get data
  text_ <- readLines(paste0("order_",lg,".log"))
  text_ <- strsplit(text_[(grep("number of recombinations",text_)+1):length(text_)],
                    split = "\t")
  recombs <- data.frame(Sample=sapply(text_, `[`, 3),
                        N=as.numeric(sapply(text_, `[`, 5)),
                        LG=lg)
  
  # Calculate probability of each observation under poisson with same mean as observed
  recombs$Prob <- dpois(recombs$N,lambda=mean(recombs$N))
  
  # Add to results
  results <- rbind(results,
                   recombs)
  
}


# Which samples show up as having many recombination events too often?
bad_samples <- results %>%
  filter(Prob < 0.05) %>%
  count(Sample) %>%
  filter(n > 2) %>%
  pull(Sample)

# What's their average probability?
results %>%
  group_by(Sample) %>%
  dplyr::summarise(Mean_Prob=mean(Prob)) %>%
  ggplot(aes(x=Mean_Prob,fill=Sample %in% bad_samples)) +
  geom_histogram()

# This perfectly captures samples that sit outside the expected distribution for
# the probability of the number of meioses that occurred based on the observed
# data. So we'll definitely remove these samples and re-estimate everything.

writeLines(bad_samples,"bad_samples.txt",sep="\n")

# Now using the figures from above, let's manually curate the linkage groups to
# remove markers that are really out of order, i.e. poorly mapped

lg=19 # FOR MANUAL CURATION MODIFY THIS VARIABLE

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
  filter(N > 30)

# Plot without trimming
uncleaned <- markers %>%
  ggplot(aes(x=POS)) +
  geom_point(aes(y=MALE_POS),colour="red") +
  geom_point(aes(y=FEMALE_POS),colour="blue") +
  facet_wrap(~CHR,ncol=1) +
  theme_bw() +
  labs(x="Location",y="Distance") +
  scale_x_continuous(limits=c(0,lengths$LEN[lengths$CHR==CHR]),
                     breaks=1e7*c(1:8)) +
  scale_y_continuous(breaks=seq(0,60,2.5)) +
  theme(legend.position="none") +
  ggtitle("untrimmed")
# Iteratively remove markers with code here
tmp <- markers %>%
  filter(POS < 2e7 | FEMALE_POS > 18.9,
         FEMALE_POS < 22.5 | POS > 2.05e7,
         NUM %ni% c(5859,5881,5894,5895,5897,5898,5899,
                    5903,5904,5906:5911,
                    5901,5902,5947,5950,5960,5961,5963,
                    5966,5980,5968,5987,5983,
                    5979,5982))
cleaned <- tmp %>%
  mutate(Increase=ifelse(lead(MALE_POS)>MALE_POS,T,F)) %>%
  ggplot(aes(x=POS)) +
  geom_point(aes(y=MALE_POS),colour="red") +
  geom_point(aes(y=FEMALE_POS),colour="blue") +
  facet_wrap(~CHR,ncol=1) +
  theme_bw() +
  labs(x="Location",y="Distance") +
  scale_x_continuous(limits=c(0,lengths$LEN[lengths$CHR==CHR]),
                     breaks=1e7*c(1:8)) +
  scale_y_continuous(breaks=seq(0,60,2.5)) +
  theme(legend.position="none") +
  ggtitle("trimmed") ; uncleaned + cleaned

tmp %>%
  arrange(POS) %>%
  mutate(FEMALE_DIFF=lead(FEMALE_POS)-FEMALE_POS,
         MALE_DIFF=lead(MALE_POS)-MALE_POS) %>%
  select(CHR,POS,NUM,FEMALE_DIFF,FEMALE_POS,MALE_DIFF,MALE_POS) %>% print(n=Inf)

tmp %>% select(CHR,POS) %>%
  write.table(.,paste0("lg",lg,"_",unique(tmp$CHR),"_markers.txt"),
              quote=F,sep="\t",row.names=F,col.names=F);print(paste0("lg = ",lg))
