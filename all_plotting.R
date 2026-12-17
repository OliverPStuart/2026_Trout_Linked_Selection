### Analysis script for trout linked selection paper


###########################################
#                                         #
#                 Setup                   #
#                                         #
###########################################


# Directory
setwd("/Volumes/Synclair/Trout_Linked_Selection/Analysis/")

# Libraries
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(magrittr)
  library(tidyr)
  library(scales)
  library(ggnewscale)
  library(ggridges)
  library(sf)
  library(ggspatial)
  library(sp)
  library(corrplot)
  library(distributions3)
})

# Functions

# Not-in
`%ni%` <- Negate(`%in%`)

# Weighted SE
weighted.se.mean <- function(x, w, na.rm = T){
  ## Remove NAs 
  if (na.rm) {
    i <- !is.na(x)
    w <- w[i]
    x <- x[i]
  }

# Calculate effective N and correction factor
n_eff <- (sum(w))^2/(sum(w^2))
correction = n_eff/(n_eff-1)
  
# Get weighted variance 
numerator = sum(w*(x-weighted.mean(x,w))^2)
denominator = sum(w)
  
# Weighted standard error of the mean 
se_x = sqrt((correction * (numerator/denominator))/n_eff)
return(se_x)
}

# Weighted variance
weighted.var <- function(x, w, na.rm = T){
  ## Remove NAs 
  if (na.rm) {
    i <- !is.na(x)
    w <- w[i]
    x <- x[i]
  }
  
  ## Get weighted variance 
  numerator = sum(w*(x-weighted.mean(x,w))^2)
  denominator = sum(w)
  
  var_x=numerator/denominator
  
  return(var_x)
}

# Z-transform
z_trans <- function(x){
  return((x-mean(x,na.rm=T))/sd(x,na.rm=T))
}

# Harmonic mean
harmonic_mean <- function(x,na.rm=T){
  
  if(na.rm){x <- x[!is.na(x)]} ; x <- x
  har <- (sum(x^-1) / length(x))^-1
  
  return(har)
  
}

# Useful arrays and variables
chroms <- paste0("NC_0429",57:96,".1")
thresh <- 20000 # How many sites need to be included for a window to be useful

###########################################
#                                         #
#                 Data                    #
#                                         #
###########################################


# Chromosome length data for plotting
lengths <- read.table("../References/GCF_901001165.1_fSalTru1.1_genomic.fna.fai")[1:40,c(1,2)]
colnames(lengths) <- c("Chrom","Length")
lengths$Chrom_ID <- 1:nrow(lengths)

# Calculate cumulative beginnning position as well as midpoints for plotting
lengths$Position_Cumu <- c(0,cumsum(as.numeric(lengths$Length))+1)[-(nrow(lengths)+1)]
lengths$Midpoint <- lengths$Position_Cumu + lengths$Length/2

# Population metadata
pop_info <- read.table("../Data/pop_info.txt",comment.char="$",header=T) %>%
  mutate(River=factor(River,levels=c("Ray","Gweebarra","Rough","Erriff","Cottoners"))) %>%
  arrange(River)

# Make the single_point colour vector
colour_vec <- c()
for(pop in c("RY","WE","RO","EF","CT")){
  
  colour_vec <- c(colour_vec,
                  colorRampPalette(pop_info$Colour[pop_info$River_Code==pop])(3)[2])
  
}

# Chromosome masking data
for(i in chroms){
  
  # Assign to temporary object
  assign(paste0("access_",i),
         read.table(paste0("masks/",i,".access"),header=F,stringsAsFactors=F))
  
  # Bind together
  if(i == tail(chroms,1)){
    access <- as.data.frame(do.call(rbind,mget(ls(pattern="^access_"))))
    rm(list=ls(pattern="^access_"))
    colnames(access) <- c("Chrom","Start","End","Access")
    access$Start <- access$Start + 1
  }
  
}

# Pi, 100kb
pi <- read.table("all_pis.txt",header=F,stringsAsFactors = F)[,c(2,3,4,5,9,14,15)]
colnames(pi) <- c("Chrom","Mid","ThetaW_Unscaled","Pi_Unscaled","TajimasD","NSites","Pop")
pi$Start <- pi$Mid - 49999
pi$End <- pi$Mid + 50000
pi$Pi <- pi$Pi_Unscaled/pi$NSites
pi$ThetaW <- pi$ThetaW_Unscaled/pi$NSites

# Dxy
dxy <- read.table("all_dxy.txt",header=T,stringsAsFactors = F)
dxy$Start <- dxy$Start + 1
dxy <- dxy %>%
  mutate(Comparison=case_when(
    substr(Pop1,1,2) == substr(Pop2,1,2) ~ "A-B",
    substr(Pop1,1,2) != substr(Pop2,1,2) & substr(Pop1,4,4) == "A" & substr(Pop2,4,4) == "A" ~ "A-A",
    substr(Pop1,1,2) != substr(Pop2,1,2) & substr(Pop1,4,4) == "B" & substr(Pop2,4,4) == "B" ~ "B-B",
    .default = "A-B"
  )) %>%
  mutate(Type=ifelse(substr(Pop1,1,2)==substr(Pop2,1,2),"Same","Diff"),
         Comparison=factor(Comparison,levels=c("A-A","A-B","B-B")))

# Fst
fst <- read.table("all_fst.txt",header=T,stringsAsFactors = F)[,-1]
colnames(fst) <- c("Chrom","Mid","NSites","Fst","Pop1","Pop2")
fst$Start <- fst$Mid - 49999
fst$End <- fst$Mid + 50000
fst <- fst %>%
  mutate(Comparison=case_when(
    substr(Pop1,1,2) == substr(Pop2,1,2) ~ "A-B",
    substr(Pop1,1,2) != substr(Pop2,1,2) & substr(Pop1,4,4) == "A" & substr(Pop2,4,4) == "A" ~ "A-A",
    substr(Pop1,1,2) != substr(Pop2,1,2) & substr(Pop1,4,4) == "B" & substr(Pop2,4,4) == "B" ~ "B-B",
    .default = "A-B"
  )) %>%
  mutate(Type=ifelse(substr(Pop1,1,2)==substr(Pop2,1,2),"Same","Diff"),
         Comparison=factor(Comparison,levels=c("A-A","A-B","B-B")))

# CDS density
cds <- read.table("cds_out.txt",header=T,stringsAsFactors = F)
colnames(cds) <- c("Chrom","Start","End","Coding_Prop")
cds$Start <- cds$Start + 1

# Locations of protein coding genes
protein_coding <- read.table("../References/protein_coding_gene.gff",header=F,
                             stringsAsFactors = F) %>%
  select(V1,V4,V5,V9) %>%
  rename(Chrom=V1,Start=V4,End=V5,Annotation=V9)

# Locations of all genes
all_genes <- read.table("../References/all_genes.gff",header=F,
                        stringsAsFactors = F) %>%
  select(V1,V4,V5,V9) %>%
  rename(Chrom=V1,Start=V4,End=V5,Annotation=V9)

# Transform some variables to make them available later
pi <- pi %>% mutate(Pi_Log = log10(Pi)) %>% filter(!is.na(Pi_Log), Pi > 0)
dxy <- dxy %>% mutate(Dxy_Log = log10(Dxy))

# Get Ne trajectories from the stairway analysis
time = 100 # Over what period (ka) are we calculating long-term Ne?

setwd("stairways/")
# Loop over all rivers
for(RIVER in c("WE","RY","RO","EF","CT")){
  
  ## Get resident data
  
  # Get above data
  tmp <- read.table(paste0(RIVER,"_A/two-epoch_fold.final.summary"),
                    stringsAsFactors = F,sep="\t",header=T)[-1,] %>%
    arrange(year) %>% 
    mutate(River=RIVER,Type="Resident") %>%
    distinct()
  
  # Save to a uniquely named tmp data.frame for combining later
  assign(x=paste0("trajectory_tmp_",RIVER,"_A"),
         tmp)
  
  # Extract current Ne estimate and bounds
  nes_con <- unlist(tmp[1,7:11])
  
  # Extract the last 500000 years and then calculate harmonic mean for these same columns
  nes_lon <- c(
    harmonic_mean(tmp[tmp$year < time,7]),
    harmonic_mean(tmp[tmp$year < time,8]),
    harmonic_mean(tmp[tmp$year < time,9]),
    harmonic_mean(tmp[tmp$year < time,10]),
    harmonic_mean(tmp[tmp$year < time,11])
  )
  
  # Assign Ne summaries to temporary data.frame
  assign(x=paste0("nes_tmp_",RIVER,"_A"),
         data.frame(River=RIVER,Type="Resident",Pop=paste0(RIVER,"_A"),
                    Ne_Con_Med=nes_con[1],
                    Ne_Con_2.5=nes_con[2],
                    Ne_Con_97.5=nes_con[3],
                    Ne_Con_12.5=nes_con[4],
                    Ne_Con_87.5=nes_con[5],
                    Ne_Lon_Med=nes_lon[1],
                    Ne_Lon_2.5=nes_lon[2],
                    Ne_Lon_97.5=nes_lon[3],
                    Ne_Lon_12.5=nes_lon[4],
                    Ne_Lon_87.5=nes_lon[5]))
  
  ## Get anadromous data, identical code except for popIDs
  
  tmp <- read.table(paste0(RIVER,"_B/two-epoch_fold.final.summary"),
                    stringsAsFactors = F,sep="\t",header=T)[-1,] %>%
    arrange(year) %>% 
    mutate(River=RIVER,Type="Anadromous")
  assign(x=paste0("trajectory_tmp_",RIVER,"_B"),
         tmp)
  nes_con <- unlist(tmp[1,7:11])
  nes_lon <- c(
    harmonic_mean(tmp[tmp$year < time,7]),
    harmonic_mean(tmp[tmp$year < time,8]),
    harmonic_mean(tmp[tmp$year < time,9]),
    harmonic_mean(tmp[tmp$year < time,10]),
    harmonic_mean(tmp[tmp$year < time,11])
  )
  assign(x=paste0("nes_tmp_",RIVER,"_B"),
         data.frame(River=RIVER,Type="Anadromous",Pop=paste0(RIVER,"_B"),
                    Ne_Con_Med=nes_con[1],
                    Ne_Con_2.5=nes_con[2],
                    Ne_Con_97.5=nes_con[3],
                    Ne_Con_12.5=nes_con[4],
                    Ne_Con_87.5=nes_con[5],
                    Ne_Lon_Med=nes_lon[1],
                    Ne_Lon_2.5=nes_lon[2],
                    Ne_Lon_97.5=nes_lon[3],
                    Ne_Lon_12.5=nes_lon[4],
                    Ne_Lon_87.5=nes_lon[5]))
  
  
}

# Collect Ne summary estimates
ne_data <- as.data.frame(do.call(rbind,mget(ls(pattern="^nes_tmp_"))))
rm(list=ls(pattern="^nes_tmp_"))
rm("tmp")

# Collect Ne trajectory estimates
trajectory_data <- as.data.frame(do.call(rbind,mget(ls(pattern="^trajectory_tmp_"))))
rm(list=ls(pattern="^trajectory_tmp_"))

setwd("..")

# Get linkage map based recombination estimates

# Load data
cms <- read.table("LocalRecombinationRates_1e6_loess0.15.txt",
                  header=T,stringsAsFactors = F,sep=" ") %>%
  select(map,phys,recombinationRate_loess)

# Set anything negative to 0
cms$recombinationRate_loess[cms$recombinationRate_loess < 0 & 
                              !is.na(cms$recombinationRate_loess)] <- 0

colnames(cms) <- c("Chrom","Mid","cMMb")
cms$Start <- cms$Mid-499999
cms$End <- cms$Mid+500000

### Get Sophia's water distances
dist_wa <- read.csv("../Data/Ollie_distances.csv")
dist_wa$origin_ID <- plyr::mapvalues(dist_wa$origin_ID,
                                     from=unique(dist_wa$origin_ID),
                               to=c("CT_B","EF_B","RO_B","RY_B","WE_B"))
dist_wa$destination_ID <- plyr::mapvalues(dist_wa$destination_ID,
                                     from=unique(dist_wa$destination_ID),
                                     to=c("EF_B","RO_B","RY_B","WE_B","CT_B"))

###########################################
#                                         #
#        How much genome remains?         #
#                                         #
###########################################


# Calculate the total reduction in sequence space after masking
access %>% # Overall
  summarise(Total=sum(End-Start),
            Access=sum(Access),
            Remaining=Access/Total)
access %>% # Per chromosome
  group_by(Chrom) %>%
  summarise(Total=sum(End-Start),
            Access=sum(Access),
            Remaining=Access/Total) %>%
  arrange(Remaining) %>%
  print(n=Inf)

# Calculate how many windows will fall under the access threshold
access %>% # Overall
  mutate(Usable=ifelse(Access >= thresh,T,F)) %>%
  summarise(Remaining=sum(Usable)/n())
access %>% # By chromosome
  group_by(Chrom) %>%
  mutate(Usable=ifelse(Access >= thresh,T,F)) %>%
  summarise(Remaining=sum(Usable)/n()) %>%
  arrange(Remaining) %>%
  print(n=Inf)

# We can also use the pi outputs to see how much actual sequence was used.
# The .pestPG output of angsd has a column saying how much of the sequence
# space was usable after read filters, which our mask doesn't capture.
removal <- pi %>% 
  mutate(Keep=ifelse(NSites >= thresh,T,F)) %>%
  select(Chrom,Start,End,Keep) %>%
  unique()

# Remove these from pi, fst, dxy
pi <- merge(removal,pi,by=c("Chrom","Start","End")) %>%
  filter(Keep) %>% select(-Keep)
fst <- merge(removal,fst,by=c("Chrom","Start","End")) %>%
  filter(Keep) %>% select(-Keep)
dxy <- merge(removal,dxy,by=c("Chrom","Start","End")) %>%
  filter(Keep) %>% select(-Keep)

# Remove access and removal tables, no longer needed
rm(access)
rm(removal)


###########################################
#                                         #
#     Correlation between pi and cds      #
#                                         #
###########################################


plot_data <- merge(pi %>% select(Chrom,Start,Pop,Pi,Pi_Log),
                   cds, by=c("Chrom","Start")) %>%
  filter(Coding_Prop > 0) %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4)=="A" ~ "Resident",
           substr(Pop,4,4)=="B" ~ "Anadromous"
         )) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT")))

corr_data <- plot_data %>%
  group_by(River,Type) %>%
  dplyr::summarise(Cor=cor(Coding_Prop,Pi_Log),
                   Cor_Sig=cor.test(Coding_Prop,Pi_Log)$p.value <= 0.05) %>%
  mutate(Label=ifelse(Cor_Sig==T,paste0(round(Cor,3),"*"),round(Cor,3)),
         Fontface=ifelse(Cor_Sig==T,"bold","plain"))

# Now as above let's do the bootstrapping to get correlation differences
# Make 1Mb blocks and assign all existing 100kb blocks to these

new_bin_size <- 1e6

pi_1mb <- pi %>% select(Chrom,Start,Pop,Pi_Log,NSites) %>%
  mutate(Start_1M=Start/new_bin_size) %>%
  mutate(Start_1M=paste0((new_bin_size * floor((Start_1M)))+1,"_",Chrom)) %>%
  group_by(Pop,Chrom,Start_1M) %>%
  filter(sum(NSites) > 200000) %>%
  ungroup %>%
  select(Chrom,Pop,Pi_Log,Start,Start_1M)

cds_1mb <- cds %>%
  mutate(Start_1M=Start/new_bin_size) %>%
  mutate(Start_1M=paste0((new_bin_size * floor((Start_1M)))+1,"_",Chrom)) %>%
  group_by(Chrom,Start_1M) %>%
  select(Chrom,Coding_Prop,Start,Start_1M)

# Merge these and remove any block which has less than 200000 sites, i.e. pop*block group membership >= 2

block_boot_data <- merge(cds_1mb,pi_1mb) %>%
  group_by(Pop,Start_1M) %>%
  filter(n() > 1) %>%
  ungroup

POPS <- unique(block_boot_data$Pop)
REPS=1000

for(pop in POPS){
  
  print(pop)
  block_boot_data_tmp <- block_boot_data %>% filter(Pop==pop) %>% select(Start_1M,Pi_Log,Coding_Prop)
  vec <- c()
  
  # Perform bootstrap
  for(i in 1:REPS){
    
    # Randomly select unique blocks to resample
    blocks <- sample(unique(block_boot_data_tmp$Start_1M),
                     length(unique(block_boot_data_tmp$Start_1M)),
                     replace=T)
    
    # Initiate empty vectors to add values to
    pis_vec <- c()
    cds_vec <- c()
    
    # Loop over blocks
    for(j in 1:length(blocks)){
      
      # Extract cds and pi from that block
      pis_vec <- c(pis_vec,block_boot_data_tmp$Pi_Log[block_boot_data_tmp$Start_1M==blocks[j]])
      cds_vec <- c(cds_vec,block_boot_data_tmp$Coding_Prop[block_boot_data_tmp$Start_1M==blocks[j]])
      
    }
    
    # Calculate pearson correlation coefficient
    vec[i] <- cor(pis_vec,cds_vec)
    
  }
  
  # Save vector under population specific name
  assign(paste0("cor_vec_",pop),vec)
  
}

pi_cds_corr <- data.frame(
  Cor=do.call(c, mget(ls(pattern = "^cor_vec_"))),
  Pop=rep(gsub("cor_vec_","",
               ls(pattern = "^cor_vec_")),each=REPS)
)

rm(list=ls(pattern = "^cor_vec_"))

# Now for each river, perform a two sample z test to see if the correlation is different
rivers <- c("CT","EF","RO","WE","RY")
ps <- c()
ps_above <- c()
ps_below <- c()
for(i in rivers){
  
  # Get the two lists
  obs_above <- pi_cds_corr %>% filter(Pop==paste0(i,"_A")) %>% pull(Cor)
  obs_below <- pi_cds_corr %>% filter(Pop==paste0(i,"_B")) %>% pull(Cor)
  
  # Calculate Z for the test
  # Direction of test means that we are expecting a positive Z
  z <- (mean(obs_below)-mean(obs_above)) / sqrt(sd(obs_below)^2+sd(obs_above)^2)
  
  # What P-value do we get for the Z test
  ps[i] <- 1-cdf(Normal(0, 1),z)
  
  # Test if above waterfall is less than 0
  z <- (mean(obs_above) - 0) / (sd(obs_above))
  ps_above[i] <- pnorm(z)
  
  # Test below
  z <- (mean(obs_below) - 0) / (sd(obs_below))
  ps_below[i] <- pnorm(z)
  
}

pi_cds_corr_sig <- data.frame(River=rivers,
                              Diff_P=ps,
                              Above_P=ps_above,
                              Below_P=ps_below)

# Summarise
pi_cds_corr_summ <- pi_cds_corr %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4) == "A" ~ "Above-falls",
           substr(Pop,4,4) == "B" ~ "Below-falls",
           .default="NA"
         )) %>%
  mutate(River=factor(River,
                      levels=c("CT","EF","RO","WE","RY"),
                      labels=c("CT","EF","RO","WE","RY"))) %>%
  group_by(River,Type) %>%
  dplyr::summarise(Mean=mean(Cor),
                   SE=sd(Cor))

# Add in whether correlation itself is significant
pi_cds_corr_summ$Sig <- as.vector(rbind(ps_above,ps_below))

# Make a figure of mean cor and standard error!
pi_cds_corr_plot <- pi_cds_corr_summ %>%
  ggplot(aes(x=River,group=Type,y=Mean)) + 
  geom_hline(yintercept=0,linetype="solid") +
  geom_errorbar(mapping=aes(ymin=Mean-SE,ymax=Mean+SE,linetype=Sig <= 0.05),
                width=0,position=position_dodge(width=-0.5)) + 
  geom_point(mapping=aes(pch=Type,fill=River),
             position=position_dodge(width=-0.5),
             size=3) + 
  scale_shape_manual(values=c(21,22)) +
  scale_linetype_manual(values=c("dashed","solid")) +
  labs(y="Pearson's r",
       x="River") + 
  guides(shape=guide_legend(override.aes = list(fill="grey")),
         fill="none",linetype="none") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  #  annotate("text",x=2,y=(0.159+0.0867)/2,label="*",
  #           size=6,fontface="bold",hjust=0,vjust=0.8) + 
  scale_x_discrete(labels=c("Cottoners","Erriff","Rough","Gweebarra","Ray")) +
  coord_flip() + 
  scale_fill_manual(values=colour_vec[c(5,4,3,2,1)])

# Now use this data to do the Ne analysis
plot_data <- ne_data %>%
  mutate(Type=ifelse(Type=="Anadromous","Below-falls","Above-falls")) %>%
  merge(.,pi_cds_corr_summ) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT"),
                      labels=c("Ray","Gweebarra","Rough","Erriff","Cottoners")))

# Estimate linear model
mod_ <- lm(Mean~log10(Ne_Lon_Med),data=plot_data)
summary(mod_)
# Not significant

cds_cor_ne <- plot_data %>%
  ggplot(aes(x=log10(Ne_Lon_Med*1000),y=Mean)) + 
  geom_smooth(method="lm",se=F,colour="black") + 
  geom_point(aes(fill=River,shape=Type),size=3) +
  scale_shape_manual(values=c(21,22)) +
  labs(y="Pearson's r",
       x=expression(atop(log[10] * "(Long-term " * N[e] * ")"))) + 
  guides(shape=guide_legend(override.aes = list(fill="grey",size=3)),
         fill=guide_legend(override.aes=list(pch=21,size=3))) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  scale_fill_manual(values=colour_vec[c(1,2,3,4,5)])


###########################################
#                                         #
#    Correlation between pi and dist.     #
#                                         #
###########################################


# Pi, 10kb, filter here
pi_10 <- read.table("all_pis_10kb.txt",
                    header=F,stringsAsFactors = F) %>%
  filter(V14 >= 2000) %>%
  select(V2,V3,V4,V5,V9,V14,V15)
colnames(pi_10) <- c("Chrom","Mid","ThetaW_Unscaled","Pi_Unscaled","TajimasD","NSites","Pop")
pi_10$Start <- pi_10$Mid - 4999
pi_10$End <- pi_10$Mid + 5000
pi_10$Pi <- pi_10$Pi_Unscaled/pi_10$NSites
pi_10$ThetaW <- pi_10$ThetaW_Unscaled/pi_10$NSites

# Extract unique 10kb intervals
pi_10_windows <- pi_10 %>% select(Chrom,Start,End,Mid) %>% unique
pi_10_windows$Distance_To_Nearest_Gene=NA

# Now loop over genomic windows, find the gene that is the closest to it and calculate distance
for(i in 1:nrow(pi_10_windows)){
  
  # Extract coordinates
  chrom=pi_10_windows$Chrom[i]
  start_=pi_10_windows$Start[i]
  end_=pi_10_windows$End[i]
  
  # Calculate distance to nearest gene
  # We do this by calculating the distance to all genes and taking the minimum
  distance_ <- protein_coding %>% 
    filter(Chrom==chrom) %>%
    # First mutate statement to categorise window in relation to each gene
    mutate(Category=case_when(
      start_ < Start & end_ < Start ~ "Downstream",
      start_ > End & end_ > End ~ "Upstream",
      .default = "Overlap"
    )) %>%
    # Second mutate statement to conditionally calculate distance by category
    mutate(Distance=case_when(
      Category=="Overlap" ~ 0,
      Category=="Downstream" ~ Start-end_,
      Category=="Upstream" ~ start_-End,
      .default=NA
    )) %>%
    slice_min(Distance,n=1,with_ties = F) %>% 
    pull(Distance)
  
  pi_10_windows$Distance_To_Nearest_Gene[i] <- distance_  
  
}

# Now make bins out of these, exclude windows too close to genes
pi_10_windows <- pi_10_windows %>% 
  #  filter(Distance_To_Nearest_Gene > 1000) %>%
  # Bin by dividing up distance into even intervals
  mutate(Distance_Bin=cut(Distance_To_Nearest_Gene,100)) %>%
  group_by(Distance_Bin) %>%
  mutate(Bin_Midpoint=mean(Distance_To_Nearest_Gene))

# Now merge this with the actual pi values
pi_10_windows <- merge(pi_10,pi_10_windows,by=c("Chrom","Start","End","Mid"))

# Does mean nucleotide diversity increase away from genes
p_corr <- pi_10_windows %>% 
  group_by(Distance_Bin,Pop) %>%
  dplyr::summarise(Mean_Pi=mean(log(Pi)),
                   Bin_Midpoint=first(Bin_Midpoint)) %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4)=="A" ~ "Above-falls",
           substr(Pop,4,4)=="B" ~ "Below-falls",
         )) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT"))) %>%
  ungroup %>%
  group_by(River,Type) %>%
  dplyr::summarise(Cor=cor(Bin_Midpoint,Mean_Pi),
                   Cor_Sig=cor.test(Bin_Midpoint,Mean_Pi)$p.value <= 0.05) %>%
  mutate(Label=ifelse(Cor_Sig==T,paste0(round(Cor,3),"*"),round(Cor,3)),
         Fontface=ifelse(Cor_Sig==T,"bold","plain"))

p <- pi_10_windows %>% 
  group_by(Distance_Bin,Pop) %>%
  dplyr::summarise(Mean_Pi=mean(log(Pi)),
                   Bin_Midpoint=first(Bin_Midpoint)) %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4)=="A" ~ "Above-falls",
           substr(Pop,4,4)=="B" ~ "Below-falls",
         )) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT"))) %>%
  ggplot(aes(x=Bin_Midpoint,y=Mean_Pi)) + 
  geom_point() + 
  facet_grid(River~Type) + 
  geom_smooth(se=F,aes(colour=Pop),linewidth=1.25) + 
  scale_x_continuous(breaks=c(0,2e5,4e5,6e5),
                     labels=c(0,2,4,6)) + 
  #  scale_y_continuous(breaks=c(0.0005,0.0010,0.0015,0.002),
  #                     labels=c(5,10,15,20)) +
  scale_colour_manual(values=pop_info$Colour[c(10,9,8,7,6,5,2,1,4,3)]) +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5,size=14),
        legend.position="none",
        plot.background=element_blank()) + 
  labs(x=expression(atop("Distance to nearest gene" ~ "(" *bp%*% 10^5 *")")),
       y=expression(log[10](pi))) +
  geom_text(data=p_corr,mapping=aes(label=Label,
                                    fontface=Fontface),
            x=6e4,y=0.0018,hjust=0)

png("../Figures/pi_v_gene_distance.png",res=300,width=8,height=8,units="in",bg="transparent")
plot(p)
dev.off()

# Now bootstrap the correlations to get confidence intervals!

# Make 1Mb bins
new_bin_size <- 1e6
pi_10_windows_1mb <- pi_10_windows %>%
  mutate(Start_1M=Start/new_bin_size) %>%
  mutate(Start_1M=paste0((new_bin_size * floor((Start_1M)))+1,"_",Chrom)) %>%
  group_by(Pop,Chrom,Start_1M) %>%
  filter(sum(NSites) > 200000) %>%
  ungroup %>%
  select(Chrom,Pop,Pi,Start,Start_1M,Bin_Midpoint) %>%
  mutate(Pi_Log=log10(Pi))

# Now do a complicated bootstrap, resampling, calculating mean pi in windows, and calculating correlation
POPS <- unique(pi_10_windows_1mb$Pop)
REPS=1000

for(pop in POPS){
  
  print(pop)
  block_boot_data_tmp <- pi_10_windows_1mb %>% filter(Pop==pop) %>% select(Start_1M,Pi_Log,Bin_Midpoint)
  vec <- c()
  
  # Perform bootstrap
  for(i in 1:REPS){
    
    # Little monitoring loop
    if((i/REPS * 100) %% 5 == 0){
      print((i/REPS * 100))
    }
    
    # Randomly select unique blocks to resample
    blocks <- sample(unique(block_boot_data_tmp$Start_1M),
                     length(unique(block_boot_data_tmp$Start_1M)),
                     replace=T)
    
    # Initiate empty vectors to add values to
    pis_vec <- c()
    dists_vec <- c()
    
    # Loop over blocks
    for(j in 1:length(blocks)){
      
      # Extract cds and pi from that block
      pis_vec <- c(pis_vec,block_boot_data_tmp$Pi_Log[block_boot_data_tmp$Start_1M==blocks[j]])
      dists_vec <- c(dists_vec,block_boot_data_tmp$Bin_Midpoint[block_boot_data_tmp$Start_1M==blocks[j]])
      
    }
    
    # Now turn these into a data.frame, summarise, and calculate Spearman's rho
    vec[i] <- data.frame(Bin_Midpoint=dists_vec,Pi_Log=pis_vec) %>%
      group_by(Bin_Midpoint) %>%
      dplyr::summarise(Mean_Pi=mean(Pi_Log),
                       Bin_Midpoint=first(Bin_Midpoint)) %>%
      dplyr::summarise(cor=cor(Mean_Pi,Bin_Midpoint,method="spearman")) %>%
      pull(cor)
    
  }
  
  # Save vector under population specific name
  assign(paste0("cor_vec_",pop),vec)
  
}

pi_dist_corr <- data.frame(
  Cor=do.call(c, mget(ls(pattern = "^cor_vec_"))),
  Pop=rep(gsub("cor_vec_","",
               ls(pattern = "^cor_vec_")),each=REPS)
)

rm(list=ls(pattern = "^cor_vec_"))

# Now for each river, perform a two sample z test to see if the correlation is different
rivers <- c("CT","EF","RO","WE","RY")
ps <- c()
ps_above <- c()
ps_below <- c()
for(i in rivers){
  
  # Get the two lists
  obs_above <- pi_dist_corr %>% filter(Pop==paste0(i,"_A")) %>% pull(Cor)
  obs_below <- pi_dist_corr %>% filter(Pop==paste0(i,"_B")) %>% pull(Cor)
  
  # Calculate Z for the test
  # Direction of test means that we are expecting a positive Z
  z <- (mean(obs_below)-mean(obs_above)) / sqrt(sd(obs_below)^2+sd(obs_above)^2)
  
  # What P-value do we get for the Z test
  ps[i] <- 1-cdf(Normal(0, 1),z)
  
  # Test if above waterfall is greater than 0
  z <- (mean(obs_above) - 0) / (sd(obs_above))
  ps_above[i] <- 1 - pnorm(z)
  
  # Test below
  z <- (mean(obs_below) - 0) / (sd(obs_below))
  ps_below[i] <- 1 - pnorm(z)
  
}

# Save test results
pi_dist_corr_sig <- data.frame(River=rivers,
                               Diff_P=ps,
                               Above_P=ps_above,
                               Below_P=ps_below)

# Summarise
pi_dist_corr_summ <- pi_dist_corr %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4)=="A" ~ "Above-falls",
           substr(Pop,4,4)=="B" ~ "Below-falls",
           .default="NA"
         )) %>%
  mutate(River=factor(River,
                      levels=c("CT","EF","RO","WE","RY"),
                      labels=c("CT","EF","RO","WE","RY"))) %>%
  group_by(River,Type) %>%
  dplyr::summarise(Mean=mean(Cor),
                   SE=sd(Cor))

# Add significant
pi_dist_corr_summ$Sig <- as.vector(rbind(ps_above,ps_below))

# Make a figure of mean cor and standard error!
pi_dist_corr_plot <- pi_dist_corr_summ %>%
  ggplot(aes(x=River,group=Type,y=Mean)) + 
  geom_hline(yintercept=0,linetype="solid") +
  geom_errorbar(mapping=aes(ymin=Mean-SE,ymax=Mean+SE,linetype=Sig <= 0.05),
                width=0,position=position_dodge(width=-0.5)) + 
  geom_point(mapping=aes(pch=Type,fill=River),
             position=position_dodge(width=-0.5),
             size=3) + 
  scale_shape_manual(values=c(21,22)) +
  scale_linetype_manual(values=c("dashed","solid")) +
  labs(y=expression("Spearman's " * rho),
       x="River") + 
  guides(shape=guide_legend(override.aes = list(fill="grey")),
         fill="none",linetype="none") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  #  annotate("text",x=2,y=(0.159+0.0867)/2,label="*",
  #           size=6,fontface="bold",hjust=0,vjust=0.8) + 
  scale_x_discrete(labels=c("Cottoners","Erriff","Rough","Gweebarra","Ray")) +
  coord_flip() + 
  scale_fill_manual(values=colour_vec[c(5,4,3,2,1)])

# Also make the plot of Ne versus correlation
plot_data <- ne_data %>%
  mutate(Type=ifelse(Type=="Anadromous","Below-falls","Above-falls")) %>%
  merge(.,pi_dist_corr_summ) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT"),
                      labels=c("Ray","Gweebarra","Rough","Erriff","Cottoners")))

# Estimate linear model
mod_ <- lm(Mean~log10(Ne_Lon_Med),data=plot_data)
summary(mod_)
# Not significant

# CT below is an outlier, what if we remove it?
mod_ <- lm(Mean~log10(Ne_Lon_Med),data=plot_data[-2,])
summary(mod_)

dist_cor_ne <- plot_data %>%
  ggplot(aes(x=log10(Ne_Lon_Med*1000),y=Mean)) + 
  geom_smooth(method="lm",se=F,linetype="dashed",colour="black") + 
  geom_point(aes(fill=River,shape=Type),size=3) +
  scale_shape_manual(values=c(21,22)) +
  labs(y=expression("Spearman's " * rho),
       x=expression(atop(log[10] * "(Long-term " * N[e] * ")"))) + 
  guides(shape=guide_legend(override.aes = list(fill="grey",size=3)),
         fill=guide_legend(override.aes=list(pch=21,size=3))) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  scale_fill_manual(values=colour_vec[c(1,2,3,4,5)])

# Remove pi_10, very big
rm(pi_10)
rm(pi_10_windows)
rm(pi_10_windows_1mb)


###########################################
#                                         #
#   Correlation between pi and recomb.   #
#                                         #
###########################################


# Rescale pi to the scale of the cMMb estimates
new_bin_size <- 1e6
plot_data <- pi %>% select(Chrom,Start,Pop,Pi,Pi_Log,NSites) %>%
  mutate(Start=Start/new_bin_size) %>%
  mutate(Start=(new_bin_size * floor((Start)))+1,
         Mbp_Bin_End=Start + new_bin_size-1) %>%
  group_by(Pop,Chrom,Start) %>%
  dplyr::summarise(Pi=mean(Pi),
                   Pi_Log=mean(Pi_Log),
                   NSites=sum(NSites)) %>%
  filter(NSites > 200000) %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4)=="A" ~ "Above-falls",
           substr(Pop,4,4)=="B" ~ "Below-falls"
         )) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT")))
plot_data <- merge(plot_data,cms,by=c("Chrom","Start"))

# Calculate correlations
corr_data <- plot_data %>%
  group_by(River,Type) %>%
  dplyr::summarise(Cor=cor(cMMb,Pi_Log,method="pearson"),
                   Cor_Sig=cor.test(cMMb,Pi_Log,method="pearson")$p.value <= 0.05) %>%
  mutate(Label=ifelse(Cor_Sig==T,paste0(round(Cor,3),"*"),round(Cor,3)),
         Fontface=ifelse(Cor_Sig==T,"bold","plain"))

# Plot lines with correlations annotated
cm_pi <- plot_data %>%
  ggplot(aes(x=log10(cMMb),y=Pi_Log)) +
  geom_point(alpha=0.5,stroke=0,size=2.5) +
  geom_smooth(method="lm",se=F,aes(colour=Pop),linewidth=2) +
  facet_grid(River~Type) +
  #  scale_y_continuous(limits=c(0,0.004)) +
  theme_bw() +
  theme(legend.position="none",
        axis.title.y=element_text(angle=0,vjust=0.5,size=14)) +
  scale_colour_manual(values=pop_info$Colour[c(10,9,8,7,6,5,2,1,4,3)]) +
  geom_text(data=corr_data,mapping=aes(label=Label,
                                       fontface=Fontface),
            x=2,y=-4.8,hjust=0) +
  scale_y_continuous(breaks=seq(-6,-2,1),
                     labels=c(-6,-5,-4,-3,-2)) +
  labs(y=expression(log10(pi)),x="cM/Mb")

png("../Figures/cmmb_pi_1mb.png",res=300,width=8,height=8,units='in')
plot(cm_pi)
dev.off()

# Bootstrap the correlation coefficients to test overlap
POPS <- unique(plot_data$Pop)
REPS=1000

for(pop in POPS){
  
  print(pop)
  plot_data_tmp <- plot_data %>% filter(Pop==pop) %>% select(Pi_Log,cMMb)
  vec <- c()
  
  # Perform bootstrap
  for(i in 1:REPS){
    
    # Our data is already in 1Mb bins, so let's resample rows using 
    plot_data_tmp %>%
      sample_n(n(),replace=T) %>%
      dplyr::summarise(cor=cor(Pi_Log,cMMb)) %>%
      pull(cor)
    
    # Calculate pearson correlation coefficient
    vec[i] <- plot_data_tmp %>%
      sample_n(n(),replace=T) %>%
      dplyr::summarise(cor=cor(Pi_Log,cMMb)) %>%
      pull(cor)
    
  }
  
  # Save vector under population specific name
  assign(paste0("cor_vec_",pop),vec)
  
}

pi_cmmb_corr <- data.frame(
  Cor=do.call(c, mget(ls(pattern = "^cor_vec_"))),
  Pop=rep(gsub("cor_vec_","",
               ls(pattern = "^cor_vec_")),each=REPS)
)

rm(list=ls(pattern = "^cor_vec_"))

# Now for each river, perform a two sample z test to see if the correlation is different
rivers <- c("CT","EF","RO","WE","RY")
ps <- c()
ps_above <- c()
ps_below <- c()
for(i in rivers){
  
  # Get the two lists
  obs_above <- pi_cmmb_corr %>% filter(Pop==paste0(i,"_A")) %>% pull(Cor)
  obs_below <- pi_cmmb_corr %>% filter(Pop==paste0(i,"_B")) %>% pull(Cor)
  
  # Calculate Z for the test
  # Direction of test means that we are expecting a positive Z
  z <- (mean(obs_below)-mean(obs_above)) / sqrt(sd(obs_below)^2+sd(obs_above)^2)
  
  # What P-value do we get for the Z test
  ps[i] <- 1 - cdf(Normal(0, 1), abs(z))
  
  # Test if above waterfall is greater than 0
  z <- (mean(obs_above) - 0) / (sd(obs_above))
  ps_above[i] <- 1 - pnorm(z)
  
  # Test below
  z <- (mean(obs_below) - 0) / (sd(obs_below))
  ps_below[i] <- 1 - pnorm(z)
  
}

# Save test results
pi_cmmb_corr_sig <- data.frame(River=rivers,
                               Diff_P=ps,
                               Above_P=ps_above,
                               Below_P=ps_below)

# Precalculate means and SEs for this
pi_cmmb_corr_summ <- pi_cmmb_corr %>%
  mutate(River=substr(Pop,1,2),
         Type=case_when(
           substr(Pop,4,4) == "A" ~ "Above-falls",
           substr(Pop,4,4) == "B" ~ "Below-falls",
           .default="NA"
         )) %>%
  mutate(River=factor(River,
                      levels=c("CT","EF","RO","WE","RY"),
                      labels=c("CT","EF","RO","WE","RY"))) %>%
  group_by(River,Type) %>%
  dplyr::summarise(Mean=mean(Cor),
                   SE=sd(Cor))

# Add in whether correlation itself is significant
pi_cmmb_corr_summ$Sig <- as.vector(rbind(ps_above,ps_below))

# Manually get location of asterisk for plot
ast <- pi_cmmb_corr_summ %>% filter(River=="EF") %>% 
  dplyr::summarise(loc=mean(Mean)) %>% pull(loc)

# Make a figure of mean cor and standard error!
pi_cmmb_corr_plot <- pi_cmmb_corr_summ %>%
  ggplot(aes(x=River,group=Type,y=Mean)) + 
  geom_errorbar(mapping=aes(ymin=Mean-SE,ymax=Mean+SE,linetype=Sig <= 0.05),
                width=0,position=position_dodge(width=-0.5),) + 
  geom_point(mapping=aes(pch=Type,fill=River),
             position=position_dodge(width=-0.5),
             size=3) + 
  scale_shape_manual(values=c(21,22)) +
  scale_linetype_manual(values=c("solid","dashed")) +
  labs(y="Pearson's r",
       x="River") + 
  guides(shape=guide_legend(override.aes = list(fill="grey")),
         fill="none",linetype="none") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  annotate("text",x=2,y=ast,label="*", # FIX THIS
           size=6,fontface="bold",hjust=0,vjust=0.8) + 
  scale_x_discrete(labels=c("Cottoners","Erriff","Rough","Gweebarra","Ray")) +
  coord_flip() + 
  scale_fill_manual(values=colour_vec[c(5,4,3,2,1)])


# Now do the Ne analysis
lm_data <- ne_data %>%
  mutate(Type=ifelse(Type=="Anadromous","Below-falls","Above-falls")) %>%
  merge(.,pi_cmmb_corr_summ) %>%
  mutate(River=factor(River,
                      levels=c("RY","WE","RO","EF","CT"),
                      labels=c("Ray","Gweebarra","Rough","Erriff","Cottoners")))

# Estimate linear model
mod_ <- lm(Mean~log10(Ne_Lon_Med),data=lm_data)
summary(mod_)
# Not significant

# EF above is an Ne outlier, what if we remove it?
mod_ <- lm(Mean~log10(Ne_Lon_Med),data=lm_data[-3,])
summary(mod_)

rho_cor_ne <- lm_data %>%
  ggplot(aes(x=log10(Ne_Lon_Med*1000),y=Mean)) + 
  geom_smooth(method="lm",se=F,linetype="dashed",colour="black") + 
  geom_point(aes(fill=River,shape=Type),size=3) +
  scale_shape_manual(values=c(21,22)) +
  labs(y="Pearson's r",
       x=expression(atop(log[10] * "(Long-term " * N[e] * ")"))) + 
  guides(shape=guide_legend(override.aes = list(fill="grey",size=3)),
         fill=guide_legend(override.aes=list(pch=21,size=3))) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank()) + 
  scale_fill_manual(values=colour_vec[c(1,2,3,4,5)])


###########################################
#                                         #
#   Putting correlation results together  #
#                                         #
###########################################


# Putting existing correlation plots together
corr_plot_all <- (pi_cds_corr_plot + labs(subtitle = "% exonic sites")) + 
  (pi_dist_corr_plot + labs(subtitle = "distance to gene")) + 
  (pi_cmmb_corr_plot + labs(subtitle = expression("recombination (" * cM^-Mb * ")"))) +
  plot_layout(ncol=3,axes="collect",guides="collect")

png("../Figures/coor_plot_all.png",res=300,width=9,height=3,units='in')
plot(corr_plot_all)
dev.off()


###########################################
#                                         #
#     Regression of pi ~ cds * rho        #
#                                         #
###########################################


# Redo 1 mbp windows for pi, cds, and rho
new_bin_size <- 1e6

feature_model_data <- cds %>%
  select(-End) %>%
  mutate(Start=Start/new_bin_size) %>%
  mutate(Start=(new_bin_size * floor((Start)))+1,
         Mbp_Bin_End=Start + new_bin_size-1) %>%
  group_by(Chrom,Start) %>%
  dplyr::summarise(Coding_Prop=mean(Coding_Prop)) %>%
  filter(Coding_Prop > 0) %>%
  merge(.,cms,by=c("Chrom","Start"))

model_data <- pi %>% select(Chrom,Start,Pop,Pi,Pi_Log,NSites) %>%
  mutate(Start=Start/new_bin_size) %>%
  mutate(Start=(new_bin_size * floor((Start)))+1,
         Mbp_Bin_End=Start + new_bin_size-1) %>%
  group_by(Pop,Chrom,Start) %>%
  dplyr::summarise(Pi=mean(Pi),
                   Pi_Log=mean(Pi_Log),
                   NSites=sum(NSites)) %>%
  filter(NSites > 200000) %>%
  merge(feature_model_data,by=c("Chrom","Start"))

for(pop in POPS){
  
  print(pop)
  
  tmp_ <- model_data %>% filter(Pop==pop,cMMb > 0) # To allow log transformation
  mod_ <- lm(Pi_Log ~ log10(cMMb) * Coding_Prop,data=tmp_)
  
  print(summary(mod_)$coefficients)
  
  print("################################")
  print("################################")
  
  vec <- c(vec,summary(mod_)$coefficients[2,1])
  
}


###########################################
#                                         #
#      Recombination and cds/length       #
#                                         #
###########################################


new_bin_size <- 1e6

plot_data <- cds %>%
  select(-End) %>%
  mutate(Start=Start/new_bin_size) %>%
  mutate(Start=(new_bin_size * floor((Start)))+1,
         Mbp_Bin_End=Start + new_bin_size-1) %>%
  group_by(Chrom,Start) %>%
  dplyr::summarise(Coding_Prop=mean(Coding_Prop)) %>%
  filter(Coding_Prop > 0) %>%
  merge(.,cms,by=c("Chrom","Start"))

plot_ <- plot_data %>%
  ggplot(aes(x=cMMb,y=Coding_Prop*100)) + 
  geom_point() +
  geom_smooth(method="lm",se=T,colour="springgreen3") +
  theme_bw() + 
  labs(x=expression(cM ~ Mbp**-1),
       y="% coding sites\n(1 Mbp windows)") + 
  coord_cartesian(xlim=c(0,2.75),ylim=c(0,21),
                  expand=0)

# Bootstrap tau here to get confidence intervals for it, easily done
# Just assume that each 1 Mb window is independent?
cor(plot_data$cMMb,plot_data$Coding_Prop*100,method="spearman")
cor.test(plot_data$cMMb,plot_data$Coding_Prop*100,method="spearman")
summary(lm(Coding_Prop*100~cMMb,data=plot_data))

plot_data <- cms %>%
  merge(.,lengths) %>%
  group_by(Chrom) %>%
  dplyr::summarise(Length=first(Length),
                   Mean=mean(cMMb),
                   Upper=quantile(cMMb,0.75),
                   Lower=quantile(cMMb,0.25))

plot_2 <- plot_data %>%
  ggplot(aes(x=Length,y=Mean)) + 
  geom_smooth(method="lm",se=T,colour="springgreen3") +
  geom_point() +
  theme_bw() + 
  labs(y=expression(cM ~ Mbp**-1),
       x="Chromosome length (bp)")

cor(plot_data$Mean,plot_data$Length,method="pearson")
cor.test(plot_data$Mean,plot_data$Length,method="pearson")
summary(lm(Mean~Length,data=plot_data))

plot_final <- plot_ + plot_2

png("../Figures/cmmb_cds_length.png",res=300,
    width=10,height=5,units='in')
plot(plot_final)
dev.off()


###########################################
#                                         #
#       Pi landscape correlations         #
#                                         #
###########################################

# Calculate correlation significance for pi correlations
pi_corr <- pi %>% 
  select(Chrom,Start,Pop,Pi) %>%
  tidyr::pivot_wider(names_from=Pop,values_from=Pi) %>%
  select(-Chrom,-Start) %>%
  select(CT_A,CT_B,EF_A,EF_B,RO_A,RO_B,WE_A,WE_B,RY_A,RY_B) %>% # Reorder for easier viewing
  as.matrix %>%
  Hmisc::rcorr(.,type="pearson")
# Yes, very strongly and significantly so, all 0s

# Make a boxplot like Tom's original showing pi correlations for different comparison types
# Use fst and dxy means data.frames to make a new one for us to iterate over and extract
pi_corr_d <- dxy %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Comparison=first(Comparison),Type=first(Type)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pi_Corr=NA,
         Fill=ifelse(Type=="Same",paste0(Pop1,Pop2),Type))

pi_corr_m <- pi_corr$r

for(i in 1:nrow(pi_corr_d)){
  pi_corr_d$Pi_Corr[i] <- pi_corr_m[which(row.names(pi_corr_m)==pi_corr_d$Pop1[i]),
                                    which(colnames(pi_corr_m)==pi_corr_d$Pop2[i])]
  
}

# Now make a boxplot of pi correlations
pi_corr_boxplot <- pi_corr_d %>% 
  mutate(Comparison_=case_when(
    Comparison == "A-B" & Type == "Same" ~ "A-B, same river",
    Comparison == "A-A" ~ "A-A, different river",
    Comparison == "B-B" ~ "B-B, different river",
    .default="A-B, different river"
  )
  ) %>%
  ggplot(aes(Comparison,y=Pi_Corr)) + 
  geom_boxplot(outlier.alpha=0,linewidth=0.35) + 
  geom_point(position=position_jitter(width=0.1),
             aes(fill=Fill,shape=Comparison_),size=2,stroke=0.3) + 
  scale_fill_manual(values=c(colour_vec[5],"lightgrey",
                             colour_vec[c(4,3,1,2)])) +
  scale_shape_manual(values=c(21,22,23,24)) +
  theme_bw() + 
  labs(y = expression(cor ~ "(" ~ pi[1] ~ "," ~ pi[2] ~ ")")) +
  facet_grid(.~Type,
             space="free_x",scales="free_x",
             switch="x",
             labeller = labeller(Type = c("Diff" = "Between\nriver",
                                          "Same" = "Within\nriver"))) +
  #  guides(shape=guide_legend(override.aes = list(fill="grey")),
  #         fill="none") + 
  theme(panel.grid=element_blank(),
        legend.position="none",
        axis.ticks.x=element_blank(),
        axis.ticks.y=element_line(linewidth=0.3),
        axis.title.x=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5),
        strip.placement='outside',
        strip.background.x=element_blank(),
        strip.text=element_text(size=12,color="black"),
        panel.border=element_blank(),
        axis.line.x=element_line(linewidth=0.3),
        axis.line.y=element_line(linewidth=0.3)) +
  scale_y_continuous(limits=c(0.35,1),expand=c(0,0))


# Calculate mean Fst per comparison
fst_means <- fst %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Fst_Mean=weighted.mean(Fst,NSites),
            Comparison=first(Comparison)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")))


# Now combine with pi correlations
fst_pi_dat <- merge(pi_corr_d,fst_means) %>%
  mutate(Comparison_=case_when(
    Comparison == "A-B" & Type == "Same" ~ "A-B, same river",
    Comparison == "A-A" ~ "A-A, different river",
    Comparison == "B-B" ~ "B-B, different river",
    .default="A-B, different river"
  ))

fst_pi_corr_plot <- ggplot() + 
  geom_point(data=fst_pi_dat %>% filter(Type=="Diff"),
             mapping=aes(shape=Comparison_,
                         x=Fst_Mean,y=Pi_Corr),size=2,
             fill="lightgrey",stroke=0.3) +
  scale_shape_manual(values=c(21,22,24)) + 
  geom_point(data=fst_pi_dat %>% filter(Type=="Same"),
             mapping=aes(x=Fst_Mean,y=Pi_Corr,fill=Fill),
             size=2,shape=23,stroke=0.3) +
  scale_fill_manual(values=c(colour_vec[5],
                             colour_vec[c(4,3,1,2)])) + 
  #  guides(shape=guide_legend(override.aes = list(fill="grey")),
  #         fill="none") + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5),
        legend.position="none",
        axis.text.y=element_blank(),
        panel.grid=element_blank()) +
  scale_y_continuous(limits=c(0.35,1),expand=c(0,0)) +
  labs(y = expression(cor ~ "(" ~ pi[1] ~ "," ~ pi[2] ~ ")"),
       x=expression(F[ST])) + 
  scale_x_continuous(limits=c(0, 0.5),
                     breaks=seq(0,0.5,0.1)) + 
  geom_abline(slope=-1,intercept=1,linetype="dashed")

png("../Figures/pi_dxy_fst.png",res=300,
    width=6,height=3.5,units='in')
pi_corr_boxplot +
  fst_pi_corr_plot + 
  plot_layout(nrow=1,axes="collect",guides="collect")
dev.off()

###########################################
#                                         #
#          Pi dxy correlations            #
#                                         #
###########################################

# Get diversity in above-falls populations
pi_below <- pi %>% filter(grepl("_B",Pop)) %>% 
  mutate(River=substr(Pop,1,2),Type="Anadromous") %>%
  select(Chrom,Start,River,Pi,Type,Pop,Pi_Log)
# Get diversity in below-falls populations
pi_above <- pi %>% filter(grepl("_A",Pop)) %>% 
  mutate(River=substr(Pop,1,2),Type="Resident") %>%
  select(Chrom,Start,River,Pi,Type,Pop,Pi_Log)
# Get divergence of all river pairs
dxy_river <- dxy %>% filter(Type=="Same") %>% 
  mutate(River=substr(Pop1,1,2)) %>%
  select(Chrom,Start,River,Dxy,Dxy_Log)

# Yes, very strongly, almost 1 to 1

# Also make this figure with in-river mean pi
pi_dxy <- merge(pi_below[,-c(5,6)],pi_above[,-c(5,6)],
                by=c("Chrom","Start","River")) %>%
  mutate(Mean_Pi = (Pi_Log.x+Pi_Log.y)/2) %>%
  merge(.,dxy_river,by=c("Chrom","Start","River")) %>%
  mutate(River=factor(River,
                      levels=c("CT","EF","RO","WE","RY"),
                      labels=c("Cottoners","Erriff","Rough","Gweebarra","Ray"))) %>%
  ggplot(aes(x=Mean_Pi,y=Dxy_Log)) + 
  geom_point(size=0.6,alpha=0.2,stroke=0) + 
  labs(x=expression(log[10](pi)),
       y=expression(log[10](D[XY]))) + 
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        legend.position="none",
        axis.title.y=element_text(angle=0,vjust=0.5),
        panel.grid=element_blank(),
        strip.background = element_blank()) + 
  facet_wrap(~River,nrow=1) + 
  geom_abline(aes(slope=1,intercept=0,colour=River),linewidth=0.75,linetype="dashed",alpha=0.5) +
  geom_smooth(linewidth=0.75,method="lm",se=F,aes(colour=River)) + 
  scale_colour_manual(values=pop_info$Colour[c(10,8,6,4,2)])

png("../Figures/pi_dxy_mean.png",res=300,width=9,height=2.7,units='in')
pi_dxy
dev.off()


###########################################
#                                         #
#              Ne and div.                #
#                                         #
###########################################


# Plot all trajectories on top of one another
p1 <- ggplot(trajectory_data) + 
  geom_rect(inherit.aes=NULL,
            data=data.frame(xmin=16,xmax=31,ymin=1e-5,ymax=1e9),
            mapping=aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
            colour="gray95",fill="gray95") +
  geom_line(aes(x=year,y=Ne_median,colour=River,linetype=Type),
            linewidth=1.15) + 
  scale_y_continuous(trans="log10",
                     breaks=c(1e0,1e1,1e2,1e3,1e4),
                     labels=c(3,4,5,6,7)) + 
  scale_x_continuous(trans="log10",
                     breaks=c(0.1,1,10,100,1000),
                     labels=c(2,3,4,5,6)) +
  coord_cartesian(xlim=c(0.3,2e2),ylim=c(5e-1,4.5e3),expand=0) +
  theme_bw() + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        legend.position=c(0.8,0.15),
        legend.title=element_blank(),
        legend.background = element_rect(fill="white",colour="black"),
        axis.title.y=element_text(angle=0,vjust=0.5)) + 
  labs(y=expression(log[10](N[e])),
       x=expression(log[10](Years~ago))) + 
  scale_colour_manual(breaks=c("RY","WE","RO","EF","CT"),
                      labels=c("Ray","Gweebarra","Rough","Erriff","Cottoners"),
                      values=colour_vec) +
  annotate("text",x=22.2,y=9e2,label="LGM") + 
  scale_linetype_manual(values=c(1,3),
                        labels=c("Below-falls","Above-falls")) + 
  guides(colour="none",linetype="none")


# Save some pi summaries 
pi_summ <- pi %>%
  group_by(Pop) %>%
  summarise(Pi_Mean=weighted.mean(Pi_Log,NSites),
            Pi_SD=sqrt(weighted.var(Pi_Log,NSites))/n()) %>%
  merge(.,pop_info) %>%
  select(Pop, River, Type, Pi_Mean, Pi_SD)

# Now plot pi against ne
p2 <- merge(pi_summ,ne_data %>% select(Pop,Ne_Lon_Med),
            by="Pop") %>%
  ggplot(aes(x=log10(Ne_Lon_Med*1000),y=Pi_Mean)) + 
  geom_line(aes(group=River)) + 
  geom_point(aes(shape=Type,fill=River),
             size=3) + 
  scale_shape_manual(values=c(22,21),
                     labels=c("Above-falls","Below-falls")) + 
  scale_fill_manual(values=colour_vec) +
  guides(
    #    shape=guide_legend(override.aes = list(fill="grey")),
    #    fill=guide_legend(override.aes=list(shape=21,size=3)),
    shape="none",fill="none") + 
  theme_bw() +
  theme(axis.ticks=element_blank(),
        legend.position=c(0.8,0.15),
        legend.background = element_rect(fill=NA,colour="black"),
        panel.grid=element_blank(),
        legend.title = element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5)) + 
  labs(y=expression(atop(log[10] * "(" * pi * ")")),
       x=expression(atop(log[10] * "(Long-term " * N[e] * ")")))


png("../Figures/fig_2_test.png",res=300,width=9,height=4,units='in')
(p1 + p2) + plot_layout(width=c(2,1))
dev.off()


# Make legend plots
leg_col <- ggpubr::get_legend(ggplot(data=data.frame(x=1:5,y=1,
                                                     label=factor(c("Ray","Gweebarra","Rough","Erriff","Cottoners"),
                                                                  levels=c("Ray","Gweebarra","Rough","Erriff","Cottoners")))) +
                                geom_point(aes(x=x,y=y,fill=label),pch=21,size=3) + 
                                scale_fill_manual(values=colour_vec) + 
                                theme_bw() + 
                                theme(legend.position="right",legend.title=element_blank()))


png("../Figures/leg_col.png",res=300,width=2,height=4,units='in')
plot(leg_col)
dev.off()

leg_line <- ggpubr::get_legend(ggplot(data=data.frame(x=1:2,y=1,
                                                      label=factor(c("Below-falls","Above-falls")))) +
                                 geom_line(aes(x=x,y=y,linetype=label)) + 
                                 scale_linetype_manual(values=c(3,1)) + 
                                 theme_bw() + 
                                 theme(legend.position="top",legend.title=element_blank()))

png("../Figures/leg_line.png",res=300,width=6,height=1,units='in')
plot(leg_line)
dev.off()

leg_point <- ggpubr::get_legend(ggplot(data=data.frame(x=1:2,y=1,
                                                       label=factor(c("Below-falls","Above-falls")))) +
                                  geom_point(aes(x=x,y=y,shape=label),fill="lightgrey",size=2.5) + 
                                  scale_shape_manual(values=c(21,22)) + 
                                  theme_bw() + 
                                  theme(legend.position="top",legend.title=element_blank()))

png("../Figures/leg_point.png",res=300,width=6,height=1,units='in')
plot(leg_point)
dev.off()

rm(p1)
rm(p2)
rm(leg_point)
rm(leg_line)


###########################################
#                                         #
# Putting Ne*correlation results together #
#                                         #
###########################################


# Also do this for the lm of ne and cor
lm_plot_all <- (cds_cor_ne + labs(subtitle = "% exonic sites")) + 
  (dist_cor_ne + labs(subtitle = "distance to gene")) + 
  (rho_cor_ne + labs(subtitle = expression("recombination (" * cM^-Mb * ")"))) +
  plot_layout(ncol=3,axes="collect",guides="collect")

png("../Figures/ne_cor_plot_all.png",res=300,width=10,height=3.5,units='in')
plot(lm_plot_all)
dev.off()

###########################################
#                                         #
#           Diff. versus dist.            #
#                                         #
###########################################

### Analysing these values with respect to geographic distance

# Recreate Fst mean object
fst_means <- fst %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Fst_Mean=weighted.mean(Fst,NSites),
            Comparison=first(Comparison)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")))

# Get geographic distance for all anadromous pairs
unique_pairs <- dxy %>% 
  select(Pop1,Pop2) %>%
  filter(grepl("_B",Pop1) & grepl("_B",Pop2)) %>%
  mutate(Pair=paste0(Pop1,"-",Pop2)) %>%
  select(Pair) %>% unique() %>% pull(Pair)
unique_pairs <- data.frame(Pair=c(unique_pairs,c("CT_B-CT_B",
                                                 "RY_B-RY_B",
                                                 "EF_B-EF_B",
                                                 "RO_B-RO_B",
                                                 "WE_B-WE_B")))
unique_pairs$Distance_m <- NA
unique_pairs$Pop1 <- substr(unique_pairs$Pair,1,4)
unique_pairs$Pop2 <- substr(unique_pairs$Pair,6,9)

for(i in 1:nrow(unique_pairs)){
  
  pop1_longlat <- pop_info %>% filter(Pop==unique_pairs$Pop1[i]) %>% select(Lon,Lat) %>% unlist()
  pop2_longlat <- pop_info %>% filter(Pop==unique_pairs$Pop2[i]) %>% select(Lon,Lat) %>% unlist()
  
  unique_pairs$Distance_m[i] <- geosphere::distHaversine(pop1_longlat,pop2_longlat)
  
}

# Now merge with mean Fst and plot

# Function to make data.frame for geom segment from data.frame and two variables
get_seg <- function(dat,var1,var2){
  
  # Extract variables, turn into matrices
  var1_ <- dat[,var1]
  var2_ <- dat[,var2]
  
  # Produce model
  model <- lm(var1_~var2_)
  
  # Get coefficients
  intercept=model$coefficients[1]
  slope=model$coefficients[2]
  
  # Now to get a p-value, we will do a mantel test instead
  m1 <- dat %>% select(Pop1,Pop2,all_of(var1)) %>% 
    tidyr::pivot_wider(values_from=var1,names_from="Pop1") %>% 
    select(-Pop2) %>% as.matrix %>% as.dist
  m2 <- dat %>% select(Pop1,Pop2,all_of(var2)) %>% 
    tidyr::pivot_wider(values_from=var2,names_from="Pop1") %>% 
    select(-Pop2) %>% as.matrix %>% as.dist
  mantel_ <- ade4::mantel.rtest(m1=m1,m2=m2,nrepet=99)
  
  
  # Make segment data.frame
  seg <- data.frame(x=min(var2_),xend=max(var2_),
                    y=intercept,yend=intercept+slope*(max(var2_)-min(var2_)),
                    p=round(summary(model)$coefficients[2,4],2))
  
}

model_dat1 <- merge(fst_means,unique_pairs,by=c("Pop1","Pop2"))
model_dat2 <- merge(fst_means,unique_pairs,by=c("Pop1","Pop2")) %>% filter(!grepl("CT",Pair))
line_dat <- rbind(get_seg(model_dat1,"Fst_Mean","Distance_m") %>% mutate(Data="All pairs"),
                  get_seg(model_dat2,"Fst_Mean","Distance_m") %>% mutate(Data="Cottoners excluded"))

fst_dist_plot <- model_dat1 %>%
  ggplot(aes(x=Distance_m/1000,y=Fst_Mean))+
  geom_segment(data=line_dat,aes(x=x/1000,xend=xend/1000,y=y,yend=yend,
                                 colour=Data,linetype=Data),
               size=1.5) +
  geom_point(size=3,fill="lightgrey",pch=21) +
  theme_bw() +
  annotate("text",x=I(0.85),y=I(0.59),
           hjust=0.5,vjust=-0.5,
           label=paste0("p = ",line_dat$p[1])) +
  annotate("text",x=I(0.4),y=I(0.12),
           hjust=0.5,vjust=-0.5,
           label=paste0("p = ",line_dat$p[2])) + 
  scale_colour_manual(values=c("black","lightgrey")) + 
  scale_linetype_manual(values=c("solid","dashed")) + 
  labs(x="Distance (km)",
       y=expression(atop(F[st]))) + 
  theme(axis.ticks=element_blank(),
        panel.grid=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5)) +
  guides(linetype=guide_legend(override.aes = list(linetype="solid")))

# Put together
png("../Figures/fst_distance_plot.png",res=300,width=5,height=5,units='in')
fst_dist_plot
dev.off()

### Will this be different if I use Sophia's river distances?
ggplot(model_dat1,
       aes(Distance_m,Distance_water_m)) + 
  geom_smooth(method="lm",se=F) + 
  geom_point()
cor(model_dat1$Distance_m,model_dat1$Distance_water_m)
# No, almost perfectly correlated

###########################################
#                                         #
#           Diff. for all pairs           #
#                                         #
###########################################

# Now make plots of Dxy, a combination of heatmaps and boxplots
dxy_boxplot <- dxy %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Dxy_Mean=weighted.mean(Dxy_Log,NSites),
            Comparison=first(Comparison),
            Type=first(Type)) %>%
  mutate(Fill=ifelse(Type=="Same",paste0(Pop1,Pop2),Type)) %>%
  ggplot(aes(Comparison,y=Dxy_Mean)) + 
  geom_boxplot(outlier.alpha=0) + 
  geom_point(position=position_jitter(width=0.1),
             aes(fill=Fill),pch=21,size=2) + 
  scale_fill_manual(values=c(colour_vec[5],"lightgrey",
                             colour_vec[c(4,3,1,2)])) +
  theme_bw() + 
  labs(y = expression(log[10](D[XY]))) +
  facet_grid(.~Type,
             space="free_x",scales="free_x",
             switch="x",
             labeller = labeller(Type = c("Diff" = "Between\nriver",
                                          "Same" = "Within\nriver"))) +
  theme(panel.grid=element_blank(),
        axis.ticks.x=element_blank(),
        legend.position="none",
        axis.title.x=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5),
        strip.placement='outside',
        strip.background.x=element_blank(),
        strip.text=element_text(size=12,color="black"),
        panel.border=element_blank(),
        axis.line.x=element_line(),
        axis.line.y=element_line()) +
  scale_y_continuous(limits=c(-3.082,-2.997),
                     breaks=seq(-3.08,-3,0.02))


# Now make plots of Fst, a combination of heatmaps and boxplots
fst_boxplot <- fst %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Fst_Mean=weighted.mean(Fst,NSites),
            Comparison=first(Comparison),
            Type=first(Type)) %>%
  mutate(Fill=ifelse(Type=="Same",paste0(Pop1,Pop2),Type)) %>%
  ggplot(aes(Comparison,y=Fst_Mean)) + 
  geom_boxplot(outlier.alpha=0) + 
  geom_point(position=position_jitter(width=0.1),
             aes(fill=Fill),pch=21,size=2) + 
  scale_fill_manual(values=c(colour_vec[5],"lightgrey",
                             colour_vec[c(4,3,1,2)])) +
  theme_bw() + 
  labs(y = expression(F[ST])) +
  facet_grid(.~Type,
             space="free_x",scales="free_x",
             switch="x",
             labeller = labeller(Type = c("Diff" = "Between\nriver",
                                          "Same" = "Within\nriver"))) +
  theme(panel.grid=element_blank(),
        axis.ticks.x=element_blank(),
        legend.position="none",
        axis.title.x=element_blank(),
        axis.title.y=element_text(angle=0,vjust=0.5),
        strip.placement='outside',
        strip.background.x=element_blank(),
        strip.text=element_text(size=12,color="black"),
        panel.border=element_blank(),
        axis.line.x=element_line(),
        axis.line.y=element_line()) +
  scale_y_continuous(limits=c(0,0.5))

# Now make a heatmap with Dxy on one diagonal and Fst on the other

# Summarise mean_dxy
dxy_means <- dxy %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Dxy_Mean=weighted.mean(Dxy_Log,NSites),
            Comparison=first(Comparison)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")))
dxy_means <- rbind(dxy_means,
                   data.frame(Pop1=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B"),
                              Pop2=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B"),
                              Dxy_Mean=NA,Comparison=NA)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")))

# Now just do mean_fst
fst_means <- fst %>% 
  group_by(Pop1,Pop2) %>%
  summarise(Fst_Mean=weighted.mean(Fst,NSites),
            Comparison=first(Comparison)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")))
# Flip around the populations
p1 <- fst_means$Pop1 ; p2 <- fst_means$Pop2
fst_means$Pop1 <- p2 ; fst_means$Pop2 <- p1
fst_means <- rbind(fst_means,
                   data.frame(Pop1=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B"),
                              Pop2=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B"),
                              Fst_Mean=NA,Comparison=NA)) %>%
  mutate(Pop1=factor(Pop1,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")),
         Pop2=factor(Pop2,
                     levels=c("CT_A","CT_B","EF_A","EF_B","RO_A","RO_B","WE_A","WE_B","RY_A","RY_B")))

# Flip around some labels, mismatch between ordering of Pop1/Pop2 by latitude and alphabetically
for(i in 1:nrow(fst_means)){
  if(grepl("WE",fst_means$Pop1[i]) & grepl("RY",fst_means$Pop2[i])){
    pop1_ <- fst_means$Pop1[i]
    pop2_ <- fst_means$Pop2[i]
    fst_means$Pop1[i] <- pop2_
    fst_means$Pop2[i] <- pop1_
  }}

for(i in 1:nrow(dxy_means)){
  if(grepl("RY",dxy_means$Pop1[i]) & grepl("WE",dxy_means$Pop2[i])){
    pop1_ <- dxy_means$Pop1[i]
    pop2_ <- dxy_means$Pop2[i]
    dxy_means$Pop1[i] <- pop2_
    dxy_means$Pop2[i] <- pop1_
  }}


# Make heatmap, huge bloody figure

dxy_fst_heatmap <- ggplot() + 
  theme_bw() + 
  geom_tile(data=fst_means,aes(Pop1,Pop2,fill=Fst_Mean),
            colour="black",linewidth=0.45) +
  geom_text(data=fst_means,aes(x=Pop1,y=Pop2,label=round(Fst_Mean,3))) +
  scale_fill_gradient(low="white",high="grey38",
                      na.value="black") +
  new_scale_fill() +
  geom_tile(data=dxy_means,aes(Pop1,Pop2,fill=Dxy_Mean),
            colour="black",linewidth=0.45) + 
  geom_text(data=dxy_means,aes(x=Pop1,y=Pop2,label=round(Dxy_Mean,3))) +
  scale_fill_gradient(low="white",high="grey38",
                      na.value = "black") + 
  theme(panel.grid=element_blank(),
        panel.border=element_blank(),
        axis.ticks=element_blank(),
        axis.title=element_blank(),
        axis.text=element_blank(),
        plot.margin = unit(c(0.5,1,1,1),"cm"),
        #        legend.frame=element_rect(colour="black"),
        #        legend.ticks = element_line(colour="black"),
        legend.position="none") + 
  annotate("point",x=1:10,y=0.3,pch=rep(c(21,22),5),
           size=3,fill=rev(rep(colour_vec,each=2))) + 
  annotate("point",x=0.3,y=1:10,pch=rep(c(21,22),5),
           size=3,fill=rev(rep(colour_vec,each=2))) +
  coord_cartesian(clip="off") + 
  annotate("segment",
           x=c(1,3,5,7,9)-0.05,xend=c(2,4,6,8,10)+0.05,y=0.1,yend=0.1) +
  annotate("segment",
           y=c(1,3,5,7,9)-0.05,yend=c(2,4,6,8,10)+0.05,x=0.1,xend=0.1) +
  annotate("text",x=seq(1.5,9.5,2),y=-0.1,label=c("CT","EF","RO","WE","RY"),vjust=0.5) +
  annotate("text",y=seq(1.5,9.5,2),x=-0.1,label=c("CT","EF","RO","WE","RY"),hjust=0.8) + 
  annotate("text",x=5.5,y=10.8,label=expression(log[10](D[XY]))) +
  annotate("text",x=10.9,y=5.5,label=expression(F[ST])) + 
  annotate("point",x=c(2.5,6.5),y=-0.5,pch=c(21,22),fill="lightgrey",size=3)+
  annotate("text",x=c(2.7,6.7),y=-0.5,label=c("Above-falls","Below-falls"),hjust=0)

# Put it all together
layout <- "
ACC
BCC
"

full_plot <- (dxy_boxplot + theme(axis.text.x=element_blank(),
                                  strip.text = element_blank(),
                                  axis.line.x=element_blank())) + 
  fst_boxplot + 
  free(dxy_fst_heatmap) + 
  plot_layout(design=layout,guides="collect")

png("../Figures/differentiation_summary.png",res=300,width=12,height=8,units='in')
plot(full_plot)
dev.off()

rm(full_plot)
rm(dxy_boxplot)
rm(fst_boxplot)
rm(dxy_fst_heatmap)

