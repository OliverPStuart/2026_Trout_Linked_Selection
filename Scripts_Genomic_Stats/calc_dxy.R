#########################################
#                                       #
#   Calculates Dxy from mafs files      #
#                                       #
#   Original Author: Joshua Penalba     #
#   Date: 22 Oct 2016                   #
#   Updated By: Oliver Stuart           #
#   Date: 03 Jun 2025                   #
#                                       #
#########################################

# NOTES

# https://github.com/mfumagalli/ngsPopGen/blob/master/scripts/calcDxy.R

# Unlike the original script, this script calculates Dxy unpolarised. ANGSD is
# used to find segregating alleles among all populations, then these sites are
# taken and indexed (after masking with population-specific masks) and re-used
# to estimate population-specific frequencies. This ensures that sites are kept
# regardless of the frequency in the focal population. The major and minor are
# fixed to the frequency with respect to all populations pooled.

# This script has two outputs:
#   {pop1}-{pop2}-{chromosome}.site_dxy:
#     Dxy per site for all intersection sites.
#   {pop1}-{pop2}-{chromosome}.window_dxy:
#     Dxy in 100kb windows, normalised by the number of sites included in the
#     window after accounting for the intersection of the population-specific
#     masks.

### Creating an argument parser
library("optparse")

option_list = list(
  make_option(c("-a","--pop1"), type="character",default=NULL,help="path to mafs file for pop 1",metavar="character"),
  make_option(c("-b","--pop2"), type="character",default=NULL,help="path to mafs file for pop 2",metavar="character"),
  make_option(c("-w","--windows"), type="character",default=NULL,help="path to file with window coordinates and mask length",metavar="character"),
  make_option(c("-o","--out"), type="character",default="out",help="prefix for outputs",metavar="character")
)
opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)

### Troubleshooting input
if(is.null(opt$pop1) | is.null(opt$pop2) | is.null(opt$windows)){
  print_help(opt_parser)
  stop("One or more inputs are missing", call.=FALSE)
}

### Reading data in
allfreq1 <- read.table(opt$pop1,sep='\t',row.names=NULL, header=T)
allfreq2 <- read.table(opt$pop2,sep='\t',row.names=NULL, header=T)
windows <- read.table(opt$windows,sep="\t",row.names=NULL,header=F)
colnames(windows) <- c("chromo","start","end","accessible")

### Prefix for file printing
prefix <- opt$out

### Manipulating the table and print dxy table
allfreq <- merge(allfreq1, allfreq2, by=c("chromo","position"))
allfreq <- allfreq[order(allfreq$chromo, allfreq$position),]

### Actual dxy calculation
allfreq <- transform(allfreq, dxy=(knownEM.x*(1-knownEM.y))+(knownEM.y*(1-knownEM.x)))

### Save per site table
write.table(allfreq[,c("chromo","position","dxy")], file=paste0(prefix,".site_dxy"),quote=FALSE, row.names=FALSE, sep='\t')

### Loop over the regions in the chromosome to get windowed dxy
windows$dxy <- NA
windows$Nsites <- NA

for(i in 1:nrow(windows)){
  
  # Get all dxy values
  dxys <- allfreq$dxy[allfreq$position <= windows$end[i] &
                        allfreq$position > windows$start[i]]
  
  # Calculate mean dxy and add to data.frame, also add Nsites
  windows$dxy[i] <- sum(dxys) / windows$accessible[i]
  windows$Nsites[i] <- length(dxys)
  
}

### Write window dxy
### Remove accessible column, same for all
write.table(windows[,-4], file=paste0(prefix,".window_dxy"),quote=FALSE, row.names=FALSE, sep='\t')
