# Script to analyse Mendelian trios for S. trutta linkage map

setwd("/Volumes/Synclair/Trout_Linked_Selection/")

library(ggplot2)
library(magrittr)
library(dplyr)

# Not-in
`%ni%` <- Negate(`%in%`)

# Read in depth file
mendel <- read.table("Variants/out.mendel",header=T,stringsAsFactors = F)%>% 
  mutate(Child_ID=substr(FAMILY,1,10),
         Family_ID=ifelse(grepl("906",FAMILY),2,4))
# Also get child ID and family ID values

# Is either family producing excess errors
mendel %>%
  count(Family_ID)
# No

# Is any offspring producing excess errors
mendel %>%
  count(Child_ID)
# No, not especially

# Are any specific loci causing excess errors
mendel %>%
  group_by(CHR,POS) %>%
  dplyr::summarise(N=n()) %>%
  ungroup %>%
  count(N) %>%
  arrange(n) %>%
  print(n=Inf)

# If we remove say the top 10 worst offspring for errors, does that change anything?
bad_children <- mendel %>%
  count(Child_ID) %>% arrange(-n) %>%
  slice_head(n=10) %>% pull(Child_ID)
mendel %>%
  filter(Child_ID %ni% bad_children) %>%
  group_by(CHR,POS) %>%
  dplyr::summarise(N=n()) %>%
  ungroup %>%
  count(N) %>%
  arrange(n) %>%
  print(n=Inf)
# Barely changes it, so it's not a few poorly genotyped individuals

# Let's remove from consideration all variants that have more than 1 Mendelian error
mendel %>%
  group_by(CHR,POS) %>%
  filter(n() > 1) %>%
  select(CHR,POS) %>% unique %>%
  write.table(.,"Variants/bad_mendel_loci",
              quote=F,sep="\t",
              col.names=F,row.names=F)

