setwd("/Volumes/Synclair/Trout_Linked_Selection/")

###########################################
#                                         #
#                 Setup                   #
#                                         #
###########################################


### Libraries

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(magrittr)
  library(tidyr)
  library(sf)
  library(scales)
  library(ggnewscale)
  library(ggspatial)
  library(sp)
})

### Directories

source("Scripts/config.R")

### Functions

# My favourite function
`%ni%` <- Negate(`%in%`)

# custom formatting function
scaleFUN <- function(x) sprintf("%.1fk", x/1000)

### Base map

# Get ROI and NI county border shapefiles and combine
ROI_counties <- st_read("Data/Shapefiles/ROI_Counties/Census2011_Admin_Counties_generalised20m.shp", quiet = TRUE)
NI_counties <-  st_read("Data/Shapefiles/NI_Counties/OSNI_Open_Data_-_50K_Boundaries_-_NI_Counties.shp", quiet = TRUE)

# Now read in Shannon-aware shapefile and crop both by it
shannon_roi <- st_read("Data/Shapefiles/Isles/Ir_UK.shp")
shannon_roi <- sf::st_transform(shannon_roi,
                                crs=st_crs(ROI_counties))
Ireland <- st_intersection(ROI_counties, shannon_roi)
N_Ireland <- st_intersection(NI_counties, shannon_roi)

# Now Get site details
pop_info <- read.table("Data/pop_info.txt",header=T,stringsAsFactors=F,comment.char = "$")
pop_info_plot <- pop_info %>%
  arrange(River,Type) %>%
  sf::st_as_sf(coords = c("Easting", "Northing"),
               crs=st_crs(Ireland))
# Create one of mean river coordinates for summary map
summary_details_plot <- pop_info %>% 
  group_by(River) %>% 
  summarise(Easting=mean(Easting),Northing=mean(Northing),
            Colour=colorRampPalette(Colour)(3)[2]) %>% 
  sf::st_as_sf(coords = c("Easting", "Northing"),
               crs=st_crs(Ireland))

# Get falls and convert to geo objects too
falls <- read.table("Data/falls.txt",sep="\t",header=T) %>%
  sf::st_as_sf(coords = c("Easting", "Northing"),
               crs=st_crs(Ireland))

# Now get rivers and lakes for ROI
lakes <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Rivers&Lakes/Shapefiles/WFD_LakeSegment.shp")
rivers <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Rivers&Lakes/Shapefiles/WATER_RivNetRoutes.shp")
rivers_NI <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Rivers_NI/ehsgis_EHS_RiverSegment.shp")
lakes_NI <- st_read("/Users/ollie/Documents/UCC_Sync/Projects/2024_Hybrid_SNP_Monitoring/Shapefiles/Lakes_of_Northern_Ireland_-1269863036628210058/Lakes_of_Northern_Ireland.shp")

# Save a base map
base_map <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=N_Ireland, colour=NA,fill="grey82") +
  geom_sf(data=rivers %>% filter(!is.na(EPA_NAME), ORDER_ > 1),
          colour="cornflowerblue",
          linewidth=0.05) +
  geom_sf(data=rivers_NI %>% filter(MAIN=="Y" | STRAHLER %in% c(2,3)),
          colour="cornflowerblue",
          linewidth=0.05) + 
  geom_sf(data=lakes %>% filter(AREA_ > 10),
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=lakes_NI %>% filter(area_ha > 150),
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  geom_sf(data=N_Ireland, colour="black",fill=NA,alpha=0.2) +
  theme_bw() + 
  annotation_north_arrow(location = "tl", which_north = "true", 
                         pad_x = unit(0.1, "in"), pad_y = unit(0.1, "in"),
                         style = north_arrow_fancy_orienteering) +
  geom_sf(data=summary_details_plot,mapping=aes(fill=River),size=4,pch=23) + 
  scale_fill_manual(values=summary_details_plot$Colour) +
  coord_sf(xlim = c(33000,360000), ylim = c(35000,450000)) +
  theme(legend.position="none",
        panel.grid=element_line(colour="black",linewidth=0.1),
        axis.ticks=element_blank()) + 
  scale_y_continuous(breaks=seq(51.5,55,0.5),
                     labels=scaleFUN(seq(51.5,55,0.5))) + 
  scale_x_continuous(breaks=seq(-10,-6,1),
                     labels=scaleFUN(seq(-10,-6,1))) + 
  labs(x=paste0("Longitude (\u00B0)"),
       y=paste0("Latitude (\u00B0)"))

# Now zoom into individual places

# Cottoners
river="Cottoners"
colour_ <- colorRampPalette(pop_info$Colour[pop_info$River==river])(3)[2]
cottoners <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=rivers %>% filter(ORDER_>1 | SegmentLen > 1500),
          colour="cornflowerblue",
          linewidth=0.5) +
  geom_sf(data=lakes,
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  theme_bw() + 
  labs(x="Long",y="Lat") +
  geom_sf(data=pop_info_plot,
          mapping=aes(shape=Type),size=3.5,fill=colour_) + 
  geom_sf(data=falls,colour="black",pch=4,stroke=1.25) +
  scale_shape_manual(values=c(22,21)) +
  coord_sf(xlim=c(7.38e4+500,8.04e4-500),ylim=c(8.42e4+500,9.08e4-500)) + 
  theme(legend.position="none",
        axis.ticks=element_blank(),
        axis.title=element_blank(),
        axis.text=element_blank(),
        panel.background = element_blank()) +
  annotation_scale(location = "br",
                   bar_cols = "black",
                   width_hint=0.2,
                   text_cex=0) +
  annotate("label", x = I(0.93), y = I(0.9), label = "Cottoners (CT)",hjust=1,
           size=3)


# Erriff
river="Erriff"
colour_ <- colorRampPalette(pop_info$Colour[pop_info$River==river])(3)[2]
erriff <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=rivers %>% filter(ORDER_ > 1 | SegmentLen > 1500),
          colour="cornflowerblue",
          linewidth=0.5) +
  geom_sf(data=lakes,
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  theme_bw() + 
  labs(x="Long",y="Lat") +
  geom_sf(data=pop_info_plot,
          mapping=aes(shape=Type),size=3.5,fill=colour_) +
  geom_sf(data=falls,colour="black",pch=4,stroke=1.25) +
  scale_shape_manual(values=c(22,21)) +
  coord_sf(xlim=c((0.876)*1e5,(1.056)*1e5),
           ylim=c((2.5925)*1e5,(2.7725)*1e5)) + 
  theme(legend.position="none",
        axis.ticks=element_blank(),
        axis.title=element_blank(),
        axis.text=element_blank(),
        panel.grid = element_blank()) +
  annotation_scale(location = "br",
                   bar_cols = "black",
                   width_hint=0.1,
                   text_cex=0) +
  annotate("label", x = I(0.93), y = I(0.9), label = "Erriff (EF)",hjust=1,
           size=3)

# Rough
river="Rough"
colour_ <- colorRampPalette(pop_info$Colour[pop_info$River==river])(3)[2]
rough <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=rivers %>% filter(ORDER_ > 1 | SegmentLen > 1500),
          colour="cornflowerblue",
          linewidth=0.5) +
  geom_sf(data=lakes,
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  theme_bw() + 
  labs(x="Long",y="Lat") +
  geom_sf(data=pop_info_plot,
          mapping=aes(shape=Type),size=3.5,fill=colour_) + 
  geom_sf(data=falls,colour="black",pch=4,stroke=1.25) +
  scale_shape_manual(values=c(22,21)) +
  coord_sf(xlim=c(0.96e5,0.994e5),ylim=c(3.0315e5,3.0655e5)) + 
  theme(legend.position="none",
        axis.ticks=element_blank(),
        axis.title=element_blank(),
        axis.text=element_blank(),
        panel.background = element_blank()) +
  annotation_scale(location = "br",
                   bar_cols = "black",
                   width_hint=0.4,
                   text_cex = 0) +
  annotate("label", x = I(0.93), y = I(0.9), label = "Rough (RO)",hjust=1,
           size=3)


# Gweebarra
river="Gweebarra"
colour_ <- colorRampPalette(pop_info$Colour[pop_info$River==river])(3)[2]
gweebarra <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=rivers %>% filter(ORDER_ > 1 | SegmentLen > 1500),
          colour="cornflowerblue",
          linewidth=0.5) +
  geom_sf(data=lakes %>% filter(AREA_ > 0.2),
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  theme_bw() + 
  labs(x="Long",y="Lat") +
  geom_sf(data=pop_info_plot,
          mapping=aes(shape=Type),size=3.5,fill=colour_) + 
  geom_sf(data=falls,colour="black",pch=4,stroke=1.25) +
  scale_shape_manual(values=c(22,21)) +
  coord_sf(xlim=c(1.875e5,1.925e5),ylim=c(4.005e5,4.055e5)) + 
  theme(legend.position="none",
        axis.ticks=element_blank(),
        axis.title=element_blank(),
        axis.text=element_blank(),
        panel.background = element_blank()) +
  annotation_scale(location = "br",
                   bar_cols = "black",
                   width_hint=0.2,
                   text_cex=0) +
  annotate("label", x = I(0.93), y = I(0.9), label = "Gweebarra (WE)",hjust=1,
           size=3)

# Ray
river="Ray"
colour_ <- colorRampPalette(pop_info$Colour[pop_info$River==river])(3)[2]
ray <- ggplot() +
  geom_sf(data=Ireland, colour=NA,fill="grey95") +
  geom_sf(data=rivers %>% filter(ORDER_ > 1 | SegmentLen > 1500),
          colour="cornflowerblue",
          linewidth=0.5) +
  geom_sf(data=lakes %>% filter(AREA_ > 0.2 & NAME != "New Lake"),
          colour=NA,fill="cornflowerblue") +
  geom_sf(data=Ireland, colour="black",fill=NA) +
  theme_bw() + 
  labs(x="Long",y="Lat") +
  geom_sf(data=pop_info_plot,
          mapping=aes(shape=Type),size=3.5,fill=colour_) + 
  scale_shape_manual(values=c(22,21)) +
  geom_sf(data=falls,colour="black",pch=4,stroke=1.5) +
  coord_sf(xlim=c(1.896e5,2.036e5),ylim=c(4.23e5,4.37e5)) + 
  theme(legend.position="none",
        axis.ticks=element_blank(),
        axis.title=element_blank(),
        axis.text=element_blank(),
        panel.grid = element_blank()) +
  annotation_scale(location = "br",
                   bar_cols = "black",
                   width_hint=0.1,
                   text_cex=0) +
  annotate("label", x = I(0.93), y = I(0.9), label = "Ray (RY)",hjust=1,
           size=3)

# Define layout
layout <- "
DCB
EAA
FAA
"

# Save map as .png
png("Figures/whole_map.png",res=300,width=7,height=8,units='in')
base_map + ray + gweebarra + rough + erriff + cottoners + plot_layout(design=layout)
dev.off()

# Save legend figure as an additional figure to put on top

legend <- ggpubr::get_legend(ggplot(pop_info) +
  geom_point(aes(x=Easting,y=Northing,shape=Type)) + 
  theme_bw() + 
  scale_shape_manual(values=c(21,22)) +
  guides(shape=guide_legend(override.aes = list(size=4,fill="lightgrey"))) + 
  theme(legend.background = element_rect(colour="black"),
        legend.text = element_text(size=6),
        legend.title = element_blank(),
        plot.background = element_rect(fill='transparent',colour='transparent')))

png("Figures/map_legend.png",res=300,height=1.2,width=1.2,units='in',bg="transparent")
plot(legend) 
dev.off()

# Alternative
data.frame(x=1:4,y=1) %>%
  ggplot(aes(x=x,y=y,shape=as.factor(x))) + 
  geom_point(stroke=1.25) + 
  scale_shape_manual(values=c(21,22,4,15)) +
  theme_bw() + 
  theme(legend.background = element_rect(colour="black"),
        legend.text = element_text(size=6),
        legend.title = element_blank(),
        plot.background = element_rect(fill='transparent',colour='transparent'))

# Also save each part separately

layout <- "
#AA
#AA
###
"
png("Figures/base_map.png",res=300,width=7,height=8,units='in')
base_map + plot_layout(design=layout)
dev.off()

layout <- "
##A
#BC
#DE
"
png("Figures/inset_map.png",res=300,width=7,height=8,units='in',bg = "transparent")
ray + gweebarra + rough + erriff + cottoners + plot_layout(design=layout) & theme(plot.background = element_rect(fill='transparent',
                                                                                                                 colour='transparent'))
dev.off()

# What about all rivers as single columns?
layout <- "
A
B
C
D
E
"
png("Figures/inset_map_vertical.png",res=300,width=7,height=8,units='in',bg = "transparent")
ray + gweebarra + rough + erriff + cottoners + plot_layout(design=layout) & theme(plot.background = element_rect(fill='transparent',
                                                                                                                 colour='transparent'))
dev.off()

### Save all useful objects as .RData
save(cottoners,file="Data/cottoners_map.RData")
save(erriff,file="Data/erriff_map.RData")
save(rough,file="Data/rough_map.RData")
save(gweebarra,file="Data/gweebarra_map.RData")
save(ray,file="Data/ray_map.RData")
save(base_map,file="Data/base_map.RData")
