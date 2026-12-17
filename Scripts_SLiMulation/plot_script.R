
setwd("/Volumes/Synclair/Trout_Linked_Selection/Scripts/slimulations/pi_rho_decay/")

library(ggplot2)
library(patchwork)
library(dplyr)
library(magrittr)

`%ni%` <- Negate(`%in%`)

##############
############## Analyse results varying pre-bottleneck Ns
##############

d <- read.csv("results_varying_s.txt")
colnames(d) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","rep","S")
d <- d %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         S=factor(S,levels=c(0.001,0.002,0.01,0.02),
                  labels=c("Ns = 5",
                           "Ns = 10",
                           "Ns = 50",
                           "Ns = 100")))

# Plot trajectories
p1 <- d %>%
  group_by(cycle,S,Rho) %>%
  ungroup %>%
  group_by(cycle,S) %>%
  dplyr::summarise(Pi_Rho_Slope=lm(log(Pi)~log(Rho))$coefficients[2],
                   Pi_Rho_Slope_Sig=summary(lm(log(Pi)~log(Rho)))$coefficients[2,4] <= 0.05) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Slope)) + 
  geom_tile(inherit.aes=F,
            mapping=aes(alpha=Pi_Rho_Slope_Sig,x=cycle,y=1),
            height=Inf,fill="lightgrey") + 
  geom_line() + 
  scale_alpha_discrete(breaks=c(F, T),
                       range=c(0,0.5)) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black")) + 
  labs(x="Generations\npost-bottleneck (x1000)",
       alpha="Term\nsignificant?",
       y="Linear slope") + 
  facet_wrap(~S,nrow=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(49000,59000),expand=F,ylim=c(-0.002,0.017)) + 
  scale_x_continuous(breaks=1e4*c(5,5.2,5.4,5.6,5.8),
                     labels=c("0","2","4","6","8"))

# Now, what is the relationship of the slope of pi to rho over time
p2 <- d %>%
  group_by(cycle,S,Rho) %>%
  ungroup %>%
  group_by(cycle,S) %>%
  dplyr::summarise(Pi_Rho_Cor=cor(Pi,log(Rho)),
                   Pi_Rho_Cor_Sig=cor.test(Pi,log(Rho))$p.value <= 0.05) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_tile(inherit.aes=F,
            mapping=aes(alpha=Pi_Rho_Cor_Sig,x=cycle,y=1),
            height=Inf,fill="lightgrey") + 
  geom_line() + 
  scale_alpha_discrete(breaks=c(F, T),
                       range=c(0,0.5)) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black")) + 
  labs(x="Generations\npost-bottleneck (x1000)",
       alpha="Term\nsignificant?",
       y="Correlation") + 
  facet_wrap(~S,nrow=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(49000,59000),expand=F,ylim=c(-0.07,0.75)) + 
  scale_x_continuous(breaks=1e4*c(5,5.2,5.4,5.6,5.8),
                     labels=c("0","2","4","6","8"))

png("pi_rho_decay_varying_s.png",res=300,width=10,height=6,units='in')
p1 + p2 + plot_layout(ncol=1,axes="collect",guides="collect")
dev.off()


##############
############## Analyse results varying bottleneck intensity
##############

d <- read.csv("results_varying_bottleneck.txt")
colnames(d) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","Ne")
d <- d %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         Ne=factor(Ne,levels=c(5000,2500,1000,500,250,100),
                  labels=c("100 %",
                           "50 %",
                           "20 %",
                           "10 %",
                           "5 %",
                           "2 %")))

# Plot trajectories
p1 <- d %>%
  group_by(cycle,Ne,Rho) %>%
  ungroup %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Slope=lm(log(Pi)~log(Rho))$coefficients[2],
                   Pi_Rho_Slope_Sig=summary(lm(log(Pi)~log(Rho)))$coefficients[2,4] <= 0.05) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Slope)) + 
  geom_tile(inherit.aes=F,
            mapping=aes(alpha=Pi_Rho_Slope_Sig,x=cycle,y=1),
            height=Inf,fill="lightgrey") + 
  geom_line() + 
  scale_alpha_discrete(breaks=c(F, T),
                       range=c(0,0.5)) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black")) + 
  labs(x="Generations\npost-bottleneck (x1000)",
       alpha="Term\nsignificant?",
       y="Linear slope") + 
  facet_wrap(~Ne,nrow=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(49000,59000),expand=F,ylim=c(-0.002,0.017)) + 
  scale_x_continuous(breaks=1e4*c(5,5.2,5.4,5.6,5.8),
                     labels=c("0","2","4","6","8"))

# Now, what is the relationship of the slope of pi to rho over time
p2 <- d %>%
  group_by(cycle,Ne,Rho) %>%
  ungroup %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Cor=cor(Pi,log(Rho)),
                   Pi_Rho_Cor_Sig=cor.test(Pi,log(Rho))$p.value <= 0.05) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_tile(inherit.aes=F,
            mapping=aes(alpha=Pi_Rho_Cor_Sig,x=cycle,y=1),
            height=Inf,fill="lightgrey") + 
  geom_line() + 
  scale_alpha_discrete(breaks=c(F, T),
                       range=c(0,0.5)) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black")) + 
  labs(x="Generations\npost-bottleneck (x1000)",
       alpha="Term\nsignificant?",
       y="Correlation") + 
  facet_wrap(~Ne,nrow=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(49000,59000),expand=F,ylim=c(-0.07,0.75)) + 
  scale_x_continuous(breaks=1e4*c(5,5.2,5.4,5.6,5.8),
                     labels=c("0","2","4","6","8"))

png("pi_rho_decay_varying_Ne.png",res=300,width=10,height=6,units='in')
p1 + p2 + plot_layout(ncol=1,axes="collect",guides="collect")
dev.off()


##############
############## Analyse results varying bottleneck intensity, no selection
##############

d <- read.csv("results_varying_bottleneck_nosel.txt")
colnames(d) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","Ne")
d <- d %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         Ne=factor(Ne,levels=c(5000,2500,1000,500,250,100),
                   labels=c("100 %",
                            "50 %",
                            "20 %",
                            "10 %",
                            "5 %",
                            "2 %")))

# Plot trajectories
p1 <- d %>%
  group_by(cycle,Ne,Rho) %>%
  ungroup %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Slope=lm(log(Pi)~log(Rho))$coefficients[2],
                   Pi_Rho_Slope_Sig=summary(lm(log(Pi)~log(Rho)))$coefficients[2,4] <= 0.05) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Slope)) + 
  geom_tile(inherit.aes=F,
            mapping=aes(alpha=Pi_Rho_Slope_Sig,x=cycle,y=1),
            height=Inf,fill="lightgrey") + 
  geom_line() + 
  scale_alpha_discrete(breaks=c(F, T),
                       range=c(0,0.5)) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black")) + 
  labs(x="Generations\npost-bottleneck (x1000)",
       alpha="Term\nsignificant?",
       y="Linear slope") + 
  facet_wrap(~Ne,nrow=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(49000,59000),expand=F,ylim=c(-0.002,0.017)) + 
  scale_x_continuous(breaks=1e4*c(5,5.2,5.4,5.6,5.8),
                     labels=c("0","2","4","6","8"))

# Now, what is the relationship of the slope of pi to rho over time
p2 <- d %>%
  group_by(cycle,Ne,Rho) %>%
  ungroup %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Cor=cor(Pi,log(Rho)),
                   Pi_Rho_Cor_Sig=cor.test(Pi,log(Rho))$p.value <= 0.05) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_tile(inherit.aes=F,
            mapping=aes(alpha=Pi_Rho_Cor_Sig,x=cycle,y=1),
            height=Inf,fill="lightgrey") + 
  geom_line() + 
  scale_alpha_discrete(breaks=c(F, T),
                       range=c(0,0.5)) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black")) + 
  labs(x="Generations\npost-bottleneck (x1000)",
       alpha="Term\nsignificant?",
       y="Correlation") + 
  facet_wrap(~Ne,nrow=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(49000,59000),expand=F,ylim=c(-0.07,0.75)) + 
  scale_x_continuous(breaks=1e4*c(5,5.2,5.4,5.6,5.8),
                     labels=c("0","2","4","6","8"))

png("pi_rho_decay_varying_Ne_nosel.png",res=300,width=10,height=6,units='in')
p1 + p2 + plot_layout(ncol=1,axes="collect",guides="collect")
dev.off()



# Plot it a different way!
d_ne <- read.csv("results_varying_bottleneck.txt")
colnames(d_ne) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","Ne")
d_ne <- d_ne %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         Ne=factor(Ne,levels=c(5000,2500,1000,500,250,100),
                   labels=c("0 %",
                            "50 %",
                            "80 %",
                            "90 %",
                            "95 %",
                            "98 %")))

d_s <- read.csv("results_varying_s.txt")
colnames(d_s) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","rep","S")
reps <- unique(d_s$rep)
d_s <- d_s %>%
  filter(rep %in% sample(reps,100,replace=F)) %>%
  group_by(cycle,S) %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         S=factor(S,levels=c(0.001,0.002,0.01,0.02),
                  labels = c(expression(N[e]*s == 5),
                             expression(N[e]*s == 10),
                             expression(N[e]*s == 50),
                             expression(N[e]*s == 100))))

p1 <- d_s %>%
  group_by(cycle,S) %>%
  dplyr::summarise(Pi_Rho_Cor=cor.test(log10(Pi),log10(Rho))$estimate,
                   Pi_Rho_Cor_Low=cor.test(log10(Pi),log10(Rho))$conf.int[1],
                   Pi_Rho_Cor_High=cor.test(log10(Pi),log10(Rho))$conf.int[2]) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_ribbon(aes(ymin=Pi_Rho_Cor_Low,
                  ymax=Pi_Rho_Cor_High),
              fill="lightgrey",colour=NA) + 
  geom_line(colour="black",size=1) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black"),
        plot.subtitle=element_text(hjust=0.5,vjust=0)) + 
  labs(x="Generations post-bottleneck (x1000)",
       y="Correlation",
       subtitle="Varying pre-bottleneck selection\n(Nₑ reduction = 90 %)") + 
  facet_wrap(~S,ncol=1,labeller = label_parsed) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(47500,58500),expand=F,ylim=c(-0.07,0.63)) + 
  scale_x_continuous(breaks=1e4*c(4.8,5,5.2,5.4,5.6,5.8),
                     labels=c("-2","0","2","4","6","8"))

p2 <- d_ne %>%
  filter(Ne %ni% c("50 %","0 %")) %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Cor=cor.test(log10(Pi),log10(Rho))$estimate,
                   Pi_Rho_Cor_Low=cor.test(log10(Pi),log10(Rho))$conf.int[1],
                   Pi_Rho_Cor_High=cor.test(log10(Pi),log10(Rho))$conf.int[2]) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_ribbon(aes(ymin=Pi_Rho_Cor_Low,
                  ymax=Pi_Rho_Cor_High),
              fill="lightgrey",colour=NA) + 
  geom_line(colour="black",size=1) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black"),
        plot.subtitle=element_text(hjust=0.5,vjust=0)) + 
  labs(x="Generations post-bottleneck (x1000)",
       y="Correlation",
       subtitle = paste0(
         "Varying bottleneck intensity\n",
         "(pre-bottleneck Nₑs = 50)"
       )
       ) + 
  facet_wrap(~Ne,ncol=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(47500,58500),expand=F,ylim=c(-0.07,0.63)) + 
  scale_x_continuous(breaks=1e4*c(4.8,5,5.2,5.4,5.6,5.8),
                     labels=c("-2","0","2","4","6","8"))

png("sim_results_compiled.png",res=300,width=6,height=6,units='in')
p1 + plot_spacer() + p2 + plot_layout(nrow=1,widths=c(4,0.25,4),
                                      axes="collect")
dev.off()






# Figure S7

d_ne <- read.csv("results_varying_bottleneck.txt")
colnames(d_ne) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","Ne")
d_ne <- d_ne %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         Ne=factor(Ne,levels=c(5000,2500,1000,500,250,100),
                   labels=c("0 %",
                            "50 %",
                            "80 %",
                            "90 %",
                            "95 %",
                            "98 %")))

d_ne_s <- read.csv("results_varying_bottleneck_nosel.txt")
colnames(d_ne_s) <- c("cycle","rho1e-8","rho1e-7","rho1e-6","rho1e-5","Ne")
d_ne_s <- d_ne_s %>%
  tidyr::pivot_longer(cols=starts_with("rho"),names_to="Rho",values_to="Pi") %>%
  mutate(Rho=as.numeric(substr(Rho,4,7)),
         Ne=factor(Ne,levels=c(5000,2500,1000,500,250,100),
                   labels=c("0 %",
                            "50 %",
                            "80 %",
                            "90 %",
                            "95 %",
                            "98 %")))

p1 <- d_ne %>%
  filter(Ne %ni% c("0 %","50 %")) %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Cor=cor.test(log10(Pi),log10(Rho))$estimate,
                   Pi_Rho_Cor_Low=cor.test(log10(Pi),log10(Rho))$conf.int[1],
                   Pi_Rho_Cor_High=cor.test(log10(Pi),log10(Rho))$conf.int[2]) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_ribbon(aes(ymin=Pi_Rho_Cor_Low,
                  ymax=Pi_Rho_Cor_High),
              fill="lightgrey",colour=NA) + 
  geom_line(colour="black",size=1) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black"),
        plot.subtitle=element_text(hjust=0.5,vjust=0)) + 
  labs(x="Generations post-bottleneck (x1000)",
       y="Correlation",
       subtitle = "Selection continues\npost-bottleneck") + 
  facet_wrap(~Ne,ncol=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(47500,58500),expand=F,ylim=c(-0.07,0.63)) + 
  scale_x_continuous(breaks=1e4*c(4.8,5,5.2,5.4,5.6,5.8),
                     labels=c("-2","0","2","4","6","8"))

p2 <- d_ne_s %>%
  filter(Ne %ni% c("0 %","50 %")) %>%
  group_by(cycle,Ne) %>%
  dplyr::summarise(Pi_Rho_Cor=cor.test(log10(Pi),log10(Rho))$estimate,
                   Pi_Rho_Cor_Low=cor.test(log10(Pi),log10(Rho))$conf.int[1],
                   Pi_Rho_Cor_High=cor.test(log10(Pi),log10(Rho))$conf.int[2]) %>%
  ggplot(aes(x=cycle,y=Pi_Rho_Cor)) + 
  geom_ribbon(aes(ymin=Pi_Rho_Cor_Low,
                  ymax=Pi_Rho_Cor_High),
              fill="lightgrey",colour=NA) + 
  geom_line(colour="black",size=1) +
  theme_bw() + 
  theme(panel.grid=element_blank(),
        axis.ticks=element_blank(),
        legend.key=element_rect(colour="black"),
        plot.subtitle=element_text(hjust=0.5,vjust=0)) + 
  labs(x="Generations post-bottleneck (x1000)",
       y="Correlation",
       subtitle = "Selection ends\npost-bottleneck") + 
  facet_wrap(~Ne,ncol=1) + 
  geom_vline(xintercept=5e4,linetype="dashed") + 
  geom_hline(yintercept=0,linetype="dashed") +
  coord_cartesian(xlim=c(47500,58500),expand=F,ylim=c(-0.07,0.63)) + 
  scale_x_continuous(breaks=1e4*c(4.8,5,5.2,5.4,5.6,5.8),
                     labels=c("-2","0","2","4","6","8"))

png("sim_results_selection_ends.png",res=300,width=5.5,height=7,units='in')
p1 + plot_spacer() + p2 + plot_layout(nrow=1,widths=c(4,0.25,4),
                                      axes="collect")
dev.off()
