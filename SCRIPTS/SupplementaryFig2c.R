library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(rcartocolor)
library(ggrepel)
setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/Viability-naive")
viability <- read.delim('SVK9-JDB2-viab.txt')
viability$Condition <- factor(viability$Condition,ordered=TRUE,levels=c('DMSO','BAFi'))
viability$Experiment <- as.factor(viability$Experiment)
#DM$Day <- factor(DM$Day, ordered=TRUE,levels=c('0','1','2','3','4','5'))
viability$Total <- as.numeric(viability$Total)
viability$Live <- as.numeric(viability$Live)
viability$pLive <- as.numeric(viability$pLive)
viability$Live.well <- as.numeric(viability$Live.well)
viability$dViab <- as.numeric(viability$dViab)

Viability <- ggplot(viability,aes(Day,pLive))+
  scale_color_carto_d(palette='Vivid')+
  geom_smooth(method=loess, aes(color=Condition), se=FALSE, level=0.95,fill='lightgrey')+
  geom_point(aes(color=Condition, shape=Experiment), size=2,alpha=1)+
  labs(x='Day',y= 'Viability (%)')+
  scale_y_continuous(limits=c(0,100))+
  scale_x_continuous(breaks=c(0,3,6,9,12))+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        panel.background=element_rect(fill='white'),
        axis.text.x=element_text(size=14))
Viability
#ggsave('svk9-jdb2-viabilityNL.pdf', Viability, device='pdf',height=10,width=15,units='cm')
