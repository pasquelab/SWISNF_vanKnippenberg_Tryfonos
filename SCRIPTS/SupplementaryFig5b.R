#####Percentage ####
library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(rcartocolor)
library(ggrepel)
library(patchwork)
library(pastecs)
library(chisq.posthoc.test)
library(Compositional)
library(dplyr)
setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/Embryo")
#### Quality ####

Qual <- read.delim('EmbryoQuality.txt')
Qual$Condition <- factor(Qual$Condition,ordered=TRUE,levels=c('DMSO','BAFi'))
Qual$Quality <- factor(Qual$Quality,ordered=TRUE,levels=c('Excellent (AA)','Good (AB, BA, BB)','Poor (BC, CB, CC)','Compacted','Arrested'))

ggplot(Qual,aes(Condition,Count))+
  geom_bar(stat ='identity',color='#000000', aes(fill=Quality), position = 'fill')+
  scale_fill_carto_d(palette='Pastel')+
  #geom_point()+
  #geom_text(aes(label = after_stat(y)), stat = "summary", fun = "mean", vjust = -5)+
  labs(x=NULL,y='Percentage of embryos(%)')+
  #scale_y_continuous(limits=c(0,100), breaks=seq(from=0,to=100,by=20))+
  #facet_grid(~Quality,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))


