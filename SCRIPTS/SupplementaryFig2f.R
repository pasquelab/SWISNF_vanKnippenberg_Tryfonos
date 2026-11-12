setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/MS-N-NTE")

library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(rcartocolor)
library(ggrepel)
library(patchwork)
library(pastecs)
library(chisq.posthoc.test)
library(olsrr)
library(moments)

MS <- read.delim('nTE-N2B27_all_MScorrect.txt')
MS

MS$Cellline <- factor(MS$Cellline,levels=c('SigmaWT','H9'))
MS$Culture <- factor(MS$Culture,levels=c('PXGL','N2B27','nTE'))
MS$Condition <- factor(MS$Condition,levels=c('WT','DMSO','BAFi'))
MS$Experiment <- as.factor(MS$Experiment)
MS$Only_live <- factor(MS$Only_live,levels=c('FALSE','TRUE'))

PN <- subset.data.frame(MS, Culture != 'nTE')
PN

##### N2B27 PXGL ####
ggplot(PN,aes(Condition,ENPEP, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live,shape=Cellline))+
  geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='ENPEP+ cells (%)', shape='Cell line')+
  scale_y_continuous(limits=c(0,10), breaks=seq(from=0,to=10,by=2))+
  facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

NE <- ggplot(PN,aes(Condition,ENPEP, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live,shape=Cellline))+
  geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='ENPEP+ cells (%)', shape='Cell line')+
  scale_y_continuous(limits=c(0,10), breaks=seq(from=0,to=10,by=2))+
  facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))
NE
#ggsave('NP-ENPEP.pdf', NE , device='pdf',height=10,width=25,units='cm')

NTR <- ggplot(PN,aes(Condition,TROP2, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live,shape=Cellline))+
  geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='TROP2+ cells (%)', shape='Cell line')+
  scale_y_continuous(limits=c(0,10), breaks=seq(from=0,to=10,by=2))+
  facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

NTR
#ggsave('NP-TROP2.pdf', NTR , device='pdf',height=10,width=25,units='cm')


NTP <- ggplot(PN,aes(Condition,TROP2.ENPEP, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live,shape=Cellline))+
  geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='TROP2/ENPEP+ cells (%)', shape='Cell line')+
  scale_y_continuous(limits=c(0,10), breaks=seq(from=0,to=10,by=2))+
  facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

NTP
#ggsave('NP-TROP2ENPEP.pdf', NTP , device='pdf',height=10,width=25,units='cm')
NPplot <- NTR+NE+NTP
NPplot

#ggsave('NP-FC.pdf', NPplot , device='pdf',height=10,width=50,units='cm')

write.table(PN, file='SupplementaryFig2f.txt', sep = '\t',quote = FALSE)
