setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/D2-3Blastoids")
library(readxl)
library(writexl)
library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(rcartocolor)
library(ggrepel)
library(patchwork)
library(gridExtra)
library(chisq.posthoc.test)
library(Compositional)

data1 <- read.delim("Day2-3Blastoids.txt", header = TRUE, sep = "\t")
data1
data1$Condition <- factor(data1$Condition, ordered = TRUE, levels = c('DMSO', 'ACBI1'))
data1$Day <- factor(data1$Day, ordered = TRUE, levels = c('Day 2', 'Day 3'))
data1$Experiment <- factor(data1$Experiment, ordered = TRUE, levels = c('1', '2'))


ggplot(data1,aes(x = Condition, y = pTE, fill = Condition))+
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  #scale_color_carto_d(palette = 'Vivid')+
  labs(x=NULL,y='Trophectoderm (%)')+
  facet_wrap(~ Day, 
             #scales = "free_y"
             ) +
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
      axis.text=element_text(color='black',size=12),
      axis.text.x=element_text(angle=45, hjust=1,size=14),
      axis.title.y=element_text(color='black',size=14),
      axis.line=element_line(color='black'),
      axis.ticks = element_line(color='black'),
      #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
      panel.background=element_rect(fill='white'))
