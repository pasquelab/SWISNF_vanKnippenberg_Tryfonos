setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/EBfigs/Thesis/Figure_5/R_lineages")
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

data1 <- read.delim("positive_clean.txt", header = TRUE, sep = "\t", dec = "." )
data1$Condition <- factor(data1$Condition, ordered = TRUE, levels = c('DMSO', 'ACBI1', 'ACBI2 5nM'))
data1$Day <- factor(data1$Day, ordered = TRUE, levels = c('3', '5'))
data1$Sample <- factor(data1$Sample, ordered = TRUE, levels = c('1', '2', '3'))

p1 <- data1 %>%
  filter(Day == 3) %>%
  ggplot(aes(x = Condition, y = Positive_cells, fill = Condition)) +
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  #scale_color_carto_d(palette='vivid')+
  labs(x=NULL,y='GATA2 Positive Cells (%)')+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

p2 <- data1 %>%
  filter(Day == 5) %>%
  ggplot(aes(x = Condition, y = Positive_cells, fill = Condition)) +
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  scale_color_carto_d(palette='Vivid')+
  labs(x=NULL,y='SOX2 Positive Cells (%)')+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

grid.arrange(p1, p2, ncol = 2)
