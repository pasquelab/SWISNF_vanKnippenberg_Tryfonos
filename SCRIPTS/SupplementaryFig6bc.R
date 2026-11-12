setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/MT2_embryo")
library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(rcartocolor)
library(ggrepel)
library(patchwork)
library(dplyr)
library(tidyr)
library(reshape2)
library(factoextra)
library(olsrr)

#### SMARCA Intensity Normalisation ####
SINT <- read.delim('MT_embryoSMARCA.txt')
SINT$cSMARCA2 <- SINT$SMARCA2/SINT$Hoechst
SINT$cSMARCA4<- SINT$SMARCA4/SINT$Hoechst

head(SINT)

SINT$Index <- factor(SINT$Index)
SINT$Embryo <- as.factor(SINT$Embryo)
SINT$Treatment <- factor(SINT$Treatment, levels=c('DMSO','ACBI1'))
SINT$EmbryoIndex <- SINT$Index

##### SMARCA Normalised Intensity #####

NSINT <- data.frame(SMARCA = c('SMARCA2','SMARCA4'))
head(NSINT)

for (i in unique(SINT$Index)){
  print(i)
  a <- mean(subset(SINT, Index == i)$cSMARCA2)
  b <- mean(subset(SINT, Index == i)$cSMARCA4)
  j <- c(a,b)
  
  NSINT[ , ncol(NSINT) + 1] <- j                
  colnames(NSINT)[ncol(NSINT)] <- paste0(i)
  
  print(head(NSINT))
  print('_______________________________________')
  
}
row.names(NSINT) <- NSINT$SMARCA
NSINT <- NSINT[-1]
NSINT <-t(NSINT)
NSINT <- as.data.frame(NSINT)
NSINT$Embryo <- row.names(NSINT)
NSINT$Treatment <- c('DMSO','ACBI1','DMSO','ACBI1')
NSINT

avg_DMSOS4 <- mean(NSINT$SMARCA4[NSINT$Treatment == "DMSO"])
avg_DMSOS2 <- mean(NSINT$SMARCA2[NSINT$Treatment == "DMSO"])
#avg_ACBI1S4 <- mean(NSINT$SMARCA4[NSINT$Treatment == "ACBI1"])
#avg_ACBI1S2 <- mean(NSINT$SMARCA2[NSINT$Treatment == "ACBI1"])

NSINT$corS2 <- 100*(NSINT$SMARCA2-avg_DMSOS2)/avg_DMSOS2
NSINT$corS4 <- 100*(NSINT$SMARCA4-avg_DMSOS4)/avg_DMSOS4
NSINT$LogS2 <- log(NSINT$SMARCA2/avg_DMSOS2)
NSINT$LogS4 <- log(NSINT$SMARCA4/avg_DMSOS4)
NSINT

NSINT$Treatment <- factor(NSINT$Treatment, levels = c('DMSO','ACBI1'))

##### SMARCA Final plots #####
NSINT
S <- melt(NSINT[c(1,2,3,4)], id.vars = c("Embryo",'Treatment'), 
                           variable.name = "SMARCA", 
                           value.name = "Intensity")
S

C <- melt(NSINT[c(5,6,3,4)], id.vars = c("Embryo",'Treatment'), 
          variable.name = "cSMARCA", 
          value.name = "cIntensity")
C

L <- melt(NSINT[c(7,8,3,4)], id.vars = c("Embryo",'Treatment'), 
          variable.name = "lSMARCA", 
          value.name = "lIntensity")
L

S$cSMARCA <- C$cSMARCA
S$cIntensity <- C$cIntensity
S$lSMARCA <- L$lSMARCA
S$lIntensity <- L$lIntensity
S

ggplot(S, aes(x =Treatment, y = Intensity, fill = Treatment)) +
  stat_summary(fun.data=mean_sdl, geom="bar")+
  geom_point()+
  geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Average Intensity per embryo')+
  #scale_y_continuous(limits=c(0,1.5))+
  facet_grid(~SMARCA, scales='free_y')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.5),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.1,linetype='dashed'), 
        panel.background=element_rect(fill='white'))

ggplot(subset(S, Treatment =='ACBI1'), aes(x =SMARCA, y = cIntensity, fill = Treatment)) +
  stat_summary(fun.data=mean_sdl, geom="bar")+
  geom_point()+
  geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Difference ACBI1 vs DMSO (%)')+
  scale_y_continuous(limits=c(-100,0))+
  #facet_grid(~Day, scales='free_y')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.5),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.1,linetype='dashed'), 
        panel.background=element_rect(fill='white'))

#### SMARCA raw ####
SRINT <- data.frame(Marker = c('SMARCA2','SMARCA4'))
head(SRINT)

for (i in unique(SINT$Index)){
  print(i)
  a <- mean(subset(SINT, Index == i)$SMARCA2)
  b <- mean(subset(SINT, Index == i)$SMARCA4)
  j <- c(a,b)
  
  SRINT[ , ncol(SRINT) + 1] <- j                
  colnames(SRINT)[ncol(SRINT)] <- paste0(i)
  
  print(head(SRINT))
  print('_______________________________________')
  
}
row.names(SRINT) <- SRINT$Marker
SRINT
SRINT <- SRINT[-1]
SRINT <-t(SRINT)
SRINT <- as.data.frame(SRINT)
SRINT$Embryo <- row.names(SRINT)
SRINT
SRINT$Treatment <- c('DMSO','ACBI1','DMSO','ACBI1')
SRINT

avg_DMSO2 <- mean(SRINT$SMARCA2[SRINT$Treatment == "DMSO"])
avg_DMSO4 <- mean(SRINT$SMARCA4[SRINT$Treatment == "DMSO"])


SRINT$cor2 <- 100*(SRINT$SMARCA2-avg_DMSO2)/avg_DMSO2
SRINT$cor4 <- 100*(SRINT$SMARCA4-avg_DMSO4)/avg_DMSO4

SRINT$Log2 <- log(SRINT$SMARCA2/avg_DMSO2)
SRINT$Log4 <- log(SRINT$SMARCA4/avg_DMSO4)

SRINT

SRINT$Treatment <- factor(SRINT$Treatment, levels = c('DMSO','ACBI1'))

SRINT1 <- melt(SRINT[c(1,2,3,4)], id.vars = c("Embryo",'Treatment'), 
              variable.name = "Marker", 
              value.name = "Intensity")
SRINT1

SRINT2 <- melt(SRINT[c(3,4,5,6)], id.vars = c("Embryo",'Treatment'), 
              variable.name = "cMarker", 
              value.name = "cIntensity")
SRINT2

SRINT3 <- melt(SRINT[c(3,4,7,8)], id.vars = c("Embryo",'Treatment'), 
              variable.name = "lMarker", 
              value.name = "lIntensity")
SRINT3

SRINT1$cMarker <- SRINT2$cMarker
SRINT1$cIntensity <- SRINT2$cIntensity
SRINT1$lMarker <- SRINT3$lMarker
SRINT1$lIntensity <- SRINT3$lIntensity
SRINT1

ggplot(SRINT1, aes(x =Treatment, y = Intensity, fill = Treatment)) +
  stat_summary(fun.data=mean_sdl, geom="bar")+
  geom_point()+
  geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Average Intensity per embryo')+
  #scale_y_continuous(limits=c(0,1.5))+
  facet_grid(~Marker, scales='free_y')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.5),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.1,linetype='dashed'), 
        panel.background=element_rect(fill='white'))

write.table(SRINT1, file='SupplementaryFig6b_raw.txt', quote = FALSE, sep = '\t', row.names = FALSE)
write.table(S, file='SupplementaryFig6bc_Hoechst.txt', quote = FALSE, sep = '\t', row.names = FALSE)
