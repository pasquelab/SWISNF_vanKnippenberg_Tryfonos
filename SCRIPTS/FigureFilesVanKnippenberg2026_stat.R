setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/RevisionFigures/FigureFiles")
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
library(reshape2)
library(readxl)
library(writexl)
library(ggsignif)
library(olsrr)
library(ggsignif)
library(broom)
library(moments)
library(tidyverse)
library(tidyr)
library(gridExtra)
library(factoextra)
library(hrbrthemes)
library(geomtextpath)

####Fig. 2c ####
#####plot#####
F2c <- read.delim('Fig2c.txt')
head(F2c)

F2c$Experiment <- as.factor(F2c$Experiment)
F2c$Condition <- factor(F2c$Condition,ordered=TRUE,levels=c('SMARCA2','SMARCA4'))

ggplot(F2c,aes(Condition,Reduction))+
  geom_boxplot(outliers = FALSE)+
  geom_quasirandom(aes(colour=Experiment),size=3,width=0.3)+
  #scale_color_manual(values = c('#59b4df','#e5a026','#d36228'))+
  labs(x=NULL,y='Change in Intensity/DAPI (%) ACBI1 vs DMSO')+
  scale_y_continuous(limits=c(-100,0), breaks=seq(from=-100,to=0,by=20))+
  #facet_grid(~Marker, scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
n <- c('SMARCA4','SMARCA2')
for (i in n){
  print(i)
  print(shapiro.test(subset(F2c, Condition == i)$Reduction))
  print('--------------------------------------------------------')
}
for (i in n){
  print('------------------------------------------------------------------------------------------')
  print('')
  print(i)
  print('')
  t <- t.test(subset(F2c, Condition == i)$Reduction, alternative = 'less', mu = 0)
  print(t)
  print(t$p.value)
  print(p.adjust(t$p.value,method = 'bonferroni', n=2))
  print(stat.desc(subset(F2c, Condition == i)$Reduction))
  print('------------------------------------------------------------------------------------------')
  print('')
}

####---------------------------------------------------------------------####
####Fig. 2e ####
#####plot#####
F2e <- read.delim('Fig2e_mean.txt')
F2e$Condition <- factor(F2e$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F2e$Experiment <- as.factor(F2e$Experiment)
F2e$Mean.Size <- as.numeric(F2e$Mean.Size)

ggplot(F2e,aes(Day,Mean.Size))+
  scale_color_carto_d(palette='Vivid')+
  geom_smooth(aes(color=Condition), se=FALSE, level=0.95,fill='lightgrey')+
  geom_jitter(aes(color=Condition, shape=Experiment),width=0.2, size=2,alpha=1)+
  labs(x='Day',y= 'Diameter (μm)')+
  scale_y_continuous(limits=c(0,400))+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        panel.background=element_rect(fill='white'),
        axis.text.x=element_text(size=14))

#####stat#####
######Log-mean######
F2eL <- read.delim('Fig2e_logtrans.txt')
F2eL$Condition <- factor(F2eL$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F2eL$Experiment <- as.factor(F2eL$Experiment)
F2eL$Size <- as.numeric(F2eL$LMS)

ggplot(F2eL,aes(Day,Size))+
  scale_color_carto_d(palette='Vivid')+
  geom_smooth(method='lm',aes(color=Condition), se=FALSE, level=0.95,fill='lightgrey')+
  geom_jitter(aes(color=Condition, shape=Experiment),width=0.2, size=2,alpha=1)+
  labs(x='Day',y= 'LOG(Diameter (um))')+
  scale_y_continuous(limits=c(0,3))+
  scale_x_continuous(n.breaks=5)+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        panel.background=element_rect(fill='white'),
        axis.text.x=element_text(size=14))

lm <- lm(Size~Day+Condition + Day*Condition, data=F2eL)
summary(lm)
summary(lm)$coefficients[, "Pr(>|t|)"]
f <- summary(lm)$fstatistic
pf(f[1], f[2], f[3], lower.tail = FALSE)

###### Wilcoxon-test per day######
F2ed <- split(F2e,F2e$Day)
F2ew <- lapply(F2ed, function(x) wilcox.test(Mean.Size~Condition, data=x, conf.int=TRUE, conf.level=0.95))
n <- 1:6
for (i in n){
  print('Day:')
  print(i-1)
  print(F2ew[[i]])
  print(F2ew[[i]]$p.value)
  print(p.adjust(F2ew[[i]]$p.value, method = 'bonferroni',n = 6))
}


lapply(F2ed,stat.desc)

for (i in 0:5){
  print(stat.desc(subset(F2e,Condition=='DMSO'& Day ==i)))
  print(stat.desc(subset(F2e,Condition=='ACBI1'& Day ==i)))
}

####---------------------------------------------------------------------####
####Fig. 2h ####
#####plot#####
F2h <- read.delim('Fig2h.txt')
F2h$Condition <- factor(F2h$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F2h$Experiment <- as.factor(F2h$Experiment)
ggplot(F2h,aes(Condition,Size))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.75,alpha=1)+
  geom_quasirandom(aes(color=Experiment,shape=Cell.line),size=3)+
  geom_signif(comparisons=list(c("DMSO","ACBI1")), annotation='N.S.',size = 1,y_position=(300))+
  scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Cell number', shape='Cell line', color='Experiment')+
  scale_y_continuous(limits=c(0,400))+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.7),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))

#####stat#####
cACBI1 <- subset(F2h,Condition == 'ACBI1')
cDMSO <- subset(F2h,Condition == 'DMSO')
#Do groups have equal variance?
var.test(Size~Condition,data=F2h)
var.test(cDMSO$Size,cACBI1$Size)

#Are residuals normal? (residual = difference from mean)
#Residuals are calculated by lm()
fit <- lm(Size~Condition,data=F2h)
summary(fit)

#Make a QQ plot to check if they are normal
ggplot(F2h, aes(Size))+
  geom_histogram(bins = 3)+
  facet_wrap(~Condition)

ols_plot_resid_qq(fit)
ols_test_normality(fit)
shapiro.test(resid(fit))

shapiro.test(cACBI1$Size)
shapiro.test(cDMSO$Size)

C <- split(F2h, F2h$Condition)
lapply(C,function(x) shapiro.test(x$Size)$p.value)

t.test(Size~Condition,data=F2h, var.equal = TRUE)

summary(cACBI1)
summary(cDMSO)

stat.desc(cACBI1)
stat.desc(cDMSO)
####---------------------------------------------------------------------####
####Fig. 2i ####
#####plot#####
F2i <- read.delim('Fig2i.txt')
F2i$Condition <- factor(F2i$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F2i$Experiment <- as.factor(F2i$Experiment)

TE <- ggplot(F2i,aes(Condition,TE))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.75, alpha=1)+
  geom_quasirandom(aes(color=Experiment,shape=Cell.line),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=102, label='*', size=0.6, label.size=5)+
  scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Trophectoderm (%)', shape='Cell Line', color='Experiment')+
  scale_y_continuous(limits=c(0,105))+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.7),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))
TE

EPI <- ggplot(F2i,aes(Condition,EPI))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.75, alpha=1)+
  geom_quasirandom(aes(color=Experiment,shape=Cell.line),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=95, label='*', size=0.6, label.size=5)+
  scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Epiblast (%)', shape='Cell Line', color='Experiment')+
  scale_y_continuous(limits=c(0,100))+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.7),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))

EPI

PE <- ggplot(F2i,aes(Condition,PE))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.75, alpha=1)+
  geom_quasirandom(aes(color=Experiment,shape=Cell.line),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=3, label='*', size=0.6, label.size=5)+
  scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Hypoblast (%)', shape='Cell Line', color='Experiment')+
  scale_y_continuous(limits=c(0,10))+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.7),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))

PE

ggarrange(TE,EPI,PE,common.legend=TRUE,nrow=1, legend='right',font.label=list(size=14,color='black'))

TE + EPI + PE+ plot_layout(guide="collect")
#####stat#####
######statistics on composition######
ACBI1 <- subset(F2i, Condition=='ACBI1')
DMSO <- subset(F2i, Condition =='DMSO')


DMSOm <- DMSO[,4:6]
DMSOm <- DMSOm/100
DMSOm <- as.matrix(DMSOm)

ACBI1m <- ACBI1[,4:6]
ACBI1m <- ACBI1m/100
ACBI1m
ACBI1m <- as.matrix(ACBI1m)

t <- ait.test(DMSOm,ACBI1m,alpha=0.05, type=3)

stat.desc(ACBI1m)
stat.desc(DMSOm)

###### Stats on per lineage ######

CM <- read.delim('Fig2i_matrix.txt')
CM

table <- matrix(c(13358,7044,21,22542,3367,99),ncol=2)
table

table2 <- matrix(c(13358,22542,7044,3367,21,99),nrow=2)
table2

CMs <-chisq.test(table)
CMs$p.value

TE <- table2[,1]
EPI <- table2[,2]
PE <- table2[,3]

TEc <- table2[,2]+table2[,3]
EPIc <- table2[,1]+table2[,3]
PEc <- table2[,1]+table2[,2]

TE
EPI
PE
TEc
EPIc
PEc

TEtable <- rbind(TE,TEc)
EPItable <- rbind(EPI,EPIc)
PEtable <- rbind(PE,PEc)

TEtable
EPItable
PEtable

LineageTable <-list(TEtable,EPItable,PEtable)
FET <- lapply(LineageTable, function(x) fisher.test(x))

FET

pw <- c(FET[[1]][['p.value']],FET[[2]][['p.value']],FET[[3]][['p.value']])
p.adjust(pw, method='bonferroni')

pw2 <- c(0.00000000000000022, 0.00000000000000022, FET[[3]][['p.value']])
p.adjust(pw2, method='bonferroni')
3.257329e-03*100

####---------------------------------------------------------------------####
####Fig. 3c ####
#####plot#####
F3c <- read.delim('Fig3c.txt')
F3c$Condition <- factor(F3c$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F3c$Embryo <- as.factor(F3c$Embryo)
F3c$Lineage <- factor(F3c$Lineage,ordered=TRUE,levels=c('SMARCA4','SMARCA2'))

SMARCA4i <- subset(F3c,subset = Lineage == 'SMARCA4')
SMARCA2i <- subset(F3c,subset = Lineage == 'SMARCA2')


ggplot(SMARCA4i,aes(Condition,Intensity.Hoechst))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.3, alpha=1)+
  geom_quasirandom(aes(color=Embryo),size=1,width=0.3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=8, label='*', size=0.1, label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='SMARCA4 intensity/Hoechst', color='Embryo')+
  #scale_y_continuous(limits=c(0,8), breaks=seq(from=0,to=8,by=2))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(SMARCA2i,aes(Condition,Intensity.Hoechst))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.3, alpha=1)+
  geom_quasirandom(aes(color=Embryo),size=1,width=0.3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=25, label='ns', size=0.1, label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='SMARCA2 intensity/Hoechst', color='Embryo')+
  #scale_y_continuous(limits=c(0,8), breaks=seq(from=0,to=8,by=2))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
median(subset(SMARCA2i,subset = Condition =='DMSO')$Intensity.Hoechst)
median(subset(SMARCA2i,subset = Condition =='ACBI1')$Intensity.Hoechst)
median(subset(SMARCA4i,subset = Condition =='DMSO')$Intensity.Hoechst)
median(subset(SMARCA4i,subset = Condition =='ACBI1')$Intensity.Hoechst)

stat.desc(subset(SMARCA2i,subset = Condition =='DMSO')$Intensity.Hoechst)
stat.desc(subset(SMARCA2i,subset = Condition =='ACBI1')$Intensity.Hoechst)
stat.desc(subset(SMARCA4i,subset = Condition =='DMSO')$Intensity.Hoechst)
stat.desc(subset(SMARCA4i,subset = Condition =='ACBI1')$Intensity.Hoechst)

IQR(subset(SMARCA2i,subset = Condition =='DMSO')$Intensity.Hoechst)
IQR(subset(SMARCA2i,subset = Condition =='ACBI1')$Intensity.Hoechst)
IQR(subset(SMARCA4i,subset = Condition =='DMSO')$Intensity.Hoechst)
IQR(subset(SMARCA4i,subset = Condition =='ACBI1')$Intensity.Hoechst)

wilcox.test(Intensity.Hoechst~Condition, data=SMARCA2i)
wilcox.test(Intensity.Hoechst~Condition, data=SMARCA4i)

wilcox.test(Intensity.Hoechst~Condition, data=SMARCA2i)$p.value
wilcox.test(Intensity.Hoechst~Condition, data=SMARCA4i)$p.value

p.adjust(c(wilcox.test(Intensity.Hoechst~Condition, data=SMARCA2i)$p.value,wilcox.test(Intensity.Hoechst~Condition, data=SMARCA4i)$p.value), method = 'bonferroni')
####---------------------------------------------------------------------####
####Fig. 3d ####
#####plot#####
F3d <- read.delim('Fig3d.txt')
F3d$Condition <- factor(F3d$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F3d$Embryo <- as.factor(F3d$Embryo)


ggplot(F3d,aes(Condition,Size))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.5, alpha=1)+
  geom_quasirandom(aes(color=Embryo),size=3,width=0.2)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=210, label='*', size=0.1, label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Diameter (µm)', color='Embryo')+
  scale_y_continuous(limits=c(0,210), breaks=seq(from=0,to=200,by=50))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.5),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))

#####stat#####
cACBI1 <- subset(F3d,Condition == 'ACBI1')
cDMSO <- subset(F3d,Condition == 'DMSO')
#Do groups have equal variance?
var.test(Size~Condition,data=F3d)
var.test(cDMSO$Size,cACBI1$Size)

#Are residuals normal? (residual = difference from mean)
#Residuals are calculated by lm()
fit <- lm(Size~Condition,data=F3d)
summary(fit)

#Make a QQ plot to check if they are normal
ggplot(F3d, aes(Size))+
  geom_histogram(bins = 3)+
  facet_wrap(~Condition)

ols_plot_resid_qq(fit)
ols_test_normality(fit)
shapiro.test(resid(fit))

shapiro.test(cACBI1$Size)
shapiro.test(cDMSO$Size)

t.test(Size~Condition,data=F3d, var.equal = TRUE)

summary(cACBI1$Size)
summary(cDMSO$Size)

stat.desc(cACBI1)
stat.desc(cDMSO)

####---------------------------------------------------------------------####
####Fig. 3e ####
#####plot#####
F3e <- read.delim('Fig3e.txt')
F3e$Condition <- factor(F3e$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F3e$Embryo <- as.factor(F3e$Embryo)

ggplot(F3e,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=160, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Total Cell Number', color='Embryo')+
  scale_y_continuous(limits=c(0,200), breaks=seq(from=0,to=200,by=50))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
cACBI1 <- subset(F3e,Condition == 'ACBI1')
cDMSO <- subset(F3e,Condition == 'DMSO')
#Do groups have equal variance?
var.test(Number~Condition,data=F3e)
var.test(cDMSO$Number,cACBI1$Number)

#Are residuals normal? (residual = difference from mean)
#Residuals are calculated by lm()
fit <- lm(Number~Condition,data=F3e)
summary(fit)

#Make a QQ plot to check if they are normal
ggplot(F3e, aes(Number))+
  geom_histogram(bins = 3)+
  facet_wrap(~Condition)

ols_plot_resid_qq(fit)
ols_test_normality(fit)
shapiro.test(resid(fit))

shapiro.test(cACBI1$Number)
shapiro.test(cDMSO$Number)

t.test(Number~Condition,data=F3e, var.equal = TRUE)

summary(cACBI1$Number)
summary(cDMSO$Number)

stat.desc(cDMSO$Number)
stat.desc(cACBI1$Number)

####---------------------------------------------------------------------####
####Fig. 3g ####
#####plot#####
F3g <- read.delim('Fig3g.txt')
F3g$Condition <- factor(F3g$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
F3g$Embryo <- as.factor(F3g$Embryo)
F3g$Lineage <- factor(F3g$Lineage,ordered=TRUE,levels=c('TE','ICM'))

pte <- subset(F3g,subset = Lineage == 'TE')
picm  <- subset(F3g,subset = Lineage == 'ICM')

ggplot(pte,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=105, label='ns', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Trophectoderm (%)', color='Embryo')+
  scale_y_continuous(limits=c(0,105), breaks=seq(from=0,to=100,by=20))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(picm,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=60, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Inner Cell Mass (%)')+
  scale_y_continuous(limits=c(0,105), breaks=seq(from=0,to=100,by=20))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))
#####stat#####
n <- list(pte, picm)
for (i in n){
  print(table(i$Lineage))
  print(wilcox.test(Number~Condition,data=i))
  print(summary(subset(i, Condition =='DMSO')$Number))
  print(summary(subset(i, Condition =='ACBI1')$Number))
  print(IQR(subset(i, Condition =='DMSO')$Number))
  print(IQR(subset(i, Condition =='ACBI1')$Number))
}

p.adjust(c(wilcox.test(Number~Condition,data=pte)$p.value,wilcox.test(Number~Condition,data=picm)$p.value), method='bonferroni')

####---------------------------------------------------------------------####
####Fig. 3j ####
#####plot#####
F3j <- read.delim('Fig3j.txt')

F3j$EmbryoIndex <- factor(F3j$EmbryoIndex)
F3j$Treatment <- factor(F3j$Treatment, levels=c('DMSO','ACBI1'))

ggplot(F3j,aes(Treatment,TOTAL))+
  #geom_boxplot()+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  #stat_summary(fun.data=mean_sdl, geom="bar",)+
  geom_quasirandom(aes(colour=EmbryoIndex),size=3)+
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Total Cell Number')+
  scale_y_continuous(limits=c(0,600))+
  #facet_grid(~Day, scales='free_y')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        #panel.grid.major.y=element_line(color='black', size=0.1,linetype='dashed'), 
        panel.background=element_rect(fill='white'))

#####stat#####
cACBI1 <- subset(F3j,Treatment == 'ACBI1')
cDMSO <- subset(F3j,Treatment == 'DMSO')
#Do groups have equal variance?
var.test(TOTAL~Treatment,data=F3j)

#Are residuals normal? (residual = difference from mean)
#Residuals are calculated by lm()
fit <- lm(TOTAL~Treatment,data=F3j)
summary(fit)

#Make a QQ plot to check if they are normal
ggplot(F3j, aes(TOTAL))+
  geom_histogram(bins = 3)+
  facet_wrap(~Treatment)

ols_plot_resid_qq(fit)
ols_test_normality(fit)
shapiro.test(resid(fit))

shapiro.test(cACBI1$TOTAL)
shapiro.test(cDMSO$TOTAL)

t.test(TOTAL~Treatment,data=F3j, var.equal = TRUE)

summary(cACBI1$TOTAL)
summary(cDMSO$TOTAL)
stat.desc(cACBI1$TOTAL)
stat.desc(cDMSO$TOTAL)
####---------------------------------------------------------------------####
####Fig. 3k ####
#####plot#####
F3k <- read.delim('Fig3k.txt')

F3k$EmbryoIndex <- factor(F3k$EmbryoIndex)
F3k$Treatment <- factor(F3k$Treatment, levels=c('DMSO','ACBI1'))
F3k$Lineage <- factor(F3k$Lineage, levels=c('pTE','pEPI','pHYPO'))

ggplot(subset(F3k, subset = Lineage == 'pTE'),aes(Treatment,Percentage))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(colour=EmbryoIndex),size=3)+
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Trophectoderm (%)')+
  scale_y_continuous(limits=c(0,105), breaks=seq(from=0,to=100,by=20))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(subset(F3k, subset = Lineage =='pEPI'),aes(Treatment,Percentage))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(colour=EmbryoIndex),size=3)+
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Epiblast (%)')+
  scale_y_continuous(limits=c(0,10), breaks=seq(from=0,to=10,by=2))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(subset(F3k, subset = Lineage =='pHYPO'),aes(Treatment,Percentage))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(colour=EmbryoIndex),size=3)+
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
  #scale_color_carto_d(palette='Pastel')+
  labs(x=NULL,y='Hypoblast (%)')+
  scale_y_continuous(limits=c(0,10), breaks=seq(from=0,to=10,by=2))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))
#####stat#####
n <- c('pTE','pEPI','pHYPO')
for (i in n){
  print(i)
  print(median(subset(subset(F3k, Lineage ==i),subset = Treatment =='DMSO')$Percentage))
  print(median(subset(subset(F3k, Lineage ==i),subset = Treatment =='ACBI1')$Percentage))
  print(IQR(subset(subset(F3k, Lineage ==i),subset = Treatment =='DMSO')$Percentage))
  print(IQR(subset(subset(F3k, Lineage ==i),subset = Treatment =='ACBI1')$Percentage))
  print(wilcox.test(Percentage~Treatment, data=subset(F3k, Lineage ==i)))
  print('#############################################################################')
}
####---------------------------------------------------------------------####
####Fig. 5h ####
#####plot#####
F5h <- read.delim('Fig5h_panel.txt')
F5h$sample_id <- factor(F5h$sample_id, levels = c('DMSO','ACBI1'))
F5h$gene <- factor(F5h$gene)
ggplot(F5h, aes(x = sample_id, y =slope, fill = sample_id)) +
  #geom_bar(stat = "mean", alpha = 0.8, width = 0.6) +
  geom_violin()+
  geom_line(aes(group = gene), color = "grey50", alpha = 0.4, linewidth = 0.3) +
  geom_point(size = 1.5, alpha = 0.6) +
  scale_fill_carto_d(palette = "Vivid") +
  scale_color_carto_d(palette = "Vivid") +
  labs(
    x     = NA,
    y     = "|Slope| TF Expression vs Motif Accessibility",
    #fill  = "Sample",
    #title = "Absolute slope per gene per sample"
  ) +
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-30,fun = "median") +
  guides(color = "none") +
  theme_classic() +
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))


#####stat#####
F5hs <- read.delim('Fig5h_stat.txt')
summary(F5hs$slope.DMSO)
summary(F5hs$slope.ACBI1)
IQR(F5hs$slope.DMSO,na.rm = TRUE)
IQR(F5hs$slope.ACBI1, na.rm = TRUE)
wilcox.test(F5hs$slope.DMSO, F5hs$slope.ACBI1,paired=TRUE)

####---------------------------------------------------------------------####
####Supplementary Fig. 1d ####
#####plot#####
SF1d <- read.delim('SupplementaryFig1d.txt')
head(SF1d)

SF1d$Embryo <- as.factor(SF1d$Embryo)
SF1d$Lineage <- factor(SF1d$Lineage,ordered=TRUE,levels=c('TE','ICM'))

ggplot(SF1d,aes(Lineage,Intensity))+
  geom_violin(draw_quantiles=c(0.25,0.5,0.75), alpha=1)+
  geom_quasirandom(aes(colour=Embryo),size=1,width=0.3)+
  scale_color_manual(values = c('#59b4df','#e5a026','#d36228'))+
  labs(x=NULL,y='Intensity/Hoechst')+
  scale_y_continuous(limits=c(0,20), breaks=seq(from=0,to=20,by=5))+
  facet_grid(~Marker, scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
S2 <- subset(SF1d, subset = Marker =='SMARCA2')
median(subset(S2,subset = Lineage =='TE')$Intensity)
median(subset(S2,subset = Lineage =='ICM')$Intensity)
IQR(subset(S2,subset = Lineage =='TE')$Intensity)
IQR(subset(S2,subset = Lineage =='ICM')$Intensity)
S4 <- subset(SF1d, subset = Marker =='SMARCA4')
IQR(subset(S4,subset = Lineage =='TE')$Intensity)
IQR(subset(S4,subset = Lineage =='ICM')$Intensity)

wilcox.test(Intensity~Lineage, data=S2)
wilcox.test(Intensity~Lineage, data=S4)

wilcox.test(Intensity~Lineage, data=S2)$p.value
wilcox.test(Intensity~Lineage, data=S4)$p.value

p.adjust(c(wilcox.test(Intensity~Lineage, data=S2)$p.value,wilcox.test(Intensity~Lineage, data=S4)$p.value), method = 'bonferroni')

####---------------------------------------------------------------------####
####Supplementary Fig. 3c ####
#####plot#####
SF3c <- read.delim('SupplementaryFig3c.txt')
SF3c

SF3c$Cellline <- factor(SF3c$Cellline,levels=c('SigmaWT'))
SF3c$Culture <- factor(SF3c$Culture,levels=c('nTE'))
SF3c$Condition <- factor(SF3c$Condition,levels=c('WT','DMSO','ACBI1'))
SF3c$Experiment <- as.factor(SF3c$Experiment)
SF3c$Only_live <- factor(SF3c$Only_live,levels=c('FALSE','TRUE'))

ggplot(SF3c,aes(Condition,ENPEP, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live))+
  #geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  geom_signif(comparisons=list(c("DMSO","ACBI1")), 
              annotation='ns (p = 0.057)',
              y_position=(85))+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='% ENPEP positive cells', shape='Cell line')+
  scale_y_continuous(limits=c(0,100), breaks=seq(from=0,to=100,by=25))+
  #facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(SF3c,aes(Condition,TROP2, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live))+
  #geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  geom_signif(comparisons=list(c("DMSO","ACBI1")), 
              annotation='*',
              y_position=(85))+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='% TROP2 positive cells', shape='Cell line')+
  scale_y_continuous(limits=c(0,100), breaks=seq(from=0,to=100,by=25))+
  #facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(SF3c,aes(Condition,TROP2.ENPEP, fill=Condition))+
  geom_boxplot(aes(fill=Condition))+
  geom_point(aes(shape=Cellline,color=Only_live))+
  #geom_text(aes(label = after_stat(y)), stat = "summary", fun = "median", vjust = -5)+
  scale_fill_carto_d(palette='Pastel')+
  labs(x=NULL,y='% TROP2/ENPEP positive cells', shape='Cell line')+
  scale_y_continuous(limits=c(0,100), breaks=seq(from=0,to=100,by=25))+
  #facet_grid(~Culture,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
Te <- melt(SF3c, id.vars = c("Cellline",'Culture','Condition','Experiment', 'Only_live'), variable.name = "MARKER", 
              value.name = "Percent")

Te$MARKER <- factor(Te$MARKER,levels=c('TROP2','ENPEP','TROP2.ENPEP'))

TeT <- subset.data.frame(Te,MARKER == 'TROP2')
TeE <- subset.data.frame(Te,MARKER == 'ENPEP')

n <- list(TeT,TeE)
for (i in n){ 
  print(head(i))
  print(kruskal.test(Percent~Condition, data=i))
  print(pairwise.wilcox.test(i$Percent,i$Condition, p.adjust.method = 'none'))
  print(summary(subset(i, Condition=='WT')))
  print(summary(subset(i, Condition=='DMSO')))
  print(summary(subset(i, Condition=='ACBI1')))
  print('####################################################################')
}

####---------------------------------------------------------------------####
####Supplementary Fig. 3d ####
#####plot#####
SF3d <- read.delim('SupplementaryFig3d.txt', dec =',')
SF3d$condition <- factor(SF3d$Condition, ordered = TRUE, levels = c('hPSC', 'D1 DMSO', 'D1 ACBI1', 'D2 DMSO', 'D2 ACBI1', 'D3 DMSO', 'D3 ACBI1', 'D3 WT'))
SF3d$sample <- factor(SF3d$Sample, ordered = TRUE, levels = c('1', '2', '3', '4', '5'))
SF3d$marker <- factor(SF3d$Marker, ordered = TRUE, levels = c('OCT4', 'NANOG', 'PRDM14', 'KLF17', 'GATA2', 'GATA3'))

df2_oct4 <- SF3d %>% dplyr::filter(marker == "OCT4")
df2_nanog <- SF3d %>% dplyr::filter(marker == "NANOG")
df2_prdm14 <- SF3d %>% dplyr::filter(marker == "PRDM14")
df2_klf17 <- SF3d %>% dplyr::filter(marker == "KLF17")

#barplot showing individual experiments
ggplot(df2_oct4, aes(x = condition, y = Fold_Change)) +
  stat_summary(fun = median, geom = "bar", fill = "grey80", color = "black", width = 0.6) +
  geom_jitter(aes(color = sample), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~ marker, scales = "free_y") +
  scale_y_continuous(limits = c(0, 4)) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Fold change relative to D3 naive SIG1"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

ggplot(df2_nanog, aes(x = condition, y = Fold_Change)) +
  stat_summary(fun = median, geom = "bar", fill = "grey80", color = "black", width = 0.6) +
  geom_jitter(aes(color = sample), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~ marker, scales = "free_y") +
  scale_y_continuous(limits = c(0,2)) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Fold change relative to D3 naive SIG1"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )


ggplot(df2_prdm14, aes(x = condition, y = Fold_Change)) +
  stat_summary(fun = median, geom = "bar", fill = "grey80", color = "black", width = 0.6) +
  geom_jitter(aes(color = sample), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~ marker, scales = "free_y") +
  scale_y_continuous(limits = c(0, 4)) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Fold change relative to D3 naive SIG1"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )


ggplot(df2_klf17, aes(x = condition, y = Fold_Change)) +
  stat_summary(fun = median, geom = "bar", fill = "grey80", color = "black", width = 0.6) +
  geom_jitter(aes(color = sample), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~ marker, scales = "free_y") +
  scale_y_continuous(limits = c(0, 2)) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Fold change relative to D3 naive SIG1"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )


SF3d$condition <- factor(SF3d$Condition, ordered = TRUE, levels = c('D3 WT', 'D1 DMSO', 'D1 ACBI1', 'D2 DMSO', 'D2 ACBI1', 'D3 DMSO', 'D3 ACBI1', 'hPSC'))
df2_gata2 <- SF3d %>% dplyr::filter(marker == "GATA2")
df2_gata3 <- SF3d %>% dplyr::filter(marker == "GATA3")

ggplot(df2_gata2, aes(x = condition, y = Fold_Change)) +
  stat_summary(fun = median, geom = "bar", fill = "grey80", color = "black", width = 0.6) +
  geom_jitter(aes(color = sample), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~ marker, scales = "free_y") +
  scale_y_continuous(limits = c(0, 4)) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Fold change relative to D3 WT"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )


ggplot(df2_gata3, aes(x = condition, y = Fold_Change)) +
  stat_summary(fun = median, geom = "bar", fill = "grey80", color = "black", width = 0.6) +
  geom_jitter(aes(color = sample), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~ marker, scales = "free_y") +
  scale_y_continuous(limits = c(0, 4)) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Fold change relative to D3 WT"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

#####stat#####
gene <- split(SF3d, SF3d$Marker)
PWT <- lapply(gene, function(x) pairwise.wilcox.test(x$Fold_Change, x$Condition, p.adjust.method = 'none', paired = FALSE))
head(gene[[6]])
PWT[[1]]
pw1 <- c(0.222, 1.000, 0.690, 0.690, 0.151, 0.841, 0.841, 0.151, 0.151, 0.119, 0.119, 0.656, 0.656, 0.656, 0.119, 0.656)
pw1
p.adjust(pw1, method='BH')

PWT[[2]]
pw2 <- c(0.5476, 0.8413, 0.5476, 0.0317, 0.0159, 0.0079,  0.0079,  0.0079,  0.0079,  0.0075, 0.1188, 0.0075,  0.6558,  0.6558,  0.1188,  0.6558)
pw2
p.adjust(pw2, method='BH')

PWT[[3]]
pw3 <- c(0.4206, 0.8413, 0.6905, 0.0075, 0.0075, 0.0075, 0.0075, 0.0075, 0.0075, 0.1188, 0.5476, 0.3095, 0.8413, 1.0000, 0.6905, 0.8413)
pw3
p.adjust(pw3, method='BH')

PWT[[4]]
pw4 <- c(0.1508, 0.6905, 0.5476, 0.0075, 0.0075, 0.0075, 0.0075, 0.0075, 0.0075, 0.0075, 0.5476, 0.1508, 1.0000, 0.8413, 0.8413, 1.0000)
pw4
p.adjust(pw4, method='BH')

PWT[[5]]
pw5 <- c(0.6905, 0.5476, 1, 0.1188,  0.6558,  0.1188,  0.0075,  0.1188,  0.1188,  0.6558, 0.6905,  0.6905,  0.4206,  1.0000,  0.6905,  1.0000)
pw5
p.adjust(pw5, method='BH')

PWT[[6]]
pw6 <- c(1.0000, 0.0635, 0.5476, 0.6558,  0.0075,  0.0108,  0.0075,  0.1188,  0.1188,  0.0075, 0.1508,  0.0159,  0.0317,  0.6905,  0.5476,  1.0000)
pw6
p.adjust(pw6, method='BH')

######outlier detection######

find_outliers <- function(SF3d, marker, condition) {
  sub <- SF3d %>% dplyr::filter(marker == marker, condition == condition)
  out <- boxplot.stats(sub$Fold_Change)$out
  
  sub %>% dplyr::filter(Fold_Change %in% out)
}
outliers <- find_outliers(SF3d)
clean_data <- anti_join(SF3d, outliers)

######statistics when outliers are removed######
gene2 <- split(clean_data, clean_data$Marker)
PWT <- lapply(gene2, function(x) pairwise.wilcox.test(x$Fold_Change, x$Condition, p.adjust.method = 'none', paired = FALSE))

PWT[[1]]
pw1<- c(0.413, 0.629, 0.286, 0.286, 0.029, 1.000, 0.686, 0.016, 0.029, 0.011, 0.119, 0.227, 0.495, 0.227, 0.119, 1.000)
pw1
p.adjust(pw1, method='BH')

PWT[[2]]
pw2 <- c(0.1905, 0.9048, 1.0000, 0.0635,  0.0159,  0.0159,  0.0079,  0.0159,  0.0357,  0.0075, 0.0108,  0.0075,  0.2272,  0.6558,  0.0108,  0.4945)
pw2
p.adjust(pw2, method='BH')



PWT[[3]]
pw3 <- c(0.4206, 0.8413, 0.6905, 0.0075,  0.0075,  0.0075,  0.0075,  0.0075,  0.0075,  0.1188, 0.5476,  0.3095,  0.8413,  1.0000,  0.6905,  0.8413)
pw3
p.adjust(pw3, method='BH')

PWT[[4]]
pw4 <- c(0.1508, 0.6905, 0.5476, 0.0075,  0.0075,  0.0075,  0.0075,  0.0075,  0.0075,  0.0075, 0.5476,  0.1508,  1.0000,  0.8413,  0.8413,  1.0000)
pw4
p.adjust(pw4, method='BH')


PWT[[5]]
pw5 <- c(0.6905, 0.9048, 0.7302, 0.1188,  0.6558,  0.0108,  0.0075,  0.0108,  0.1188,  0.0168, 0.0357,  0.0357,  0.0571,  0.1429,  0.2286,  0.1429)
pw5
p.adjust(pw5, method='BH')

PWT[[6]]
pw <- c(1.0000, 0.0635, 0.4857, 0.6558,  0.0075,  0.0108,  0.0075,  0.0108,  0.0108,  0.0075, 0.1508,  0.0159,  0.0317,  0.6905,  0.9048,  0.7302)
pw6
p.adjust(pw6, method='BH')

####---------------------------------------------------------------------####
####Supplementary Fig. 4e ####
#####plot#####
SF4e <- read.delim('SupplementaryFig4e.txt')
SF4e$Condition <- factor(SF4e$Condition, levels=c('D3 DMSO','D3 ACBI1','D3 ACBI2','D5 DMSO','D5 ACBI1','D5 ACBI2'))


p1 <- ggplot(SF4e, aes(x = Condition, y = corS2, fill = Condition)) +
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  labs(x=NULL,y='Signal Intensity versus DMSO (%)')+
  theme_classic() +
  theme(text = element_text(color = 'black', size = 11), 
        axis.text = element_text(color = 'black', size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
        axis.title.y = element_text(color = 'black', size = 14),
        axis.line = element_line(color = 'black', size = 1),
        axis.ticks = element_line(color = 'black', size = 0.7),
        panel.background = element_rect(fill = 'white'))

p2 <- ggplot(SF4e, aes(x =Condition, y = corS4, fill = Condition)) +
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  labs(x=NULL,y='Signal Intensity versus DMSO (%)')+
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
#####stat#####

results4 <- SF4e %>%
  group_by(Condition) %>%
  summarise(
    t_stat    = t.test(corS4, alternative ='less', mu = 0)$statistic,
    p_value   = t.test(corS4, alternative ='less', mu = 0)$p.value,
    .groups   = "drop"
  ) %>%
  mutate(
    p_adj      = p.adjust(p_value, method = "bonferroni"),
    significant = p_adj < 0.05
  )


results2 <- SF4e %>%
  group_by(Condition) %>%
  summarise(
    t_stat    = t.test(corS2, alternative ='less', mu = 0)$statistic,
    p_value   = t.test(corS2, alternative ='less', mu = 0)$p.value,
    .groups   = "drop"
  ) %>%
  mutate(
    p_adj      = p.adjust(p_value, method = "bonferroni"), 
    significant = p_adj < 0.05
  )

n <- c('D3 ACBI1','D3 ACBI2','D5 ACBI1','D5 ACBI2')
for (i in n){
  print(i)
  print('SMARCA4')
  print(stat.desc(subset(SF4e, subset = SF4e$Condition==i)$corS4))
  print('SMARCA2')
  print(stat.desc(subset(SF4e, subset = SF4e$Condition==i)$corS2))
  print('#######################################################################')
}

print(results4)
print(results2)

####---------------------------------------------------------------------####
####Supplementary Fig. 4g ####
#####plot#####
SF4g <- read.delim("SupplementaryFig4g.txt", header = TRUE, sep = "\t")
SF4g$Condition <- factor(SF4g$Condition, ordered = TRUE, levels = c('DMSO', 'ACBI1','ACBI2_5'))
SF4g$Day <- factor(SF4g$Day, ordered = TRUE, levels = c('D3', 'D5'))
SF4g$Experiment <- factor(SF4g$Experiment, ordered = TRUE, levels = c('EB1', 'SVK2', 'SVK3'))
SF4g$SampleID <- factor(SF4g$SampleID, ordered = TRUE, levels = c('D3DMSO', 'D3ACBI1','D3ACBI2_5', 'D5DMSO', 'D5ACBI1','D5ACBI2_5'))

ggplot(SF4g, aes(x = SampleID, y = mean_length, fill = SampleID)) +
  geom_bar(position = "dodge", stat = "summary", fun = "median", aes(fill = SampleID))+
  geom_point() +
  #scale_color_carto_d(palette='pastel')+
  labs(x=NULL,y='Diameter (µm)')+
  scale_y_continuous(limits=c(0,350))+
  facet_grid(~Day)+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

#####stat#####
SF4g <- SF4g %>%
  mutate(CondDay = paste(Condition, Day, sep = "_"))

n <- c('D3','D5')
for (i in n){
  print('------------------------------------------------------------------------------------------')
  print('')
  print(i)
  print('')
  t <- aov(subset(SF4g, Day == i)$mean_length ~ subset(SF4g, Day == i)$CondDay)
  print(summary(t))
  print(pairwise.t.test(subset(SF4g, Day == i)$mean_length, g= subset(SF4g, Day == i)$CondDay, p.adjust.method = 'none'))
  print(pairwise.t.test(subset(SF4g, Day == i)$mean_length, g= subset(SF4g, Day == i)$CondDay, p.adjust.method = 'bonferroni'))
  print('------------------------------------------------------------------------------------------')
  print('')
}
n <- c('DMSO_D3','ACBI1_D3','ACBI2_5_D3','DMSO_D5','ACBI1_D5','ACBI2_5_D5')
for (i in n){
  print(i)
  print(stat.desc(subset(SF4g, subset = SF4g$CondDay ==i)$mean_length))
  print('####################################################################')
}

####---------------------------------------------------------------------####
####Supplementary Fig. 5c ####
#####plot#####
SF5c <- read.delim('SupplementaryFig5c.txt')
SF5c$Condition <- factor(SF5c$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
SF5c$Embryo <- as.factor(SF5c$Embryo)

ggplot(SF5c,aes(Condition,Size))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.2, alpha=1)+
  geom_quasirandom(aes(color=Embryo),size=3,width=0.2)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=210, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Diameter (µm)', color='Embryo')+
  scale_y_continuous(limits=c(0,210), breaks=seq(from=0,to=200,by=50))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))
#####stat#####
cACBI1 <- subset(SF5c,Condition == 'ACBI1')
cDMSO <- subset(SF5c,Condition == 'DMSO')
#Do groups have equal variance?
var.test(Size~Condition,data=SF5c)
var.test(cDMSO$Size,cACBI1$Size)

#Are residuals normal? (residual = difference from mean)
#Residuals are calculated by lm()
wilcox.test(Size~Condition,data=SF5c)

summary(cDMSO$Size)
summary(cACBI1$Size)
IQR(cDMSO$Size)
IQR(cACBI1$Size)

####---------------------------------------------------------------------####
####Supplementary Fig. 5e ####
#####plot#####
SF5e <- read.delim('SupplementaryFig5e.txt')
SF5e$Condition <- factor(SF5e$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
SF5e$Embryo <- as.factor(SF5e$Embryo)
SF5e$Lineage <- factor(SF5e$Lineage,ordered=TRUE,levels=c('TE','ICM'))

nte <- subset(SF5e,subset = Lineage == 'TE')
nicm <- subset(SF5e,subset = Lineage == 'ICM')

ggplot(nte,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=160, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Number of Trophectoderm cells', color='Embryo')+
  scale_y_continuous(limits=c(0,200), breaks=seq(from=0,to=200,by=50))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(nicm,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=45, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Number of Inner Cell Mass cells', color='Embryo')+
  scale_y_continuous(limits=c(0,50), breaks=seq(from=0,to=50,by=10))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))
#####stat#####
n <- list(nte, nicm)
for (i in n){
  print(table(i$Lineage))
  print(wilcox.test(Number~Condition,data=i))
  print(summary(subset(i, Condition =='DMSO')$Number))
  print(summary(subset(i, Condition =='ACBI1')$Number))
  print(IQR(subset(i, Condition =='DMSO')$Number))
  print(IQR(subset(i, Condition =='ACBI1')$Number))
}

p.adjust(c(wilcox.test(Number~Condition,data=nte)$p.value,wilcox.test(Number~Condition,data=nicm)$p.value), method='bonferroni')

####---------------------------------------------------------------------####
####Supplementary Fig. 5f ####
#####plot#####
SF5f <- read.delim('SupplementaryFig5f.txt')
SF5f$Condition <- factor(SF5f$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
SF5f$Embryo <- as.factor(SF5f$Embryo)
SF5f$Lineage <- factor(SF5f$Lineage,ordered=TRUE,levels=c('NANOG','GATA4','GATA3'))

NANOG <- subset(SF5f,subset = Lineage == 'NANOG')
GATA4  <- subset(SF5f,subset = Lineage == 'GATA4')
GATA3  <- subset(SF5f,subset = Lineage == 'GATA3')


ggplot(NANOG,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=35, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='NANOG+ cells', color='Embryo')+
  scale_y_continuous(limits=c(0,40), breaks=seq(from=0,to=40,by=10))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white')) 

ggplot(GATA4,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=10, label='ns', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='GATA4+ cells', color='Embryo')+
  scale_y_continuous(limits=c(0,20), breaks=seq(from=0,to=20,by=5))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

ggplot(GATA3,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75))+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=150, label='*', label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='GATA3+ cells', color='Embryo')+
  scale_y_continuous(limits=c(0,150), breaks=seq(from=0,to=150,by=25))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
n <- list(GATA3, NANOG,GATA4)
for (i in n){
  print(table(i$Lineage))
  print(wilcox.test(Number~Condition,data=i))
  print(summary(subset(i, Condition =='DMSO')$Number))
  print(summary(subset(i, Condition =='ACBI1')$Number))
  print(IQR(subset(i, Condition =='DMSO')$Number))
  print(IQR(subset(i, Condition =='ACBI1')$Number))
  print('##################################################################')
}

p.adjust(c(wilcox.test(Number~Condition,data=GATA3)$p.value,wilcox.test(Number~Condition,data=NANOG)$p.value,wilcox.test(Number~Condition,data=GATA4)$p.value), method='bonferroni')

####---------------------------------------------------------------------####
####Supplementary Fig. 5h ####
#####plot#####
SF5hr <- read.delim('SupplementaryFig5h_right.txt')
SF5hr$Condition <- factor(SF5hr$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
SF5hr$Embryo <- as.factor(SF5hr$Embryo)

ggplot(SF5hr,aes(Condition,Number))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.2, alpha=1)+
  geom_quasirandom(aes(color=Embryo),size=3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=40, label='*', size=0.1, label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='Number of SOX2+ Cells', color='Embryo')+
  scale_y_continuous(limits=c(0,40), breaks=seq(from=0,to=40,by=10))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.7),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))

SF5hl <- read.delim('SupplementaryFig5h_left.txt')
SF5hl$Condition <- factor(SF5hl$Condition,ordered=TRUE,levels=c('DMSO','ACBI1'))
SF5hl$Embryo <- as.factor(SF5hl$Embryo)
ggplot(SF5hl,aes(Condition,Intensity.Hoechst))+
  geom_violin(scale='count',draw_quantiles=c(0.25,0.5,0.75),size=0.2, alpha=1)+
  geom_quasirandom(aes(color=Embryo),size=1,width=0.3)+
  geom_bracket(xmin='DMSO',xmax='ACBI1',y.position=8, label='*', size=0.1, label.size=5,tip.length=0)+
  scale_color_manual(values = c('#000000','#6f6776','#9a9a97','#c5ccb8','#8b5580','#c38890','#a593a5','#666092','#9a4f50','#c28d75','#7ca1c0','#416aa3','#8d6268','#be955c','#68aca9','#387080','#6e6962','#93a167','#6eaa78','#557064','#9d9f7f','#7e9e99','#5d6872','#433455'))+
  #https://lospec.com/palette-list/vinik24#
  labs(x=NULL,y='SOX2 intensity/Hoechst', color='Embryo')+
  scale_y_continuous(limits=c(0,8), breaks=seq(from=0,to=8,by=2))+
  #facet_grid(~Lineage,scales='free')+
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=0.7),
        axis.ticks = element_line(color='black',size=0.7),
        panel.background=element_rect(fill='white'))

#####stat#####
median(subset(SF5hl,subset = Condition =='DMSO')$Intensity.Hoechst)
median(subset(SF5hl,subset = Condition =='ACBI1')$Intensity.Hoechst)
IQR(subset(SF5hl,subset = Condition =='DMSO')$Intensity.Hoechst)
IQR(subset(SF5hl,subset = Condition =='ACBI1')$Intensity.Hoechst)
wilcox.test(Intensity.Hoechst~Condition, data=SF5hl)

median(subset(SF5hr,subset = Condition =='DMSO')$Number)
median(subset(SF5hr,subset = Condition =='ACBI1')$Number)
IQR(subset(SF5hr,subset = Condition =='DMSO')$Number)
IQR(subset(SF5hr,subset = Condition =='ACBI1')$Number)
wilcox.test(Number~Condition, data=SF5hr)

####---------------------------------------------------------------------####
####Supplementary Fig. 6e ####
#####plot#####
SF6e <- read.delim('SupplementaryFig6e.txt')
SF6e$EmbryoIndex <- factor(SF6e$EmbryoIndex)
SF6e$Treatment <- factor(SF6e$Treatment, levels=c('DMSO','ACBI1'))
SF6e$Lineage <- factor(SF6e$Lineage, levels=c('TE','EPI','HYPO'))

for(i in c('TE','EPI','HYPO')){
  print(
    ggplot(subset(SF6e, subset = Lineage ==i),aes(Treatment,n_cells, fill=Treatment))+
      #geom_boxplot()+
      stat_summary(fun.data=mean_sdl, geom="bar",)+
      geom_point(colour='black',size=3)+
      #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
      #scale_color_carto_d(palette='Pastel')+
      labs(x=NULL,y=i)+
      #scale_y_continuous(limits=c(0,1.5))+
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
  )
}

#####stat#####
n <- c('TE','EPI','HYPO')
for (i in n){
  print(i)
  cACBI1 <- subset(subset(SF6e, Lineage ==i),Treatment == 'ACBI1')
  cDMSO <- subset(subset(SF6e, Lineage ==i),Treatment == 'DMSO')
  print(var.test(n_cells~Treatment,data=subset(SF6e, Lineage ==i)))
  print(shapiro.test(cACBI1$n_cells))
  print(shapiro.test(cDMSO$n_cells))
  print(t.test(n_cells~Treatment,data=subset(SF6e, Lineage ==i), var.equal = TRUE))
  print(summary(cDMSO$n_cells))
  print(summary(cACBI1$n_cells))
  print(stat.desc(cDMSO$n_cells))
  print(stat.desc(cACBI1$n_cells))
  print('#######################################################################')
}

####---------------------------------------------------------------------####
####Supplementary Fig. 6f ####
#####plot#####
SF6f <- read.delim('SupplementaryFig6f.txt')
head(SF6f)

SF6f$Embryo <- factor(SF6f$Embryo)
SF6f$Treatment <- factor(SF6f$Treatment, levels=c('DMSO','ACBI1'))
SF6f$Marker <- factor(SF6f$Marker, levels=c('GATA3','NANOG','GATA4'))


ggplot(SF6f, aes(x =Treatment, y = Intensity, fill = Treatment)) +
  stat_summary(fun.data=mean_sdl, geom="bar")+
  geom_point()+
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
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

#####stat#####
n <- c('GATA3','NANOG','GATA4')
for (i in n){
  print(i)
  print(var.test(Intensity~Treatment, data=subset(SF6f,Marker==i)))
  print(shapiro.test(subset(SF6f,Marker==i)$Intensity))
  print('################################################################')
  }

for (i in n){
  print(i)
  print(summary(subset(subset(SF6f, Marker ==i),subset = Treatment =='DMSO')$Intensity))
  print(summary(subset(subset(SF6f, Marker ==i),subset = Treatment =='ACBI1')$Intensity))
  print(IQR(subset(subset(SF6f, Marker ==i),subset = Treatment =='DMSO')$Intensity))
  print(IQR(subset(subset(SF6f, Marker ==i),subset = Treatment =='ACBI1')$Intensity))
  print(wilcox.test(Intensity~Treatment, data=subset(SF6f, Marker ==i)))
  print('#############################################################################')
}
####---------------------------------------------------------------------####
####Supplementary Fig. 6g####
#####plot#####
SF6g <- read.delim('SupplementaryFig6g.txt')
head(SF6g)

SF6g$Embryo <- factor(SF6g$Embryo)
SF6g$Treatment <- factor(SF6g$Treatment, levels=c('DMSO','ACBI1'))
SF6g$Marker <- factor(SF6g$Marker, levels=c('GATA3','NANOG','GATA4'))


ggplot(SF6g, aes(x =Treatment, y = Intensity, fill = Treatment)) +
  stat_summary(fun.data=mean_sdl, geom="bar")+
  geom_point()+
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-10,fun = "mean") +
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
#####stat#####
n <- c('GATA3','NANOG','GATA4')
for (i in n){
  print(i)
  print(var.test(Intensity~Treatment, data=subset(SF6g,Marker==i)))
  print(shapiro.test(subset(SF6g,Marker==i)$Intensity))
  print('################################################################')
}

for (i in n){
  print(i)
  print(summary(subset(subset(SF6g, Marker ==i),subset = Treatment =='DMSO')$Intensity))
  print(summary(subset(subset(SF6g, Marker ==i),subset = Treatment =='ACBI1')$Intensity))
  print(stat.desc(subset(subset(SF6g, Marker ==i),subset = Treatment =='DMSO')$Intensity))
  print(stat.desc(subset(subset(SF6g, Marker ==i),subset = Treatment =='ACBI1')$Intensity))
  print(t.test(Intensity~Treatment, data=subset(SF6g, Marker ==i),var.equal = TRUE))
  print('#############################################################################')
}
####---------------------------------------------------------------------####
####Supplementary Fig. 8h ####
#####plot#####
SF8g <- read.delim('SupplementaryFig8g_panel.txt')
SF8g$sample_id <- factor(SF8g$sample_id, levels = c('DMSO','ACBI1'))
SF8g$gene <- factor(SF8g$gene)
ggplot(SF8g, aes(x = sample_id, y =slope, fill = sample_id)) +
  #geom_bar(stat = "mean", alpha = 0.8, width = 0.6) +
  geom_violin()+
  geom_line(aes(group = gene), color = "grey50", alpha = 0.4, linewidth = 0.3) +
  geom_point(size = 1.5, alpha = 0.6) +
  scale_fill_carto_d(palette = "Vivid") +
  scale_color_carto_d(palette = "Vivid") +
  labs(
    x     = NULL,
    y     = "Slope between TF expression and Motif accessibility",
    fill  = "Sample",
    title = NULL
  ) +
  #geom_text(aes(label = round(after_stat(y), 2)), stat = "summary", vjust=-21,fun = "median") +
  guides(color = "none") +
  theme_classic() +
  theme_classic()+
  theme(text=element_text(color='black',size=13), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black'),
        axis.ticks = element_line(color='black'),
        panel.background=element_rect(fill='white'))

#####stat#####
SF8gs <- read.delim('SupplementaryFig8g_stat.txt')
summary(SF8gs$slope.DMSO)
summary(SF8gs$slope.ACBI1)
IQR(SF8gs$slope.DMSO,na.rm = TRUE)
IQR(SF8gs$slope.ACBI1,na.rm = TRUE)
wilcox.test(SF8gs$slope.DMSO, SF8gs$slope.ACBI1,paired=TRUE)

####---------------------------------------------------------------------####
####Supplementary Fig. 9b ####
#####plot#####
SF9b <- read.delim('SupplementaryFig9b.txt')
SF9b$Condition <- factor(SF9b$Condition, levels = c('Day 3 DMSO', 'Day 3 ACBI1 -1:0','Day 3 ACBI1','Day 5 DMSO','Day 5 ACBI1 -1:0','Day 5 ACBI1 -1:3','Day 5 ACBI1 3:5','Day 5 ACBI1'))
SF9b$Day <- factor(SF9b$Day)
SF9b$Exp <- factor(SF9b$Exp)

ggplot(SF9b, aes(x = Condition, y = corS2, fill = Condition)) +
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  labs(x=NULL,y='Signal Intensity/DAPI versus DMSO (%)')+
  theme_classic() +
  theme(text = element_text(color = 'black', size = 11), 
        axis.text = element_text(color = 'black', size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
        axis.title.y = element_text(color = 'black', size = 14),
        axis.line = element_line(color = 'black', size = 1),
        axis.ticks = element_line(color = 'black', size = 0.7),
        panel.background = element_rect(fill = 'white'))

ggplot(SF9b, aes(x =Condition, y = corS4, fill = Condition)) +
  geom_bar(position = "dodge", stat = "summary", fun = "mean")+
  geom_point() +
  labs(x=NULL,y='Signal Intensity/DAPI versus DMSO (%)')+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

#####stat#####
results4 <- SF9b %>%
  group_by(Condition) %>%
  summarise(
    t_stat    = t.test(corS4, alternative ='less', mu = 0)$statistic,
    df   = t.test(corS2, alternative ='less', mu = 0)$parameter,
    p_value   = t.test(corS4, alternative ='less', mu = 0)$p.value,
    .groups   = "drop"
  ) %>%
  mutate(
    p_adj      = p.adjust(p_value, method = "BH"),
    significant = p_adj < 0.05
  )

results2 <- SF9b %>%
  group_by(Condition) %>%
  summarise(
    t_stat    = t.test(corS2, alternative ='less', mu = 0)$statistic,
    df   = t.test(corS2, alternative ='less', mu = 0)$parameter,
    p_value   = t.test(corS2, alternative ='less', mu = 0)$p.value,
    .groups   = "drop"
  ) %>%
  mutate(
    p_adj      = p.adjust(p_value, method = "BH"),
    significant = p_adj < 0.05
  )

n <- c('Day 3 ACBI1 -1:0','Day 3 ACBI1','Day 5 ACBI1 -1:0','Day 5 ACBI1 -1:3','Day 5 ACBI1 3:5','Day 5 ACBI1')
for (i in n){
  print(i)
  print(summary(subset(SF9b, Condition ==i)$corS4))
  print(summary(subset(SF9b, Condition ==i)$corS2))
  print(stat.desc(subset(SF9b, Condition ==i)$corS4))
  print(stat.desc(subset(SF9b, Condition ==i)$corS2))
  print('#####################################################################################')
}
print(results4)
print(results2)


####---------------------------------------------------------------------####
####Supplementary Fig. 9d ####
#####plot#####
SF9d <- read.delim('SupplementaryFig9d.txt')
SF9d$CondDay <- factor(SF9d$CondDay, levels = c('Day 3 DMSO', 'Day 3 ACBI1 -1:0','Day 3 ACBI1','Day 5 DMSO','Day 5 ACBI1 -1:0','Day 5 ACBI1 -1:3','Day 5 ACBI1 3:5','Day 5 ACBI1'))
p1 <- ggplot(subset(SF9d, subset = Day =='D3'), aes(x = CondDay, y = mean_length, fill = CondDay)) +
  geom_bar(position = "dodge", stat = "summary", fun = "median", aes(fill = CondDay))+
  geom_point() +
  #scale_color_carto_d(palette='Vivid')+
  labs(x=NULL,y='Diameter (µm)')+
  scale_y_continuous(limits=c(0,350))+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

p2 <- ggplot(subset(SF9d, subset = Day =='D5'), aes(x = CondDay, y = mean_length, fill = CondDay)) +
  geom_bar(position = "dodge", stat = "summary", fun = "median", aes(fill = CondDay))+
  geom_point() +
  #scale_color_carto_d(palette='Vivid')+
  labs(x=NULL,y='Diameter (µm)')+
  scale_y_continuous(limits=c(0,350))+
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
#####stat#####
kruskal.test(SF9d$mean_length ~ SF9d$CondDay)

pairwise.t.test(SF9d$mean_length, g= SF9d$CondDay, p.adjust.method = 'BH')

n <- c('D3','D5')
for (i in n){
  print('------------------------------------------------------------------------------------------')
  print('')
  print(i)
  print('')
  t <- aov(subset(SF9d, Day == i)$mean_length ~ subset(SF9d, Day == i)$CondDay)
  print(summary(t))
  print(summary(subset(SF9d, Day == i)$mean_length))
  print(pairwise.t.test(subset(SF9d, Day == i)$mean_length, g= subset(SF9d, Day == i)$CondDay, p.adjust.method = 'none'))
  print('################################################################################################')
}

u <- c('Day 3 DMSO', 'Day 3 ACBI1 -1:0','Day 3 ACBI1','Day 5 DMSO','Day 5 ACBI1 -1:0','Day 5 ACBI1 -1:3','Day 5 ACBI1 3:5','Day 5 ACBI1')
for (v in u){
  print(v)
  print(stat.desc(subset(SF9d, CondDay == v)$mean_length))
  print('###########################################################################')
}

p.adjust(c(0.197,0.864,0.490,0.072,0.011,0.096,0.221), method = 'BH')

p <- c('Day 3 DMSO', 'Day 3 ACBI1 -1:0','Day 3 ACBI1','Day 5 DMSO','Day 5 ACBI1 -1:0','Day 5 ACBI1 -1:3','Day 5 ACBI1 3:5','Day 5 ACBI1')
for (s in p){
    print(s)
    print(summary(subset(SF9d, CondDay ==s)$mean_length))
    print('################################################################################################')
  }
  

####---------------------------------------------------------------------####
