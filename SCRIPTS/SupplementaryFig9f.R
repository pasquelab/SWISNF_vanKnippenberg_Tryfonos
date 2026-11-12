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

setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/EBfigs/Thesis/Figure_4/R_lineages")
data1 <- read.delim("SOX2.txt", header = TRUE, sep = "\t", dec = "," )
data1$Condition <- factor(data1$Condition, ordered = TRUE, levels = c('DMSO', 'D0BAF', 'D3BAF', 'D5BAF', 'BAF'))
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

#pdf('LineageTC_MEAN.pdf', width=10, height=5)
#grid.arrange(p1, p2, ncol = 2)
#dev.off()




#########STATISTIEK
library(dplyr)
library(tidyr)
data <- data1 %>%
  mutate(CondDay = paste(Day, Condition, sep = "_"))
data

D3 <- subset(data, subset = Day ==3)
D5 <- subset(data, subset = Day ==5)

kruskal.test(D3$Positive_cells ~ D3$CondDay)
pairwise.wilcox.test(D3$Positive_cells, g= D3$CondDay, alternative = 'greater', p.adjust.method = 'BH')

kruskal.test(D5$Positive_cells ~ D5$CondDay)
pairwise.wilcox.test(D5$Positive_cells, g= D5$CondDay, alternative = 'greater', p.adjust.method = 'BH')

library(dplyr)
library(purrr)

#GATA2
control_vals <- D3 %>% filter(Condition == "DMSO") %>% pull(Positive_cells)

results <- D3 %>%
  filter(Condition != "DMSO") %>%
  group_by(Condition) %>%
  summarise(
    
    # Non-parametric: one-sided Wilcoxon rank-sum test
    p_wilcox   = wilcox.test(cur_data()$Positive_cells, control_vals,
                             alternative = "greater", exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_wilcox_adj = p.adjust(p_wilcox, method = "BH"),
    sig_wilcox   = p_wilcox_adj < 0.05
  )

print(results)

permutation_test <- function(group_vals, control_vals, n_perm = 9999) {
  obs_diff <- mean(group_vals) - mean(control_vals)
  combined <- c(group_vals, control_vals)
  n <- length(group_vals)
  
  perm_diffs <- replicate(n_perm, {
    perm <- sample(combined)
    mean(perm[1:n]) - mean(perm[(n+1):length(combined)])
  })
  
  # One-sided: how often is permuted diff >= observed diff
  p_value <- mean(perm_diffs >= obs_diff)
  return(list(obs_diff = obs_diff, p_value = p_value))
}

control_vals <- D3 %>% filter(Condition == "DMSO") %>% pull(Positive_cells)

results <- D3 %>%
  filter(Condition != "DMSO") %>%
  group_by(Condition) %>%
  summarise(
    p_value  = permutation_test(cur_data()$Positive_cells, control_vals)$p_value,
    .groups  = "drop"
  ) %>%
  mutate(
    p_adj       = p.adjust(p_value, method = "BH"),
    significant = p_adj < 0.05
  )
print(results)

#SOX2
control_vals <- D5 %>% filter(Condition == "DMSO") %>% pull(Positive_cells)

results <- D5 %>%
  filter(Condition != "DMSO") %>%
  group_by(Condition) %>%
  summarise(
    
    # Non-parametric: one-sided Wilcoxon rank-sum test
    p_wilcox   = wilcox.test(cur_data()$Positive_cells, control_vals,
                             alternative = "less", exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_wilcox_adj = p.adjust(p_wilcox, method = "BH"),
    sig_wilcox   = p_wilcox_adj < 0.05
  )

print(results)

####Cummulative Counts Stats####
D3 <- read.delim('D3counts.txt',header = TRUE, sep = "\t", row.names = 1)
D5 <- read.delim('D5counts.txt',header = TRUE, sep = "\t", row.names = 1)

#D3
D3cs <- chisq.test(D3)
D3cs$expected
D3cs$observed

D3comp <- list(Dv0 = D3[1:2,], DvA= D3[-2,], OvA=D3[2:3,])
D3pairfish <- lapply(D3comp, function(x) fisher.test(x))
#D3pairfish <- lapply(D3comp, function(x) fisher.test(x, alternative='less'))

D3pairfish
D3p <- c(D3pairfish[[1]]$p.value,
         D3pairfish[[2]]$p.value,
         D3pairfish[[3]]$p.value)
D3p

D3or <- c(D3pairfish[[1]]$estimate,
         D3pairfish[[2]]$estimate,
         D3pairfish[[3]]$estimate)
D3or

cD3p <- p.adjust(D3p,method='bonferroni')
cD3p

PD3 <- data.frame(Comp=c('Dv0', 'DvA','0vA'),
                  OddsRatio = D3or,
                  P=D3p,
                  Padj=cD3p)

PD3
#D5
D5cs <- chisq.test(D5)
D5cs
D5cs$expected
D5cs$observed

D5
D5comp <- list(Dv0 = D5[1:2,], 
               Dv3 = D5[c(1,3),],
               Dv5 = D5[c(1,4),],
               DvA = D5[c(1,5),],
               Av0 = D5[c(5,2),],
               Av3 = D5[c(5,3),],
               Av5 = D5[c(5,4),]
               )

D5pairfish <- lapply(D5comp, function(x) fisher.test(x))
#D5pairfish <- lapply(D5comp, function(x) fisher.test(x, alternative='greater'))

D5p <- c(D5pairfish[[1]]$p.value,
         D5pairfish[[2]]$p.value,
         D5pairfish[[3]]$p.value,
         D5pairfish[[4]]$p.value,
         D5pairfish[[5]]$p.value,
         D5pairfish[[6]]$p.value,
         D5pairfish[[7]]$p.value
         )
D5or <- c(D5pairfish[[1]]$estimate,
         D5pairfish[[2]]$estimate,
         D5pairfish[[3]]$estimate,
         D5pairfish[[4]]$estimate,
         D5pairfish[[5]]$estimate,
         D5pairfish[[6]]$estimate,
         D5pairfish[[7]]$estimate
)
D5p
cD5p <- p.adjust(D5p,method='bonferroni')
cD5p

PD5 <- data.frame(Comp=c('Dv0', 
                         'Dv3',
                         'Dv5',
                         'DvA',
                         'Av0',
                         'Av3',
                         'Av5'),
                  OddsRatio = D5or,
                  P=D5p,
                  Padj=cD5p)
D3
D5
D3cs
D5cs
D3pairfish
D5pairfish
PD3
PD5

