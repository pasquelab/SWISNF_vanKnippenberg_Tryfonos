setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/Excell/EBfigs/Thesis/Figure_3/data_figure_3/Coverslip IF revision")

library(readxl)
library(writexl)
library(ggplot2)
library(gridExtra)

#EB3.9:
data <- read.delim('EB3_9_data.txt', dec =',')
data$Condition <- factor(data$Condition, ordered = TRUE, levels = c('DMSO', 'ACBI1', 'WT', 'hPSC'))
data$Cell <- as.factor(data$Cell)
data$Cond_Cell <- paste(data$Condition, data$Cell)

#scatter plot of timecourse
ggplot(data, aes(x = G2, y = N1, color = Cell)) +
  geom_point(size = 1, alpha = 1) +
  geom_vline(xintercept = 0.4, linetype = "dashed", color = "Black", linewidth = 0.7) +  
  geom_hline(yintercept = 0.3, linetype = "dashed", color = "Black", linewidth = 0.7) +
  facet_grid(. ~ Condition) +  
  scale_y_continuous(limits = c(0,3)) +
  theme_classic() +
  labs(
    title = "Scatter Plot of NANOG vs GATA2 by Condition",
    x = "GATA2",
    y = "NANOG",
    color = "Condition"
  ) +
  scale_color_brewer(palette = "Set2")


#Treshold for positive cells 
data$NANOG_pos <- data$N1 > 0.3
data$GATA2_pos <- data$G2 > 0.4

library(dplyr)

nanog_summary <- data %>%
  group_by(Condition, Cell) %>%
  summarise(
    NANOG_positive = sum(NANOG_pos),
    Total = n(),
    NANOG_percent = 100 * NANOG_positive / Total
  )

gata2_summary <- data %>%
  group_by(Condition, Cell) %>%
  summarise(
    GATA2_positive = sum(GATA2_pos),
    Total = n(),
    GATA2_percent = 100 * GATA2_positive / Total
  )


ggplot(nanog_summary, aes(x = Cell, y = NANOG_percent, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Pastel1") +
  labs(title = "Percentage of NANOG+ cells per day of nTE differentiation",
       x = "Day", y = "Percentage of positive cells") +
  theme_minimal()


ggplot(gata2_summary, aes(x = Cell, y = GATA2_percent, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Pastel1") +
  labs(title = "Percentage of GATA2+ cells per day of nTE differentiation",
       x = "Day", y = "Percentage of positive cells") +
  theme_minimal()


#EB3.10:
data2 <- read.delim('EB3_10_data.txt', dec =',')
data2$Condition <- factor(data2$Condition, ordered = TRUE, levels = c('DMSO', 'ACBI1', 'WT', 'hPSC'))
data2$Cell <- as.factor(data2$Cell)
data2$Cond_Cell <- paste(data2$Condition, data2$Cell)

#scatter plot of timecourse
ggplot(data2, aes(x = G2, y = N1, color = Cond_Cell)) +
  geom_point(size = 1, alpha = 1) +
  facet_grid(. ~ Condition) +  
  geom_vline(xintercept = 0.40, linetype = "dashed", color = "Black", linewidth = 0.7) +  
  geom_hline(yintercept = 0.2, linetype = "dashed", color = "Black", linewidth = 0.7) +
  theme_classic() +
  labs(
    title = "Scatter Plot of NANOG vs GATA2 by Condition",
    x = "GATA2",
    y = "NANOG",
    color = "Condition + Cell"
  ) +
  scale_color_brewer(palette = "Set2")

#Treshold for positive cells 
data2$NANOG_pos2 <- data2$N1 > 0.2
data2$GATA2_pos2 <- data2$G2 > 0.4

library(dplyr)

nanog_summary2 <- data2 %>%
  group_by(Condition, Cell) %>%
  summarise(
    NANOG_positive = sum(NANOG_pos2),
    Total = n(),
    NANOG_percent = 100 * NANOG_positive / Total
  )

gata2_summary2 <- data2 %>%
  group_by(Condition, Cell) %>%
  summarise(
    GATA2_positive = sum(GATA2_pos2),
    Total = n(),
    GATA2_percent = 100 * GATA2_positive / Total
  )

ggplot(nanog_summary2, aes(x = Cell, y = NANOG_percent, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Pastel1") +
  labs(title = "Percentage of NANOG+ cells per day of nTE differentiation",
       x = "Day", y = "Percentage of positive cells") +
  theme_minimal()

ggplot(gata2_summary2, aes(x = Cell, y = GATA2_percent, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Pastel1") +
  labs(title = "Percentage of GATA2+ cells per day of nTE differentiation",
       x = "Day", y = "Percentage of positive cells") +
  theme_minimal()

#Merged:
gata2_all <- bind_rows(
  gata2_summary  %>% mutate(Experiment = "Exp1"),
  gata2_summary2 %>% mutate(Experiment = "Exp2")
)

nanog_all <- bind_rows(
  nanog_summary  %>% mutate(Experiment = "Exp1"),
  nanog_summary2 %>% mutate(Experiment = "Exp2")
)

ggplot(nanog_all, aes(x = Cell, y = NANOG_percent)) +
  geom_bar(stat = "summary", fun = "mean", position = position_dodge(width = 0.9), aes(fill = Condition)) +
  geom_jitter(aes(group = Condition),
              position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
              size = 1.5, show.legend = FALSE) +
  labs(title = "Percentage of NANOG+ cells per day of nTE differentiation",
       x = "Day", y = "Percentage of positive cells") +
  theme_classic() +
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

library(rcartocolor)

ggplot(gata2_all, aes(x = Cell, y = GATA2_percent, fill = Condition)) +
  geom_bar(stat = "summary", fun = "mean", position = position_dodge(width = 0.9)) +
  geom_jitter(aes(group = Condition),
              position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
              size = 1.5, show.legend = FALSE) +
  labs(title = "Percentage of GATA2+ cells per day of nTE differentiation",
       x = "Day", y = "Percentage of positive cells") +
  scale_color_carto_d(palette='Pastel')+
  theme_classic()+
  theme(text=element_text(color='black',size=11), 
        axis.text=element_text(color='black',size=12),
        axis.text.x=element_text(angle=45, hjust=1,size=14),
        axis.title.y=element_text(color='black',size=14),
        axis.line=element_line(color='black',size=1),
        axis.ticks = element_line(color='black',size=0.7),
        #panel.grid.major.y=element_line(color='black', size=0.2,linetype='longdash'), 
        panel.background=element_rect(fill='white'))

write.table(nanog_all, file='SupplementaryFig3g-NANOG.txt',quote = FALSE,sep = '\t', row.names = FALSE)
write.table(gata2_all, file='SupplementaryFig3g-GATA2.txt',quote = FALSE,sep = '\t', row.names = FALSE)
