setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/PIPseq/PS1")
library(dplyr)
library(ggplot2)
library(Seurat)
library(Signac)
library(GenomicRanges)
#library(chromVAR)
#library(JASPAR2020)
#library(TFBSTools)
#library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)
#library(glmGamPoi)
library(EnsDb.Hsapiens.v86)
library(hdf5r)
library(stringr)
library(ggbeeswarm)
library(ggpubr)
library(rcartocolor)
library(ggrepel)
library(patchwork)
#library(EnhancedVolcano)
library(magrittr)
library(tidyr)
PS1 <- readRDS('C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/PIPseq/Seurat_Integrated/PIPseq1_DMSOmod.rds')
PS1
head(PS1@meta.data)

#### DEG HEATMAP ####
files <- list.files(path = "DEG/PairwiseDEG/Annotation/DEG_/", pattern = "\\.csv$", full.names = TRUE)
data_list <- list()
for (file in files) {
  data <- read.csv(file)
  data_list[[file]] <- data
}

for (i in data_list){
  print(nrow(i))
}


test   <- read.csv('DEG/PairwiseDEG/Annotation/DEG_/D5D_TE_vs_D5A_TE.csv')
head(test)
nrow(test)


# build_de_matrix.R
#
# Build a pairwise differential-expression count matrix from CSV files
# named like "A_vs_B.csv" (e.g. output of Seurat's FindMarkers).
#
# For each file A_vs_B.csv:
#   - filters rows with p_val_adj < 0.05
#   - counts rows with avg_log2FC >  0.5  -> genes up in A (A vs B)
#   - counts rows with avg_log2FC < -0.5  -> genes up in B (B vs A)
#
# All counts are assembled into a single square matrix where
# matrix[X, Y] = number of significant genes upregulated in X
# relative to Y.
#
# Usage (from the command line):
#   Rscript build_de_matrix.R /path/to/csv_dir de_count_matrix.csv
#
# Or source it and call build_de_matrix() directly from an R session.

suppressPackageStartupMessages({
  library(tools)
})
setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/PIPseq/PS1/DEG/PairwiseDEG/Annotation/DEG_/")
PADJ_COL    <- "p_val_adj"
LFC_COL     <- "avg_log2FC"
PADJ_THRESH <- 0.05
LFC_THRESH  <- 0.5

# Matches "A_vs_B.csv" -> captures "A" and "B" (non-greedy first group,
# handles names that may themselves contain underscores, e.g.
# "WT_ctrl_vs_KO_ctrl.csv")

FILENAME_PATTERN <- "^(.+)_vs_(.+)\\.csv$"
build_de_matrix <- function(input_dir, output_csv = "de_count_matrix.csv") {
  
  csv_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0) {
    stop(sprintf("No .csv files found in %s", input_dir))
  }
  
  groups  <- character(0)
  results <- list()
  
  for (filepath in sort(csv_files)) {
    filename <- basename(filepath)
    m <- regmatches(filename, regexec(FILENAME_PATTERN, filename, ignore.case = TRUE))[[1]]
    
    if (length(m) == 0) {
      message(sprintf("Skipping (doesn't match 'A_vs_B.csv' pattern): %s", filename))
      next
    }
    
    group_a <- m[2]
    group_b <- m[3]
    groups  <- union(groups, c(group_a, group_b))
    
    df <- read.csv(filepath, stringsAsFactors = FALSE)
    
    missing_cols <- setdiff(c(PADJ_COL, LFC_COL), colnames(df))
    if (length(missing_cols) > 0) {
      stop(sprintf("%s is missing expected column(s): %s",
                   filename, paste(missing_cols, collapse = ", ")))
    }
    
    sig <- df[df[[PADJ_COL]] < PADJ_THRESH, ]
    
    n_up_in_a <- sum(sig[[LFC_COL]] >  LFC_THRESH, na.rm = TRUE)  # A vs B, up in A
    n_up_in_b <- sum(sig[[LFC_COL]] < -LFC_THRESH, na.rm = TRUE)  # A vs B file, down => up in B
    
    results[[length(results) + 1]] <- data.frame(
      file      = filename,
      A         = group_a,
      B         = group_b,
      n_up_in_A = n_up_in_a,
      n_up_in_B = n_up_in_b,
      stringsAsFactors = FALSE
    )
    
    message(sprintf("%s: up in %s = %d, up in %s = %d",
                    filename, group_a, n_up_in_a, group_b, n_up_in_b))
  }
  
  if (length(results) == 0) {
    stop("No files matched the expected 'A_vs_B.csv' naming pattern.")
  }
  
  summary_df <- do.call(rbind, results)
  
  groups <- sort(groups)
  mat <- matrix(0L, nrow = length(groups), ncol = length(groups),
                dimnames = list(groups, groups))
  
  for (i in seq_len(nrow(summary_df))) {
    r <- summary_df[i, ]
    mat[r$A, r$B] <- r$n_up_in_A
    mat[r$B, r$A] <- r$n_up_in_B
  }
  
  # Write matrix to CSV, keeping row names as the first column
  out_df <- data.frame(group = rownames(mat), mat, check.names = FALSE)
  write.csv(out_df, output_csv, row.names = FALSE)
  message(sprintf("\nSaved DE count matrix to: %s", output_csv))
  
  list(matrix = mat, summary = summary_df)
}
# ---- run from command line ----
if (sys.nframe() == 0) {
  args    <- commandArgs(trailingOnly = TRUE)
  in_dir  <- if (length(args) >= 1) args[1] else "."
  out_csv <- if (length(args) >= 2) args[2] else "de_count_matrix.csv"
  
  res <- build_de_matrix(in_dir, out_csv)
  
  cat("\nMatrix (rows = 'up in', columns = 'relative to'):\n")
  print(res$matrix)
}

#### HEATMAP ####
new_colors <- colorRampPalette(c("white", "red")) 
heatmap(res[[1]],
        col = new_colors(10000),
        xlab = "vs", 
        ylab='Up in')

# Convert matrix to dataframe
data_df <- as.data.frame(as.table(res[[1]]))
head(data_df)

# Plot heatmap with values
heatmap_plot <- ggplot(data_df, aes(x = Var1, y = Var2, fill = Freq, label = Freq)) +
  geom_tile(color = "white") + # Create heatmap
  geom_text(color = "black", size = 4) + # Add text labels
  scale_fill_gradient(low = "white", high = "red") + # Set color gradient
  theme_minimal() + # Set theme
  labs(x = "Up in", y = "VS", title = "Sample Heatmap with Values") + # Labels
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Rotate x-axis labels

# Print the heatmap with values
print(heatmap_plot)

library(dplyr)

pattern <- "D3"

data_df2 <- data_df %>%
  dplyr::filter(!(grepl(pattern, Var1) | grepl(pattern, Var2)))

# Plot heatmap with values
heatmap_plot2 <- ggplot(data_df2, aes(x = Var1, y = Var2, fill = Freq, label = Freq)) +
  geom_tile(color = "white") + # Create heatmap
  geom_text(color = "black", size = 4) + # Add text labels
  scale_fill_gradient(low = "white", high = "red") + # Set color gradient
  theme_minimal() + # Set theme
  labs(x = "Up in", y = "VS", title = "Sample Heatmap with Values") + # Labels
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Rotate x-axis labels

# Print the heatmap with values
print(heatmap_plot2)

lineages <- list('EPI|HYPO|missTE','TE|HYPO|missTE','EPI|TE|missTE','EPI|HYPO|TE')
for (i in lineages){ 
  df <- data_df2 %>%
    dplyr::filter(!(grepl(i, Var1) | grepl(i, Var2)))
  print(head(df))
  print(
    ggplot(df, aes(x = Var2, y = Var1, fill = Freq, label = Freq)) +
      geom_tile(color = "white") + # Create heatmap
      geom_text(color = "black", size = 4) + # Add text labels
      scale_fill_gradient(low = "white", high = "red") + # Set color gradient
      theme_minimal() + # Set theme
      labs(x = "VS", y = "UP in", title = "DEGs per celltype") + # Labels
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  )
}

getwd()
test   <- read.csv('D5D_EPI_vs_D5A5_EPI.csv')
head(test)
nrow(subset(test, p_val_adj < 0.05 & avg_log2FC < -0.5))

df <- data_df2[grepl("miss", data_df2$Var1), ]
df <- df[grepl("miss", df$Var2), ]
print(head(df))
print(
  ggplot(df, aes(x = Var2, y = Var1, fill = Freq, label = Freq)) +
    geom_tile(color = "white") + # Create heatmap
    geom_text(color = "black", size = 4) + # Add text labels
    scale_fill_gradient(low = "white", high = "red") + # Set color gradient
    theme_minimal() + # Set theme
    labs(x = "VS", y = "UP in", title = "DEGs per celltype") + # Labels
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
)


#### DEG PLOT ####

Idents(object = PS1) <- "Annotation"
Genes <- read.csv('D5D_EPI_vs_D5A5_EPI.csv')
Genes2 <- subset(Genes, Genes$p_val_adj < 0.05 & avg_log2FC < -0.5 )
DoHeatmap(PS1, features = Genes2$X) + NoLegend()
Genes3 <- subset(Genes, Genes$p_val_adj < 0.05 & avg_log2FC > 0.5 )
DoHeatmap(PS1, features = Genes3$X) + NoLegend()


#### D3 Heatmap ####
files <- list.files(path = "DEG/PairwiseDEG/Sample/DEG_/", pattern = "\\.csv$", full.names = TRUE)
data_list <- list()
for (file in files) {
  data <- read.csv(file)
  data_list[[file]] <- data
}

for (i in data_list){
  print(nrow(i))
}


#test   <- read.csv('DEG/PairwiseDEG/Mannotation/DEG_/D5A3_HYPO_vs_D5A_HYPO.csv')
#head(test)
#nrow(test)


# build_de_matrix.R
#
# Build a pairwise differential-expression count matrix from CSV files
# named like "A_vs_B.csv" (e.g. output of Seurat's FindMarkers).
#
# For each file A_vs_B.csv:
#   - filters rows with p_val_adj < 0.05
#   - counts rows with avg_log2FC >  0.5  -> genes up in A (A vs B)
#   - counts rows with avg_log2FC < -0.5  -> genes up in B (B vs A)
#
# All counts are assembled into a single square matrix where
# matrix[X, Y] = number of significant genes upregulated in X
# relative to Y.
#
# Usage (from the command line):
#   Rscript build_de_matrix.R /path/to/csv_dir de_count_matrix.csv
#
# Or source it and call build_de_matrix() directly from an R session.

suppressPackageStartupMessages({
  library(tools)
})
setwd("C:/Users/u0156799/OneDrive - KU Leuven/ACBI1/PIPseq/PS1/DEG/PairwiseDEG/Sample/DEG_/")
PADJ_COL    <- "p_val_adj"
LFC_COL     <- "avg_log2FC"
PADJ_THRESH <- 0.05
LFC_THRESH  <- 0.5

# Matches "A_vs_B.csv" -> captures "A" and "B" (non-greedy first group,
# handles names that may themselves contain underscores, e.g.
# "WT_ctrl_vs_KO_ctrl.csv")

FILENAME_PATTERN <- "^(.+)_vs_(.+)\\.csv$"
build_de_matrix <- function(input_dir, output_csv = "de_count_matrix.csv") {
  
  csv_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0) {
    stop(sprintf("No .csv files found in %s", input_dir))
  }
  
  groups  <- character(0)
  results <- list()
  
  for (filepath in sort(csv_files)) {
    filename <- basename(filepath)
    m <- regmatches(filename, regexec(FILENAME_PATTERN, filename, ignore.case = TRUE))[[1]]
    
    if (length(m) == 0) {
      message(sprintf("Skipping (doesn't match 'A_vs_B.csv' pattern): %s", filename))
      next
    }
    
    group_a <- m[2]
    group_b <- m[3]
    groups  <- union(groups, c(group_a, group_b))
    
    df <- read.csv(filepath, stringsAsFactors = FALSE)
    
    missing_cols <- setdiff(c(PADJ_COL, LFC_COL), colnames(df))
    if (length(missing_cols) > 0) {
      stop(sprintf("%s is missing expected column(s): %s",
                   filename, paste(missing_cols, collapse = ", ")))
    }
    
    sig <- df[df[[PADJ_COL]] < PADJ_THRESH, ]
    
    n_up_in_a <- sum(sig[[LFC_COL]] >  LFC_THRESH, na.rm = TRUE)  # A vs B, up in A
    n_up_in_b <- sum(sig[[LFC_COL]] < -LFC_THRESH, na.rm = TRUE)  # A vs B file, down => up in B
    
    results[[length(results) + 1]] <- data.frame(
      file      = filename,
      A         = group_a,
      B         = group_b,
      n_up_in_A = n_up_in_a,
      n_up_in_B = n_up_in_b,
      stringsAsFactors = FALSE
    )
    
    message(sprintf("%s: up in %s = %d, up in %s = %d",
                    filename, group_a, n_up_in_a, group_b, n_up_in_b))
  }
  
  if (length(results) == 0) {
    stop("No files matched the expected 'A_vs_B.csv' naming pattern.")
  }
  
  summary_df <- do.call(rbind, results)
  
  groups <- sort(groups)
  mat <- matrix(0L, nrow = length(groups), ncol = length(groups),
                dimnames = list(groups, groups))
  
  for (i in seq_len(nrow(summary_df))) {
    r <- summary_df[i, ]
    mat[r$A, r$B] <- r$n_up_in_A
    mat[r$B, r$A] <- r$n_up_in_B
  }
  
  # Write matrix to CSV, keeping row names as the first column
  out_df <- data.frame(group = rownames(mat), mat, check.names = FALSE)
  write.csv(out_df, output_csv, row.names = FALSE)
  message(sprintf("\nSaved DE count matrix to: %s", output_csv))
  
  list(matrix = mat, summary = summary_df)
}
# ---- run from command line ----
if (sys.nframe() == 0) {
  args    <- commandArgs(trailingOnly = TRUE)
  in_dir  <- if (length(args) >= 1) args[1] else "."
  out_csv <- if (length(args) >= 2) args[2] else "de_count_matrix.csv"
  
  res <- build_de_matrix(in_dir, out_csv)
  
  cat("\nMatrix (rows = 'up in', columns = 'relative to'):\n")
  print(res$matrix)
}

#### HEATMAP ####
new_colors <- colorRampPalette(c("white", "red")) 
heatmap(res[[1]],
        col = new_colors(10000),
        xlab = "vs", 
        ylab='Up in')

# Convert matrix to dataframe
data_df <- as.data.frame(as.table(res[[1]]))
head(data_df)

# Plot heatmap with values
heatmap_plot <- ggplot(data_df, aes(x = Var2, y = Var1, fill = Freq, label = Freq)) +
  geom_tile(color = "white") + # Create heatmap
  geom_text(color = "black", size = 4) + # Add text labels
  scale_fill_gradient(low = "white", high = "red") + # Set color gradient
  theme_minimal() + # Set theme
  labs(x = "VS", y = "Up in", title = "Sample Heatmap with Values") + # Labels
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Rotate x-axis labels

# Print the heatmap with values
print(heatmap_plot)

library(dplyr)

pattern <- "D5"

data_df2 <- data_df %>%
  dplyr::filter(!(grepl(pattern, Var1) | grepl(pattern, Var2)))

# Plot heatmap with values
heatmap_plot2 <- ggplot(data_df2, aes(x = Var2, y = Var1, fill = Freq, label = Freq)) +
  geom_tile(color = "white") + # Create heatmap
  geom_text(color = "black", size = 4) + # Add text labels
  scale_fill_gradient(low = "white", high = "red") + # Set color gradient
  theme_minimal() + # Set theme
  labs(x = "VS", y = "Up in", title = "Sample Heatmap with Values") + # Labels
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Rotate x-axis labels

# Print the heatmap with values
print(heatmap_plot2)

pattern2 <- "D3"

data_df3 <- data_df %>%
  dplyr::filter(!(grepl(pattern2, Var1) | grepl(pattern2, Var2)))

# Plot heatmap with values
heatmap_plot3 <- ggplot(data_df3, aes(x = Var2, y = Var1, fill = Freq, label = Freq)) +
  geom_tile(color = "white") + # Create heatmap
  geom_text(color = "black", size = 4) + # Add text labels
  scale_fill_gradient(low = "white", high = "red") + # Set color gradient
  theme_minimal() + # Set theme
  labs(x = "VS", y = "Up in", title = "Sample Heatmap with Values") + # Labels
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Rotate x-axis labels

# Print the heatmap with values
print(heatmap_plot3)
