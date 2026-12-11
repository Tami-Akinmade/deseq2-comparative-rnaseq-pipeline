


library(tidyverse)
library(dplyr)
library(readr)
library(magrittr)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)
library(gridExtra)

args <- commandArgs(trailingOnly = TRUE) 

if(length(args)< 2){   
  stop(print("Two TSV files must be supplied!"))
}

ifelse(!dir.exists("DESeq_Counts_Results"), dir.create("DESeq_Counts_Results", showWarnings = FALSE), "Folder exists already") 


if (file.exists(args[1])) {
  print("File exist")
  }else {
  stop("File does not exist") 
}

tryCatch( 
  {
    file_1_DeSeq<-read.delim(args[1] ,sep="\t", header = TRUE)
    print("File Exists")
  },
error = function(msg) {  
    stop(" Error : File does not exist. Could not read data from directory")
})



if (file.exists(args[2])) {
  print("file exist")
}else {
    stop("File does not exist")
}
  
tryCatch(
  {
    file_2_DeSeq <- read.delim(args[2] , sep= "\t", header = TRUE)
    print("File Exist")
  },
error = function(msg) {
    stop("Error : File does not exist. Could not read data from directory")
})
 


file_1_DeSeq <- suppressWarnings(transform( 
                          file_1_DeSeq,        
                          baseMean = as.numeric(baseMean),
                          log2FoldChange = as.numeric(log2FoldChange),
                          lfcSE = as.numeric(lfcSE),
                          pvalue = as.numeric(pvalue),
                          padj = as.numeric(padj)
                        ))
file_2_DeSeq <- suppressWarnings(transform( 
                          file_2_DeSeq,        
                          baseMean = as.numeric(baseMean),
                          log2FoldChange = as.numeric(log2FoldChange),
                          lfcSE = as.numeric(lfcSE),
                          pvalue = as.numeric(pvalue),
                          padj = as.numeric(padj)
                        ))

file_1_DeSeq[sapply(file_1_DeSeq, is.infinite)] <- NA 


file_2_DeSeq[sapply(file_2_DeSeq, is.infinite)] <- NA 



sapply(file_1_DeSeq, function(x) sum(is.na(x))) 
sapply(file_2_DeSeq, function(x) sum(is.na(x)))

file_1_DeSeq_new <- na.omit(file_1_DeSeq) 
file_2_DeSeq_new <- na.omit(file_2_DeSeq)

message("NA values have been removed")

if(nrow(file_1_DeSeq_new) <= 1){   
  stop("Error : dataframe length needs to be more than 1")
}

if(nrow(file_2_DeSeq_new) <= 1){
  stop("Error : dataframe length needs to be more than 1")
}


file_1_summary <- file_1_DeSeq_new %>%
      summarise(mean_baseMean = mean(baseMean, na.rm = TRUE),
            mean_log2FC =mean(log2FoldChange, na.rm =TRUE),
            mean_pvalue = mean(pvalue, na.rm =TRUE),
            mean_padj = mean(padj, na.rm = TRUE),
            median_log2FC = median(log2FoldChange, na.rm = TRUE),
            median_baseMean = median(baseMean, na.rm = TRUE),
            median_pvalue = median(pvalue, na.rm = TRUE),
            median_padj = median(padj, na.rm = TRUE),
            sd_baseMean = sd(baseMean, na.rm = TRUE),
            sd_pvalue = sd(pvalue, na.rm =TRUE),
            sd_log2FC = sd(log2FoldChange, na.rm = TRUE),
            sd_padj = sd(padj, na.rm = TRUE),
            min_log2FC = min(log2FoldChange, na.rm = TRUE),
            min_baseMean = min(baseMean, na.rm = TRUE),
            min_padj = min(padj, na.rm = TRUE),
            min_pvalue = min(pvalue, na.rm = TRUE),
            max_log2FC = max(log2FoldChange, na.rm = TRUE),
            max_baseMean = max(baseMean, na.rm = TRUE),
            max_padj = max(padj, na.rm = TRUE),
            max_pvalue = max(pvalue, na.rm = TRUE))

file_2_summary <- file_2_DeSeq_new %>%
  summarise(mean_baseMean = mean(baseMean, na.rm = TRUE),
            mean_log2FC =mean(log2FoldChange, na.rm =TRUE),
            mean_pvalue = mean(pvalue, na.rm =TRUE),
            mean_padj = mean(padj, na.rm = TRUE),
            median_log2FC = median(log2FoldChange, na.rm = TRUE),
            median_baseMean = median(baseMean, na.rm = TRUE),
            median_pvalue = median(pvalue, na.rm = TRUE),
            median_padj = median(padj, na.rm = TRUE),
            sd_baseMean = sd(baseMean, na.rm = TRUE),
            sd_pvalue = sd(pvalue, na.rm =TRUE),
            sd_log2FC = sd(log2FoldChange, na.rm = TRUE),
            sd_padj = sd(padj, na.rm = TRUE),
            min_log2FC = min(log2FoldChange, na.rm = TRUE),
            min_baseMean = min(baseMean, na.rm = TRUE),
            min_padj = min(padj, na.rm = TRUE),
            min_pvalue = min(pvalue, na.rm = TRUE),
            max_log2FC = max(log2FoldChange, na.rm = TRUE),
            max_baseMean = max(baseMean, na.rm = TRUE),
            max_padj = max(padj, na.rm = TRUE),
            max_pvalue = max(pvalue, na.rm = TRUE))
           
write.csv(file_1_summary, "DESeq_Counts_Results/file_1_summary.csv", row.names = FALSE)
write.csv(file_2_summary, "DESeq_Counts_Results/file_2_summary.csv", row.names = FALSE)


file_1_DeSeq_genestatus <- file_1_DeSeq_new %>%  
            mutate(Gene_Status = case_when(padj < 0.05 & log2FoldChange > 1 ~ "Upregulated", 
                                           padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
                                           TRUE ~ "Not Significant" 
                                            ))


file_2_DeSeq_genestatus <- file_2_DeSeq_new %>%  
           mutate(Gene_Status = case_when(padj < 0.05 & log2FoldChange > 1 ~ "Upregulated",
                                          padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
                                          TRUE ~ "Not Significant"
                                          ))


file_1_DeSeq_counts <- as_tibble(count(file_1_DeSeq_genestatus, Gene_Status)) 
file_2_DeSeq_counts <- as_tibble(count(file_2_DeSeq_genestatus, Gene_Status))


write.csv(file_1_DeSeq_counts, "DESeq_Counts_Results/file_1_DeSeq_counts.csv", row.names = FALSE) 
write.csv(file_2_DeSeq_counts, "DESeq_Counts_Results/file_2_DeSeq_counts.csv", row.names = FALSE)



tryCatch({
  histogram_file_1 <- ggplot(file_1_DeSeq_genestatus, aes(x = pvalue)) +
  geom_histogram(binwidth = 0.04, fill = "Royalblue", boundary = 0) +
  labs(x = "P-value", y = "Counts") +
  ggtitle("Histogram of DESeq2 pvalue distributions in File 1") +
  theme_minimal() 
pdf(file = "DESeq_Counts_Results/histogram_file_1.pdf", width = 8, height = 12)
print(histogram_file_1)
dev.off()
}, error = function(msg) {
  warning("Could not generate histogram_file_1")
})

tryCatch({
  histogram_file_2 <- ggplot(file_2_DeSeq_genestatus, aes(x = pvalue)) +
  geom_histogram(binwidth = 0.04, fill = "Royalblue", boundary = 0) +
  labs(x = "P-value", y = "Counts") +
  ggtitle("Histogram of DESeq2 pvalue distributions in File 2") +
  theme_minimal() 
pdf(file = "DESeq_Counts_Results/histogram_file_2.pdf", width = 8, height = 12)
print(histogram_file_2)
dev.off()
}, error = function(msg) {
  warning("Could not generate histogram_file_2")
})

Sig_file_1 <- file_1_DeSeq_genestatus %>% 
      filter(Gene_Status != "Not Significant")
Sig_file_2 <- file_2_DeSeq_genestatus %>% 
      filter(Gene_Status != "Not Significant")

arranged_Sig_file1 <- Sig_file_1 %>% 
  arrange(padj)
write.csv(arranged_Sig_file1, "DESeq_Counts_Results/arranged_Sig_file1.csv", row.names = FALSE)

arranged_Sig_file2 <- Sig_file_2 %>%
  arrange(padj)
write.csv(arranged_Sig_file2, "DESeq_Counts_Results/arranged_Sig_file2.csv", row.names = FALSE)



Sig_file_1$gene_id <- as.character(Sig_file_1$gene_id)  


Sig_file_2$gene_id <- as.character(Sig_file_2$gene_id)


overlapping_sig_genes <- merge(Sig_file_1, Sig_file_2, by = "gene_id", all = FALSE, suffixes = c("_file_1", "_file_2")) # know if there are overlapping gene ID and merge using gene ID

if (nrow(overlapping_sig_genes)<= 1){
  warning(cat("Error : dataframe length needs to be more than 1 .\nNo overlapping genes identified", "\n")) 
  }

write.csv(overlapping_sig_genes, "DESeq_Counts_Results/overlapping_sig_genes.csv", row.names = FALSE) 

file_1_Volcanoplot_genestatus <- ggplot(data = file_1_DeSeq_genestatus, aes(x = log2FoldChange, y = -log10(padj), color = Gene_Status)) +
  geom_vline(xintercept = c(-1, 1), col = "gray", linetype = 'dashed') +  
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') + 
  geom_point(alpha = 0.4, size = 2) +
  scale_color_manual(values = c("#00AFBB", "grey", "#FFDB6D"), 
                     labels = c("Downregulated", "Not Significant", "Upregulated")) +
  coord_cartesian(ylim = c(0, 25), xlim = c(-10, 10)) + 
  labs(color = "Gene Status", 
       x = expression("log"[2]*"FoldChange"),
       y = expression("-log"[10]*"padj")) +
  scale_x_continuous(breaks = seq(-10, 10,2)) + 
  theme_classic() + 
              theme(
                axis.title.y = element_text(face ="bold", margin = margin(0,20,0,0),color = 'black'),
                axis.title.x = element_text(hjust = 0.5, face ="bold", margin = margin(20,0,0,0), size = rel(1.1), color = 'black'),
                plot.title = element_text(hjust = 0.5)
                ) +
  ggtitle("Differential Gene Expression: Condition 1")
  

pdf(file = "DESeq_Counts_Results/file_1_Volcanoplot_genestatus.pdf", width = 8, height = 12)
print(file_1_Volcanoplot_genestatus) 
dev.off() 

file_2_Volcanoplot_genestatus <- ggplot(data = file_2_DeSeq_genestatus, aes(x = log2FoldChange, y = -log10(padj), color = Gene_Status)) +
  geom_vline(xintercept = c(-1, 1), col = "gray", linetype = 'dashed') + 
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') + 
  geom_point(alpha = 0.4, size = 2) +
  scale_color_manual(values = c("#00AFBB", "grey", "#FFDB6D"), 
                     labels = c("Downregulated", "Not Significant", "Upregulated")) +
  coord_cartesian(ylim = c(0, 25), xlim = c(-10, 10)) +
  labs(color = "Gene Status", 
       x = expression("log"[2]*"FoldChange"),  
       y = expression("-log"[10]*"padj")) + 
  scale_x_continuous(breaks = seq(-10, 10,2)) + 
  theme_classic() + 
            theme(
              axis.title.y = element_text(face ="bold", margin = margin(0,20,0,0),color = 'black'),
              axis.title.x = element_text(hjust = 0.5, face ="bold", margin = margin(20,0,0,0), size = rel(1.1), color = 'black'),
              plot.title = element_text(hjust = 0.5)
            ) +
  ggtitle("Differential Gene Expression: Condition 2")

pdf(file = "DESeq_Counts_Results/file_2_Volcanoplot_genestatus.pdf", width = 8, height = 12)
print(file_2_Volcanoplot_genestatus)
dev.off() 



MA_plot_file1 <- ggplot(file_1_DeSeq_genestatus, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
  geom_point(aes(color = Gene_Status), alpha = 0.4, size = 0.8) +
  coord_cartesian(ylim = c(-10, 10)) +  
  scale_color_manual(values = c("Upregulated" = "orange", "Downregulated" = "violet", "Not Significant" = "gray60")) +
  geom_hline(yintercept = 0, color = "darkblue", linetype = "dashed", linewidth = 1) +
  labs(title = "MA Plot of differential expressed genes - File 1",
       x = expression(log[10]~"Mean Normalised Count"),
       y = expression(log[2]~"FoldChange")) +
  theme_classic() +
  theme(legend.position = "right")

tryCatch({
  pdf(file = "DESeq_Counts_Results/MA_plot_file1.pdf", width = 8, height = 12)
print(MA_plot_file1)
dev.off()
}, error = function(msg) {
  warning("Could not generate MA_plot_file1")
})

MA_plot_file2 <- ggplot(file_2_DeSeq_genestatus, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
  geom_point(aes(color = Gene_Status), alpha = 0.4, size = 0.8) +
  scale_color_manual(values = c("Upregulated" = "orange", "Downregulated" = "violet", "Not Significant" = "gray60")) +
  coord_cartesian(ylim = c(-10, 10)) + 
  geom_hline(yintercept = 0, color = "darkblue", linetype = "dashed", linewidth = 1) +
  labs(title = "MA Plot of differential expressed genes - File 2",
       x = expression(log[10]~"Mean Normalised Count"),
       y = expression(log[2]~"FoldChange"))+
  theme_classic() +
  theme(legend.position = "right")
tryCatch({
  pdf(file = "DESeq_Counts_Results/MA_plot_file2.pdf", width = 8, height = 12)
print(MA_plot_file2)
dev.off()
 }, error = function(msg) {
  warning("Could not generate MA_plot_file2") 
 })



genes_top20 <- overlapping_sig_genes |>
  slice_min(tibble(padj_file_1, padj_file_2), n = 20, with_ties = FALSE) 
  


filtered_genestop20 <- genes_top20 %>% 
  select(gene_id, log2FoldChange_file_1, log2FoldChange_file_2)

filtered_genestop20 <- column_to_rownames(filtered_genestop20, var = "gene_id") 
filtered_genestop20 <- as.matrix(filtered_genestop20) 


tryCatch({
  DEG_heatmap <- pheatmap(filtered_genestop20,
                        main = "Heatmap of Top 20 DEGs",
                        cluster_rows = TRUE, cluster_cols = FALSE, 
                        clustering_distance_rows = "euclidean",  
                        clustering_method = "ward.D",
                        fontsize_row = 7, 
                        fontsize_col = 6, 
                        angle_col = 45, 
                        number_color = "black",
                        breaks = seq(-5, 5, length.out = 11),
                        col = brewer.pal(10, "RdYlGn"), 
                        legend = TRUE, 
                        )
pdf(file = "DESeq_Counts_Results/DEG_heatmap.pdf", width = 8, height = 12)
print(DEG_heatmap)
dev.off()
   }, error = function(msg) {
  warning("Could not generate DEG_heatmap") 
  })


Merged_all_genes <- merge(file_1_DeSeq_genestatus, file_2_DeSeq_genestatus, by = "gene_id", all = TRUE, suffixes = c("_file_1", "_file_2"))


Merged_all_genes2 <- Merged_all_genes %>%  
  mutate(Gene_Status_in_both_files = case_when(Gene_Status_file_1 != "Not Significant" & Gene_Status_file_2 != "Not Significant" ~ "Significant in both",
                                               Gene_Status_file_1 != "Not Significant" ~ "Significant in File 1", 
                                               Gene_Status_file_2 != "Not Significant" ~ "Significant in File 2", 
                                               TRUE ~ "Not Significant" 
  ))


comparison_scatterplot <- ggplot(data = Merged_all_genes2, aes(x = log2FoldChange_file_1, y = log2FoldChange_file_2, color = Gene_Status_in_both_files)) + 
  geom_point(alpha = 0.3, size = 2) + 
  geom_vline(xintercept = 0, col = "black", linetype = 'dashed') + 
  geom_hline(yintercept = 0, col = "black", linetype = 'dashed') + 
  coord_cartesian(xlim = c(-10, 10), ylim = c(-10, 10)) + 
  scale_color_manual(values = c("Significant in both" = "#00AFBB", "Significant in File 1" = "orange", "Significant in File 2" = "red"  , "Not Significant" = "grey")) + 
      labs(x = "log2FoldChange_file_1",
       y = "log2FoldChange_file_2") +
  theme_classic() +
  ggtitle("Comparison of Log2 Fold Changes Across Both Conditions")
  
pdf(file = "DESeq_Counts_Results/comparison_scatterplot.pdf", width = 8, height = 12)
print(comparison_scatterplot) 
dev.off() 
  