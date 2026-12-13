# if (!require(sccomp)){BiocManager::install("sccomp")}
# 
# devtools::install_github("MangiolaLaboratory/sccomp")
# BiocManager::install("sccomp")
# 
# require(cmdstanr)
# # Step 3
# cmdstanr::check_cmdstan_toolchain(fix = TRUE) # Just checking system setting
# cmdstanr::install_cmdstan()

#-------------sccomp_analysis------------------------#
library(Seurat)
library(dplyr)
library(sccomp)
library(ggplot2)
library(forcats)
library(tidyr)
sce = readRDS("./mseu1.rds")
count = attr(sce@assays[["RNA"]],"layers")$counts

t = attr(sce@assays[["RNA"]],"cells")
colnames(count) = rownames(t@.Data)

n = attr(sce@assays[["RNA"]],"features")
rownames(count) = rownames(n@.Data)

sce_v4 = CreateSeuratObject(counts = count,meta.data = sce@meta.data)

sce_obj = sce_v4


sce_obj$type = sce_obj$Group
sce_obj$sample = sce_obj$Sample
sce_obj$cell_group = sce_obj$Celltype

#-----------------------------------------------------------------------------#

sccomp_result = 
  sce_obj |>
  sccomp_glm( 
    formula_composition = ~ type, 
    .sample =  sample, 
    .cell_group = cell_group, 
    cores = 1 
  )


dir.create("Result")

write.csv(sccomp_result[, - ncol(sccomp_result)],"./Result/sccomp_result.csv")
saveRDS(sccomp_result,"./Result/sccomp_result.rds")


p = sccomp::plot_summary(sccomp_result,significance_threshold = 0.05)
p$boxplot
ggsave("./Result/boxplot_sccomp.pdf",width = 7,height = 6)
ggsave("./Result/boxplot_sccomp.png",width = 7,height = 6)


patchwork::wrap_plots(p$credible_intervals_1D)
ggsave("./Result/credible_intervals_1D_sccomp.pdf",width = 7,height = 6)
ggsave("./Result/credible_intervals_1D_sccomp.png",width = 7,height = 6)


patchwork::wrap_plots(p$credible_intervals_2D)
ggsave("./Result/credible_intervals_2D_sccomp.pdf",width = 7,height = 6)
ggsave("./Result/credible_intervals_2D_sccomp.png",width = 7,height = 6)



compare = sccomp::test_contrasts(sccomp_result)
write.csv(compare[, - ncol(compare)],"./Result/sccomp_compare_result.csv")
saveRDS(compare,"./Result/sccomp_compare_result.rds")

predict_result = sccomp_predict(sccomp_result)

replicate_result = sccomp::sccomp_replicate(sccomp_result)

write.csv(predict_result,"./Result/predict_result.csv")
write.csv(replicate_result,"./Result/replicate_result.csv")


#---------------------Visualization-------------------------------------#
# 
library(reshape2)
library(tidyverse)

data = predict_result[,1:3]
data = as.data.frame(data)
names(data) = c("Celltype","Group","Freq")


colors <- c("Macrophage" = "#D897D8",
            "T cells" = "#F68A3E",
            "Microglia" = "#E0463C",
            "B cells" = "#F1C232",
            "Astrocytes" = "#8BB6E0",
            "Ependymal cells" = "#EA7389",
            "Oligodendrocyte" = "#4169E1",
            "Dendritic cells" = "#8C9C10",
            "Percyte" = "#8A3F23",
            "Endothelial cells" = "#5ABB99",
            "Neutrophils" ="#DBAA77")

data$Celltype = factor(data$Celltype,levels = names(colors))
col = as.vector(colors)

ggplot(data,mapping = aes(Group,Freq,fill = Celltype))+geom_bar(stat='identity',position='fill') +labs(x = 'Group',y = 'Frequnency') +
  theme(axis.title =element_text(size = 16),axis.text =element_text(size = 14, color = 'black'))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + theme_bw() + scale_fill_manual(values = col)

ggsave("./Result/sccomp_barplot_predict.pdf",width = 8,height = 8.5)
ggsave("./Result/sccomp_barplot_predict.png",width = 8,height = 8.5)

data_wid = reshape2::dcast(data,formula = Group ~ Celltype)
data_wid = column_to_rownames(data_wid,var = "Group")

pheatmap::pheatmap(data_wid,cellwidth = 40,cellheight = 40,cluster_cols  = F,cluster_rows = F,angle_col = 45)
export::graph2pdf(file = "./Result//sccomp_pheatmap_predict.pdf",width = 8.5,height = 8)
export::graph2pdf(file = "./Result//sccomp_pheatmap_predict.png",width = 8.5,height = 8)

write.table(data_wid,"./Result/sccomp_predict_result.txt")

#------------------------------------------------------------------------------#
# 
library(reshape2)
library(tidyverse)


data = replicate_result[,1:3]

data = as.data.frame(data)
names(data) = c("Celltype","Group","Freq")


colors <- c("Macrophage" = "#D897D8",
            "T cells" = "#F68A3E",
            "Microglia" = "#E0463C",
            "B cells" = "#F1C232",
            "Astrocytes" = "#8BB6E0",
            "Ependymal cells" = "#EA7389",
            "Oligodendrocyte" = "#4169E1",
            "Dendritic cells" = "#8C9C10",
            "Percyte" = "#8A3F23",
            "Endothelial cells" = "#5ABB99",
            "Neutrophils" ="#DBAA77")

data$Celltype = factor(data$Celltype,levels = names(colors))
col = as.vector(colors)

ggplot(data,mapping = aes(Group,Freq,fill = Celltype))+geom_bar(stat='identity',position='fill') +labs(x = 'Group',y = 'Frequnency') +
  theme(axis.title =element_text(size = 16),axis.text =element_text(size = 14, color = 'black'))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + theme_bw() + scale_fill_manual(values = col)

ggsave("./Result/sccomp_barplot_replicate.pdf",width = 8,height = 8.5)
ggsave("./Result/sccomp_barplot_replicate.png",width = 8,height = 8.5)

data_wid = reshape2::dcast(data,formula = Group ~ Celltype)
data_wid = column_to_rownames(data_wid,var = "Group")

pheatmap::pheatmap(data_wid,cellwidth = 40,cellheight = 40,cluster_cols  = F,cluster_rows = F,angle_col = 45)
export::graph2pdf(file = "./Result//sccomp_pheatmap_replicate.pdf",width = 8.5,height = 8)
export::graph2pdf(file = "./Result//sccomp_pheatmap_replicate.png",width = 8.5,height = 8)

write.table(data_wid,"./Result/sccomp_replicate_result.txt")

data = replicate_result[,c(1,2,4)]

data = as.data.frame(data)

names(data) = c("Celltype","Group","count")
data$Celltype = factor(data$Celltype,levels = names(colors))
#

data_wid = reshape2::dcast(data,formula = Group ~ Celltype)
data_wid = column_to_rownames(data_wid,var = "Group")

write.csv(data_wid,"./Result/sccomp_replicate_count_result.csv")
