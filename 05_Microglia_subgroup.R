
Microglia_mseu <- subset(mseu, subset = Celltype == "Microglia")
Microglia_mseu <- NormalizeData(Microglia_mseu) 
Microglia_mseu <- FindVariableFeatures(Microglia_mseu)
Microglia_mseu <- ScaleData(Microglia_mseu)
Microglia_mseu <- RunPCA(Microglia_mseu) 
ElbowPlot(Microglia_mseu, ndims = 50)
pdf("Microglia_pca_plot.pdf", width=8, height=6)
DimPlot(Microglia_mseu, reduction = "pca")
dev.off()

stdev <- Microglia_mseu@reductions$pca@stdev
var <- stdev^2
EndVar = 0
for(i in 1:length(var)){
  total <- sum(var)
  numerator <- sum(var[1:i])
  expvar <- numerator/total
  if(EndVar == 0){
    if(expvar > 0.9){
      EndVar <- EndVar + 1
      PCNum <- i
    }
  }
}
PCNum #35
sum(var[1:35])/ sum(var)

Microglia_mseu <- FindNeighbors(Microglia_mseu, reduction = "pca", dims = 1:35)#
Microglia_mseu <- FindClusters(Microglia_mseu, resolution = 0.5, cluster.name = "res0.5_clusters")
Microglia_mseu <- RunUMAP(Microglia_mseu, reduction = "pca", dims = 1:35, reduction.name = "pca.umap")

seq = seq(0.1,1,by=0.1)
pdf("Mouse_Microglia.pca.res0.1-1.clusters.pdf")
for (res in seq) {
  Microglia_mseu = FindClusters(Microglia_mseu,resolution = res, cluster.name =paste0("res", res, "_clusters"))
  print(DimPlot(Microglia_mseu,reduction="pca.umap",group.by=paste0("res", res, "_clusters"),label=T))
}
dev.off()#

Microglia_mseu <- JoinLayers(Microglia_mseu)
Microglia_mseu <- FindClusters(Microglia_mseu, resolution = 0.3, cluster.name = "res0.3_clusters")
Microglia_mseu.markers <- FindAllMarkers(Microglia_mseu, only.pos = TRUE)
write.csv(Microglia_mseu.markers,file="Microglia_mseu.pca.res0.3.markers.csv")
saveRDS(Microglia_mseu,file="Microglia_mseu.rds")

celltypes <- as.character(Microglia_mseu$res0.3_clusters)
celltypes[celltypes %in% c(0)] <- "Homeostatic"
celltypes[celltypes %in% c(1)] <- "DAM"
celltypes[celltypes %in% c(2)] <- "Post-stress regulatory"
celltypes[celltypes %in% c(3,4,6)] <- "Proliferating"
celltypes[celltypes %in% c(5)] <- "Interferon production"

Microglia_mseu$Celltype <- celltypes
saveRDS(Microglia_mseu,file="Microglia_mseu.rds")
saveRDS(Microglia_mseu,file="Microglia_mseu.pca.seu.rds")

library(Seurat)
DimPlot(Microglia_mseu,reduction="pca.umap",group.by="Celltype",label=T,shuffle=TRUE)
DimPlot(Microglia_mseu,reduction="pca.umap",group.by="Celltype",split.by = "Group",repel = TRUE,shuffle=TRUE)
DimPlot(Microglia_mseu,reduction="pca.umap",cols=pal_igv()(length(unique(mseu$Celltype))),split.by = "Group",group.by="Celltype",shuffle=TRUE)
DimPlot(Microglia_mseu,reduction="pca.umap",group.by="res0.3_clusters",split.by = "Group",label=T)

library(tidydr)
library(ggplot2)
p <- DimPlot(Microglia_mseu, 
             reduction = "pca.umap",
             group.by = "Group",
             #label = T,
             shuffle = TRUE,
             pt.size = 2,
             alpha = 0.8,
             cols = c("con" = "#5E93CB", "thr" = "#F08E64"))+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())
p

library(ggsci)
MG_colors <- c("DAM" = "#F16165",
               "Homeostatic" = "#255FA7",
               "Proliferating" = "#FAAF76",
               "Post-stress regulatory" = "#38823E",
               "Interferon production" = "#6B6B6B")

DimPlot(Microglia_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = MG_colors,
        pt.size = 1.2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())  

features <- unique(c("Selplg", "P2ry12", "Tmem119",
                     "Lilrb4a", "Cst7", "Lgals3",
                     "Gadd45b", "Icam1", "Hes1",
                     "Ifit3b", "Ifit1", "Ifit3",
                     "Rpl41","Cdca8", "Top2a"
))

plot <- DotPlot(Microglia_mseu, 
                features = features, 
                group.by = "Celltype") +
  scale_color_gradient(low = "#4169E1", high = "#F68A3E") +
  scale_y_discrete(limits = c( "Proliferating", "Interferon production",
                               "Post-stress regulatory","DAM","Homeostatic")) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    axis.ticks = element_blank(),  # 隐藏刻度线
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    legend.position = "right"
  )
ggsave("dotplot_update.pdf", plot = plot, width = 12, height = 6, units = "in")

cluster_counts <- table(Microglia_mseu$res0.3_clusters)
cluster_proportions <- cluster_counts / sum(cluster_counts)
cell_counts_group <- table(Microglia_mseu$res0.3_clusters, Microglia_mseu$Group)
print(cell_counts_group)

cluster_proportions <- prop.table(cell_counts_group, margin = 2)
print(cluster_proportions)  

Microglia_con_mseu <- subset(Microglia_mseu, subset = Group == "con")
DimPlot(Microglia_con_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = MG_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()   


Microglia_con_mseu$Celltype <- celltypes
celltype_counts<-table(Microglia_con_mseu$Celltype)
celltype_proportions<-celltype_counts/sum(celltype_counts)
celltype_proportions
write.csv(celltype_proportions, file="MG_con_celltype.proportions.csv")
celltype_group<-table(Microglia_con_mseu$Celltype, Microglia_con_mseu$Group)
print(celltype_group)

MG_colors <- c("DAM" = "#F16165",
               "Homeostatic" = "#255FA7",
               "Proliferating" = "#FAAF76",
               "Post-stress regulatory" = "#38823E",
               "Interferon production" = "#6B6B6B")
ratio <- c(0.74352941, 
           0.08117647, 
           0.11176471, 
           0.01647059, 
           0.04705882) 
sub_MG <- c("DAM",
            "Homeostatic",
            "Proliferating",
            "Post-stress regulatory",
            "Interferon production"
)
par(pin=c(1,2))
pie(ratio,labels = "",
    radius = 1.0,clockwise = T,
    col = MG_colors,
    cex = 0.6, 
    main = "con")

Microglia_thr_mseu <- subset(Microglia_mseu, subset = Group == "thr")
DimPlot(Microglia_thr_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = MG_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()  

Microglia_thr_mseu$Celltype <- celltypes
celltype_counts<-table(Microglia_thr_mseu$Celltype)
celltype_proportions<-celltype_counts/sum(celltype_counts)
celltype_proportions
write.csv(celltype_proportions, file="MG_thr_celltype.proportions.csv")

celltype_group<-table(Microglia_thr_mseu$Celltype, Microglia_thr_mseu$Group)
print(celltype_group)

MG_colors <- c("DAM" = "#F16165",
               "Homeostatic" = "#255FA7",
               "Proliferating" = "#FAAF76",
               "Post-stress regulatory" = "#38823E",
               "Interferon production" = "#6B6B6B")
ratio <- c(0.21603506,
           0.52668213,
           0.10956432, 
           0.11626708, 
           0.03145141)
sub_MG <- c("DAM",
            "Homeostatic",
            "Proliferating ",
            "Post-stress regulatory",
            "Interferon production" )
par(pin=c(1,2))
pie(ratio,labels = "",
    radius = 1.0,clockwise = T,
    col = MG_colors,
    cex = 0.6, 
    main = "gly")

#--------------------------------MG_DEG_analysis-----------------------------------------
library(Seurat)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)

mseu1@meta.data$Group_cell <- paste(mseu1@meta.data$orig.ident,mseu1@meta.data$Celltype,sep="_")
Idents(mseu1) <- mseu1@meta.data$Group_cell

cluster.de.markers <- FindMarkers(mseu1, ident.1 ="thr1_Microglia", 
                                  ident.2 ="con1_Microglia", 
                                  only.pos = F,
                                  min.pct = 0.3, 
                                  min.diff.pct = 0.09,
                                  test.use = "wilcox",
                                  logfc.threshold = 0)

write.table(cluster.de.markers, file = paste(".\\Microglia_DEG_thrvscon.txt",sep=""), sep = "\t", quote = FALSE)

library(tibble)
library(dplyr)
Microglia_DEG <- read.table(".\\Microglia_DEG_thrvscon.txt", header=T, sep="\t")
head(Microglia_DEG)
data <- 
  Microglia_DEG %>% 
  mutate(change = case_when(
    p_val_adj < 0.05 & avg_log2FC >= 1 ~ "Up",
    p_val_adj < 0.05 & avg_log2FC <= -1 ~ "Down",
    p_val_adj < 0.05 & avg_log2FC > -1 & avg_log2FC < 1 ~ "No change",  
    TRUE ~ "No significant"                              
  ) %>% as.factor()) %>% 
  rownames_to_column('gene')
data_significant <- data %>% filter(p_val_adj < 0.05)
write.csv(data,"./Microglia_DEG_1.csv")
table(data$change)  


library(ggplot2)
library(ggrepel)
custom_colors <- c(
  "Up" = "#9467BD",    
  "Down" = "#2B579A",  
  "No change" = "grey70"
)

p <- ggplot(data_significant,
            aes(avg_log2FC, -log10(p_val_adj))) +
  geom_hline(yintercept = -log10(0.05), 
             linetype = "dashed", 
             color = "grey70",
             linewidth = 0.5) +
  geom_vline(xintercept = c(-1, 1), 
             linetype = "dashed", 
             color = "grey70",
             linewidth = 0.5) +
  
  geom_point(data = subset(data_significant, change == "No change"),
             aes(color = change),
             size = 4,
             alpha = 0.7) +
  geom_point(data = subset(data_significant, change %in% c("Up", "Down")),
             aes(color = change),
             size = 4,
             alpha = 0.7) +
  
  
  scale_color_manual(values = custom_colors) +
  
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",    
    plot.title = element_text(size = 14, 
                              face = "bold", 
                              hjust = 0.5),
    axis.title = element_text(size = 14, 
                              face = "bold"),
    axis.text = element_text(size = 10),
    plot.margin = margin(20, 20, 20, 20),
    axis.line = element_line(linewidth = 0.8, colour = "black")
  ) +
  coord_cartesian(
    xlim = c(min(data$avg_log2FC)-0.5, 
             max(data$avg_log2FC)+0.5),
    expand = TRUE
  ) +
  labs(
    x = "log2(Fold Change)",
    y = "-log10(Adjusted P-value)"
  )
p
ggsave("Microglia_DEG_volcano_plot_logfc1_no_label.pdf", p, 
       width = 8, height = 6, 
       dpi = 300)

##up geneGO
deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC >1 ),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "Microglia"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)
eG <- simplify(eG,cutoff=0.7,by="p.adjust",select_fun=min) 

eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\Microglia_DEG_GO_thrvscon_up.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

library(ggplot2)
library(dplyr)

go_results <- read.table(".\\Microglia_DEG_GO_thrvscon_up.txt", 
                         header = TRUE, 
                         sep = "\t")

go_plot <- go_results %>%
  filter(ONTOLOGY %in% c("BP")) %>%
  group_by(ONTOLOGY) %>%
  arrange(p.adjust) %>%
  slice(7:16) %>%
  mutate(Category = case_when(
    ONTOLOGY == "BP" ~ "Biological Process"
  ))
go_plot <- go_plot %>%
  mutate(GeneRatio = sapply(strsplit(as.character(GeneRatio), "/"), 
                            function(x) as.numeric(x[1])/as.numeric(x[2])))
p2 <- ggplot(go_plot, 
             aes(x = GeneRatio, 
                 y = reorder(Description, GeneRatio),
                 fill = -log10(p.adjust))) +
  geom_bar(stat = "identity", width = 0.75) +
  facet_wrap(~Category, scales = "free_y", ncol = 1) +
  scale_fill_gradientn(colors = c( low = "#C7B3D9", high = "#9467BD"
  )) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10,margin = margin(t = 0, b = 0)),  
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    strip.text = element_text(size = 12, face = "bold",margin = margin(t = 0, b = 0)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.3),
    panel.spacing = unit(0.2, "lines"),  
  ) +
  labs(
    x = "Gene Ratio",
    y = "GO Terms",
    fill = "-log10(p.adjust)",
    title = "Up-regulated genes enrichment in Microglia "
  ) 
ggsave("Microglia_Up_GO_enrichment_barplot_detailedxiugai.pdf", 
       plot = p2,
       width = 8, 
       height = 6, 
       dpi = 300)

##down geneGO
deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC < -1 ),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "Microglia"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)
eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\Microglia_DEG_GO_thrvscon_down.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

library(ggplot2)
library(dplyr)
go_results <- read.table(".\\Microglia_DEG_GO_thrvscon_down.txt", 
                         header = TRUE, 
                         sep = "\t")
go_plot <- go_results %>%
  filter(ONTOLOGY %in% c("BP","MF","CC")) %>%
  group_by(ONTOLOGY) %>%
  arrange(p.adjust) %>%
  slice_head(n = 10) %>%
  mutate(Category = case_when(
    ONTOLOGY == "BP" ~ "Biological Process"
  ))
go_plot <- go_plot %>%
  mutate(GeneRatio = sapply(strsplit(as.character(GeneRatio), "/"), 
                            function(x) as.numeric(x[1])/as.numeric(x[2])))
p2 <- ggplot(go_plot, 
             aes(x = GeneRatio, 
                 y = reorder(Description, GeneRatio),
                 fill = -log10(p.adjust))) +
  geom_bar(stat = "identity", width = 0.75) +
  facet_wrap(~Category, scales = "free_y", ncol = 1) +
  scale_fill_gradientn(colors = c( low = "#A6CEE3", high = "#2B579A"
  )) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10,margin = margin(t = 0, b = 0)),  
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    strip.text = element_text(size = 12, face = "bold",margin = margin(t = 0, b = 0)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.3),
    panel.spacing = unit(0.2, "lines"),  
  ) +
  labs(
    x = "Gene Ratio",
    y = "GO Terms",
    fill = "-log10(p.adjust)",
    title = "Down-regulated genes enrichment in Microglia "
  ) 
ggsave("Microglia_Down_genesGO_enrichment_barplot_detailed.pdf", 
       plot = p2,
       width = 8, 
       height = 6, 
       dpi = 300)
