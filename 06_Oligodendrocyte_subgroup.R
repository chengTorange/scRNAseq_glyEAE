
Oligodendrocytes_mseu <- subset(mseu1, subset = Celltype == "Oligodendrocytes")
Oligodendrocytes_mseu <- NormalizeData(Oligodendrocytes_mseu) 
Oligodendrocytes_mseu <- FindVariableFeatures(Oligodendrocytes_mseu)
Oligodendrocytes_mseu <- ScaleData(Oligodendrocytes_mseu)
Oligodendrocytes_mseu <- RunPCA(Oligodendrocytes_mseu) 
ElbowPlot(Oligodendrocytes_mseu, ndims = 50)
pdf("Oligodendrocytes_pca_plot.pdf", width=8, height=6)
DimPlot(Oligodendrocytes_mseu, reduction = "pca")
dev.off()

stdev <- Oligodendrocytes_mseu@reductions$pca@stdev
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
PCNum
sum(var[1:37])/ sum(var)

Oligodendrocytes_mseu <- FindNeighbors(Oligodendrocytes_mseu, reduction = "pca", dims = 1:37)
Oligodendrocytes_mseu <- FindClusters(Oligodendrocytes_mseu, resolution = 0.5, cluster.name = "res0.5_clusters")
Oligodendrocytes_mseu <- RunUMAP(Oligodendrocytes_mseu, reduction = "pca", dims = 1:37, reduction.name = "pca.umap")

seq = seq(0.1,1,by=0.1)
pdf("Mouse_Oligodendrocytes.pca.res0.1-1.clusters.pdf")
for (res in seq) {
  Oligodendrocytes_mseu = FindClusters(Oligodendrocytes_mseu,resolution = res, cluster.name =paste0("res", res, "_clusters"))
  print(DimPlot(Oligodendrocytes_mseu,reduction="pca.umap",group.by=paste0("res", res, "_clusters"),label=T))
}
dev.off()

Oligodendrocytes_mseu <- JoinLayers(Oligodendrocytes_mseu)
Oligodendrocytes_mseu <- FindClusters(Oligodendrocytes_mseu, resolution = 0.5, cluster.name = "res0.5_clusters")
Oligodendrocytes_mseu.markers <- FindAllMarkers(Oligodendrocytes_mseu, only.pos = TRUE)
write.csv(Oligodendrocytes_mseu.markers,file="Oligodendrocytes_mseu.pca.res0.5.markers.csv")
saveRDS(Oligodendrocytes_mseu,file="Oligodendrocytes_mseu.rds")

celltypes <- as.character(Oligodendrocytes_mseu$res0.5_clusters)
celltypes[celltypes %in% c(0,4,6)] <- "MOL"
celltypes[celltypes %in% c(1)] <- "MFOL"
celltypes[celltypes %in% c(2)] <- "COP"
celltypes[celltypes %in% c(3)] <- "NFOL"
celltypes[celltypes %in% c(5)] <- "IFNOL"

Oligodendrocytes_mseu$Celltype <- celltypes
saveRDS(Oligodendrocytes_mseu,file="Oligodendrocytes_mseu.rds")
saveRDS(Oligodendrocytes_mseu,file="Oligodendrocytes_mseu.pca.seu.rds")

DimPlot(Oligodendrocytes_mseu,reduction="pca.umap",group.by="Celltype",label=T,shuffle=TRUE)
DimPlot(Oligodendrocytes_mseu,reduction="pca.umap",group.by="Celltype",split.by = "Group",repel = TRUE,shuffle=TRUE)
DimPlot(Oligodendrocytes_mseu,reduction="pca.umap",cols=pal_igv()(length(unique(mseu$Celltype))),group.by="Celltype",shuffle=TRUE)
DimPlot(Oligodendrocytes_mseu,reduction="pca.umap",group.by="res0.5_clusters",split.by = "Group",label=T)
DimPlot(Oligodendrocytes_mseu,reduction="pca.umap",group.by="Group",label=T)

p <- DimPlot(Oligodendrocytes_mseu, 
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
print(p)

library(ggsci)
Ol_colors <- c("COP" = "#F16165",
               "MOL" = "#5491BB",
               "IFNOL" = "#FAAF76",
               "NFOL" = "#255FA7",
               "MFOL" = "#38823E")

DimPlot(Oligodendrocytes_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = Ol_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())  

features <- unique(c("Tubb2b","Dlc1","Art3","Enpp6",
                     "Anln","Hopx","Cpox","S100b",
                     "Mal","Klf13","Mapt","Sgk1",
                     "Qdpr","Csrp1","Ptgds","Opalin",
                     "Irgm1","Tap1","Igtp","Psmb9","Oasl2", 
                     "", "","","",""
))
gene_colors <- c(
  "Tubb2b" = "#F16165",  
  "Dlc1"= "#F16165",
  "Art3" = "#F16165",   
  "Enpp6" = "#255FA7",   
  "Anln" = "#255FA7",    
  "Hopx" = "#255FA7",
  "Cpox" = "#255FA7",
  "S100b"= "#255FA7",
  "Mal"= "#38823E",
  "Klf13"= "#38823E",
  "Mapt"= "#38823E",
  "Sgk1"= "#38823E",
  "Qdpr"= "#5491BB",
  "Csrp1"= "#5491BB",
  "Ptgds"= "#5491BB",
  "Opalin"= "#5491BB",
  "Irgm1"="#FAAF76",
  "Tap1"="#FAAF76",
  "Igtp"="#FAAF76",
  "Psmb9"="#FAAF76",
  "Oasl2"="#FAAF76"
)
DotPlot(Oligodendrocytes_mseu, 
        features = features,
        group.by = "Celltype"
) +  
  scale_color_gradient(low = "#4169E1", high = "#F68A3E") +
  scale_y_discrete(limits = c("IFNOL","MOL","MFOL","NFOL","COP")) + 
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    axis.text.x = element_text(size = 12, 
                               angle = 90,
                               hjust = 1,
                               vjust = 0.5,
                               color = gene_colors[features],
                               family = "sans",
    ),
    axis.text.y = element_text(size = 10,
                               color = Ol_colors[c("IFNOL", "MOL", "MFOL", "NFOL", "COP")]
    ),  
    axis.ticks = element_blank(),  
    axis.ticks.margin = unit(0.8, "cm"),  
    legend.text = element_text(size = 8),  
    legend.title = element_text(size = 10),  
    legend.position = "top",  
    aspect.ratio = 0.23
  )
ggsave("dotplot_update.pdf", width = 6, height = 6, units = "in")

cluster_counts <- table(Oligodendrocytes_mseu$res0.5_clusters)
cluster_proportions <- cluster_counts / sum(cluster_counts)
cell_counts_group <- table(Oligodendrocytes_mseu$res0.5_clusters, Oligodendrocytes_mseu$Group)
print(cell_counts_group)
cluster_proportions <- prop.table(cell_counts_group, margin = 2)
print(cluster_proportions)  

Oligodendrocytes_con_mseu <- subset(Oligodendrocytes_mseu, subset = Group == "con")
DimPlot(Oligodendrocytes_con_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = Ol_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()   

cluster_counts <- table(Oligodendrocytes_con_mseu$res0.5_clusters)
cluster_proportions <- cluster_counts / sum(cluster_counts)
cell_counts_group <- table(Oligodendrocytes_con_mseu$res0.5_clusters, Oligodendrocytes_con_mseu$Group)
print(cell_counts_group)
cluster_proportions <- prop.table(cell_counts_group, margin = 2)
print(cluster_proportions)

Oligodendrocytes_con_mseu$Celltype <- celltypes
celltype_counts<-table(Oligodendrocytes_con_mseu$Celltype)
celltype_proportions<-celltype_counts/sum(celltype_counts)
celltype_proportions
write.csv(celltype_proportions, file="ol_con_celltype.proportions.csv")
celltype_group<-table(Oligodendrocytes_con_mseu$Celltype, Oligodendrocytes_con_mseu$Group)
print(celltype_group)

Oligodendrocytes_thr_mseu <- subset(Oligodendrocytes_mseu, subset = Group == "thr")
DimPlot(Oligodendrocytes_thr_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = Ol_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()   

Ol_colors <- c("COP" = "#F16165",
               "IFNOL" = "#FAAF76",
               "MFOL" = "#38823E",
               "MOL" = "#5491BB",
               "NFOL" = "#255FA7"
)

par(pin=c(1,2))  
ratio <- c(0.139784946236559,
           0.516129032258065,
           0.0645161290322581,
           0.172043011,
           0.107526882)
sub_Ol <- c("COP",
            "IFNOL",
            "MFOL",
            "MOL",
            "NFOL")
par(pin=c(1,2))
pie(ratio,labels = "",
    radius = 1.0,clockwise = T,
    col = adjustcolor(Ol_colors, alpha.f = 0.8),  
    border = adjustcolor(Ol_colors, alpha.f = 0.8),  
    cex = 0.6, 
    main = "con")
symbols(0, 0, circles = 1, add = TRUE, inches = FALSE)

ratio <- c(0.197530864197531,
           0.0501543209876543,
           0.207561728395062,
           0.350308641975309,
           0.194444444444444)
sub_Ol <- c("COP",
            "IFNOL",
            "MFOL",
            "MOL",
            "NFOL")
pie(ratio,labels = "",
    radius = 1.0,clockwise = T,
    col = adjustcolor(Ol_colors, alpha.f = 0.8),
    border = adjustcolor(Ol_colors, alpha.f = 0.8),  
    cex = 0.6, 
    main = "gly")
symbols(0, 0, circles = 1, add = TRUE, inches = FALSE)

library(Seurat)
seu <- readRDS("Oligodendrocytes_mseu.rds")
library(ggpubr)
vp <- VlnPlot(seu,"Qdpr",group.by="Group",cols = cols_adjusted)
vp$data <- data.frame(Qdpr=seu[["RNA"]]$data["Qdpr",],ident=seu$Group)
stat.test <- compare_means(Qdpr~ident, vp$data, method="wilcox.test", paired=FALSE)
pdf("Qdpr.VlnPlot.pdf")
max_expression <- max(seu[["RNA"]]$data["Qdpr", ])
vp +scale_y_continuous(limits = c(NA, max_expression * 1.1)) +  geom_signif(comparisons = list(c("con", "thr")),  map_signif_level = TRUE, tip_length = 0,  textsize = 4)+ theme(axis.text.x = element_text(angle = 0,hjust=0.5))
VlnPlot(seu, "Qdpr", group.by = "Group", cols = cols_adjusted) +scale_y_continuous(limits = c(NA, max_expression * 1.1)) +  geom_signif(comparisons = list(c("con", "thr")),  map_signif_level = TRUE, tip_length = 0,  textsize = 4)+ theme(axis.text.x = element_text(angle = 0,hjust=0.5))
dev.off()

vp <- VlnPlot(seu,"Ptgds",group.by="Group",cols = cols_adjusted)
vp$data <- data.frame(Ptgds=seu[["RNA"]]$data["Ptgds",],ident=seu$Group)
stat.test <- compare_means(Ptgds~ident, vp$data, method="wilcox.test", paired=FALSE)
pdf("Ptgds.VlnPlot.pdf")
max_expression <- max(seu[["RNA"]]$data["Ptgds", ])
vp +scale_y_continuous(limits = c(NA, max_expression * 1.1)) +  geom_signif(comparisons = list(c("con", "thr")),  map_signif_level = TRUE,  tip_length = 0,  textsize = 4)+ theme(axis.text.x = element_text(angle = 0,hjust=0.5))
VlnPlot(seu, "Ptgds", group.by = "Group", cols = cols_adjusted) +scale_y_continuous(limits = c(NA, max_expression * 1.1)) +  geom_signif(comparisons = list(c("con", "thr")),  map_signif_level = TRUE,  tip_length = 0,  textsize = 4)+ theme(axis.text.x = element_text(angle = 0,hjust=0.5))
dev.off()

vp <- VlnPlot(seu,"Irgm1",group.by="Group",cols = cols_adjusted)
vp$data <- data.frame(Irgm1=seu[["RNA"]]$data["Irgm1",],ident=seu$Group)
stat.test <- compare_means(Irgm1~ident, vp$data, method="wilcox.test", paired=FALSE)
pdf("Irgm1.VlnPlot.pdf")
max_expression <- max(seu[["RNA"]]$data["Irgm1", ])
vp +scale_y_continuous(limits = c(NA, max_expression * 1.1)) +  geom_signif(comparisons = list(c("con", "thr")),  map_signif_level = TRUE, tip_length = 0,  textsize = 4)+ theme(axis.text.x = element_text(angle = 0,hjust=0.5))
VlnPlot(seu, "Irgm1", group.by = "Group", cols = cols_adjusted) +scale_y_continuous(limits = c(NA, max_expression * 1.1)) +  geom_signif(comparisons = list(c("con", "thr")),  map_signif_level = TRUE,  tip_length = 0,  textsize = 4)+ theme(axis.text.x = element_text(angle = 0,hjust=0.5))
dev.off()


#----------------------------------DEG_OL---------------------------------------
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)

mseu1@meta.data$Group_cell <- paste(mseu1@meta.data$orig.ident,mseu1@meta.data$Celltype,sep="_")

Idents(mseu1) <- mseu1@meta.data$Group_cell

cluster.de.markers <- FindMarkers(mseu1, ident.1 ="thr1_Oligodendrocytes", 
                                  ident.2 ="con1_Oligodendrocytes", 
                                  only.pos = F,
                                  min.pct = 0.3,
                                  min.diff.pct = 0.09,
                                  test.use = "wilcox",
                                  logfc.threshold = 0)

write.table(cluster.de.markers, file = paste(".\\Oligodendrocytes_DEG_thrvscon.txt",sep=""), sep = "\t", quote = FALSE)

library(tibble)
library(dplyr)
Oligodendrocytes_DEG <- read.table(".\\Oligodendrocytes_DEG_thrvscon.txt", header=T, sep="\t")
head(Oligodendrocytes_DEG)

data <- 
  Oligodendrocytes_DEG %>% 
  mutate(change = case_when(
    p_val_adj < 0.05 & avg_log2FC >= 1 ~ "Up",
    p_val_adj < 0.05 & avg_log2FC <= -1 ~ "Down",
    p_val_adj < 0.05 & avg_log2FC > -1 & avg_log2FC < 1 ~ "No change",  
    TRUE ~ "No significant"                              
  ) %>% as.factor()) %>% 
  rownames_to_column('gene')
data_significant <- data %>% filter(p_val_adj < 0.05)
write.csv(data,"./Oliden_DEG_1.csv")
table(data$change)  

library(ggplot2)
library(ggrepel)
custom_colors <- c(
  "Up" = "#DC3545",    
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
ggsave("Oligodendrocytes_DEG_volcano_plot_1_label.pdf", p, 
       width = 10, height = 7, 
       dpi = 300)


data_sig = data[which(data$change  %in% c("Up","Down")),] 

genes = data_sig$gene

sce_sub = mseu1[genes,]
sce_sub = ScaleData(sce_sub,rownames(sce_sub))
sce_sub = subset(sce_sub,Group_cell %in% c("con1_Oligodendrocytes","thr1_Oligodendrocytes"))
Seurat::DoHeatmap(sce_sub,features = genes,size = 1)
exp = sce_sub@assays$RNA$scale.data %>%as.data.frame() 
meta = sce_sub@meta.data 

deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC >1 | cluster.de.markers$avg_log2FC < -1),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "Oligodendrocytes"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)

eG <- simplify(eG,cutoff=0.7,by="p.adjust",select_fun=min) 

eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\Oligodendrocytes_DEG_GO_thrvscon.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC >1 ),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "Oligodendrocytes"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)

eG <- simplify(eG,cutoff=0.7,by="p.adjust",select_fun=min) 
eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\Oligodendrocytes_DEG_GO_thrvscon_up.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

library(ggplot2)
library(dplyr)
go_results <- read.table(".\\Oligodendrocytes_DEG_GO_thrvscon_up.txt", 
                         header = TRUE, 
                         sep = "\t")

go_plot <- go_results %>%
  filter(ONTOLOGY %in% c("BP")) %>%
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
  scale_fill_gradientn(colors = c( low = "#FFB4B4", high = "#DC3545"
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
    title = "Up-regulated genes enrichment in Oligodendrocytes "
  ) 
p2
ggsave("Oligodendrocytes_Up_GO_enrichment_barplot_detailed_BP.pdf", 
       plot = p2,
       width = 8, 
       height = 6, 
       dpi = 300)

kk <- enrichKEGG(gene =deg_df$ENTREZID , organism = 'mmu', 
                 pvalueCutoff = 0.05, qvalueCutoff = 0.05)
kk1 <- setReadable(kk,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(kk1, file = paste(".\\Oligodendrocytes_DEG_KEGG_thrvscon_up",cl,"_KEGG.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

kegg_data <- read.delim(".\\Oligodendrocytes_DEG_KEGG_thrvscon_upOligodendrocytes_KEGG.txt")
kegg_plot <- kegg_data %>%
  arrange(pvalue) %>%
  slice_head(n = 10) %>%
  mutate(
    GeneRatio = Count/as.numeric(sub("/\\d+", "", BgRatio)),
    Description = gsub(" - Mus musculus \\(house mouse\\)", "", Description)
  )

p <- ggplot(kegg_plot,
            aes(x = GeneRatio,
                y = reorder(Description, GeneRatio))) +
  
  geom_point(aes(size = Count, 
                 color = -log10(pvalue))) +
  
  scale_color_gradient(low = "#91C8E4", 
                       high = "#FF6B6B") +
  
  scale_size_continuous(range = c(3, 8)) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  labs(
    x = "Gene Ratio",
    y = "KEGG Pathway",
    color = "-log10(p-value)",
    size = "Gene Count",
    title = "Up Genes KEGG Pathway Enrichment Analysis"
  )
p
ggsave("Oligodendrocytes_KEGG_bubble_plot_up.pdf", 
       plot = p,
       width = 8, 
       height = 6, 
       dpi = 300)
##down gene
deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC < -1 ),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "Oligodendrocytes"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)

eG <- simplify(eG,cutoff=0.7,by="p.adjust",select_fun=min) 
eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\Oligodendrocytes_DEG_GO_thrvscon_down.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

library(ggplot2)
library(dplyr)
go_results <- read.table(".\\Oligodendrocytes_DEG_GO_thrvscon_down.txt", 
                         header = TRUE, 
                         sep = "\t")
go_plot <- go_results %>%
  filter(ONTOLOGY %in% c("BP")) %>%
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
    title = "Down-regulated genes enrichment in oligodendrocytes "
  ) 
p2
ggsave("Oligodendrocytes_Down_genesGO_enrichment_barplot_detailed_BP.tiff", 
       plot = p2,
       width = 10, 
       height = 6, 
       dpi = 300)
#Down kegg
kk <- enrichKEGG(gene =deg_df$ENTREZID , organism = 'mmu', 
                 pvalueCutoff = 0.05, qvalueCutoff = 0.05)
kk1 <- setReadable(kk,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(kk1, file = paste(".\\Oligodendrocytes_DEG_KEGG_thrvscon_down",cl,"_KEGG.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)
kegg_data <- read.delim(".\\Oligodendrocytes_DEG_KEGG_thrvscon_downOligodendrocytes_KEGG.txt")
kegg_plot <- kegg_data %>%
  arrange(pvalue) %>%
  slice_head(n = 10) %>%
  mutate(
    GeneRatio = Count/as.numeric(sub("/\\d+", "", BgRatio)),
    Description = gsub(" - Mus musculus \\(house mouse\\)", "", Description)
  )
p <- ggplot(kegg_plot,
            aes(x = GeneRatio,
                y = reorder(Description, GeneRatio))) +
  
  geom_point(aes(size = Count, 
                 color = -log10(pvalue))) +
  
  scale_color_gradient(low = "#91C8E4", 
                       high = "#FF6B6B") +
  
  scale_size_continuous(range = c(3, 8)) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  
  labs(
    x = "Gene Ratio",
    y = "KEGG Pathway",
    color = "-log10(p-value)",
    size = "Gene Count",
    title = "Down Genes KEGG Pathway Enrichment Analysis"
  )
ggsave("Oligodendrocytes_KEGG_bubble_plot_down.pdf", 
       plot = p,
       width = 8, 
       height = 6, 
       dpi = 300)