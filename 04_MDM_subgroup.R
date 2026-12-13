
MDM_mseu <- subset(mseu1, subset = Celltype == "MDM")
MDM_mseu <- NormalizeData(MDM_mseu) 
MDM_mseu <- FindVariableFeatures(MDM_mseu)
MDM_mseu <- ScaleData(MDM_mseu)
ElbowPlot(MDM_mseu, ndims = 50)
pdf("MDM_pca_plot.pdf", width=8, height=6)
DimPlot(MDM_mseu, reduction = "pca")
dev.off()

stdev <- MDM_mseu@reductions$pca@stdev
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
sum(var[1:38])/ sum(var)

MDM_mseu <- FindNeighbors(MDM_mseu, reduction = "pca", dims = 1:38)
MDM_mseu <- FindClusters(MDM_mseu, resolution = 0.5, cluster.name = "res0.5_clusters")
MDM_mseu <- RunUMAP(MDM_mseu, reduction = "pca", dims = 1:38, reduction.name = "pca.umap")

seq = seq(0.1,1,by=0.1)#
pdf("Mouse_MDM.pca.res0.1-1.clusters.pdf")
for (res in seq) {
  MDM_mseu = FindClusters(MDM_mseu,resolution = res, cluster.name =paste0("res", res, "_clusters"))
  print(DimPlot(MDM_mseu,reduction="pca.umap",group.by=paste0("res", res, "_clusters"),label=T))
}
dev.off()

MDM_mseu <- JoinLayers(MDM_mseu)
MDM_mseu <- FindClusters(MDM_mseu, resolution = 0.5, cluster.name = "res0.5_clusters")
MDM_mseu.markers <- FindAllMarkers(MDM_mseu, only.pos = TRUE)
write.csv(MDM_mseu.markers,file="MDM_mseu.pca.res0.5.markers.csv")
saveRDS(MDM_mseu,file="MDM_mseu.rds")

DimPlot(MDM_mseu,reduction="pca.umap",group.by="res0.5_clusters",split.by = "Group",label=T)
DimPlot(MDM_mseu,reduction="pca.umap",group.by="Sample",shuffle=TRUE)
DimPlot(MDM_mseu,reduction="pca.umap",group.by="Group",shuffle=TRUE)
DimPlot(MDM_mseu,reduction="pca.umap",group.by="Celltype",label=T,shuffle=TRUE)
DimPlot(MDM_mseu,reduction="pca.umap",cols=pal_igv()(length(unique(mseu$Celltype))),group.by="Celltype",shuffle=TRUE)

celltypes <- as.character(MDM_mseu$res0.5_clusters)
celltypes[celltypes %in% c(0)] <- "Proinflammatory"
celltypes[celltypes %in% c(1)] <- "Lipid processing"
celltypes[celltypes %in% c(2)] <- "Antigen presentation"
celltypes[celltypes %in% c(3)] <- "Proliferating"
celltypes[celltypes %in% c(4,5)] <- "Calcium regulation"
MDM_mseu$Celltype <- celltypes
saveRDS(MDM_mseu,file="MDM_mseu.rds")
saveRDS(MDM_mseu,file="MDM_mseu.pca.seu.rds")

library(tidydr)
DimPlot(MDM_mseu,reduction="pca.umap",group.by="Celltype",label=T,shuffle=TRUE)
p <- DimPlot(MDM_mseu, 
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
MDM_colors <- c("Proinflammatory" = "#F39B7F",      
                "Lipid processing" = "#74B9FF",      
                "Antigen presentation" = "#27AE60",  
                "Proliferating" = "#8491B4",        
                "Calcium regulation" = "#FFA502")    
DimPlot(MDM_mseu,
        reduction="pca.umap",
        group.by="Celltype",
        #label=T,
        shuffle=TRUE,
        cols = MDM_colors,
        pt.size = 2,
        alpha = 0.6)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank()) 
 
features <- unique(c("Ctsd","Cd63","Psap",
                     "Cstb","Lgals3","Mif",  
                     "Ly6i","Cd74","H2-Aa",
                     "Malat1","Cdk8","Camk1d",
                     "Tmem176b","Tmem176a","Ms4a4c"))
gene_colors <- c(
  "Cstb"= "#F39B7F",
  "Lgals3" = "#F39B7F",   
  "Mif" = "#F39B7F",   
  "Ctsd" = "#74B9FF",
  "Cd63" = "#74B9FF",
  "Psap"= "#74B9FF",
  "Ly6i"= "#27AE60",
  "Cd74"= "#27AE60",
  "H2-Aa"= "#27AE60",
  "Malat1"= "#8491B4",
  "Cdk8"= "#8491B4",
  "Camk1d"= "#8491B4",
  "Tmem176b"= "#5491BB",
  "Tmem176a"= "#5491BB",
  "Ms4a4c"="#5491BB")

DotPlot(MDM_mseu, 
        features = features,
        group.by = "Celltype"
) +  
  scale_color_gradient(low = "#3498DB", high = "#E67E22") +
  scale_y_discrete(limits = c("Antigen presentation",
                              "Proliferating",
                              "Calcium regulation",
                              "Proinflammatory",
                              "Lipid processing")) + 
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    axis.text.x = element_text(size = 12, 
                               angle = 90,
                               hjust = 1,
                               vjust = 0.5,
                               color = gene_colors[features],
    ),
    axis.text.y = element_text(size = 10,
                               color = MDM_colors[c("Antigen presentation",
                                                    "Proliferating",
                                                    "Calcium regulation",
                                                    "Proinflammatory",
                                                    "Lipid processing")]
    ), 
    axis.ticks = element_blank(),  
    axis.ticks.margin = unit(0.8, "cm"),  
    legend.text = element_text(size = 8),  
    legend.title = element_text(size = 10),  
    legend.position = "top",  
    aspect.ratio = 0.23
  )
ggsave("MDM_dotplot.tiff", width = 10, height = 10, units = "in")


MDM_con_mseu <- subset(MDM_mseu, subset = Group == "con")
DimPlot(MDM_con_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols =  MDM_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()   

MDM_colors <- c("Proinflammatory" = "#F39B7F",      
                "Lipid processing" = "#74B9FF",      
                "Antigen presentation" = "#27AE60",  
                "Proliferating" = "#8491B4",        
                "Calcium regulation" = "#FFA502")    

par(pin=c(1,2))  
ratio <- c(0.291476903057905,
           0.297657774886142,
           0.261548471047495,
           0.103448275862069,
           0.0458685751463891)
sub_Ol <- c( "Proinflammatory",
             "Lipid processing",
             "Antigen presentation",
             "Proliferating",
             "Calcium regulation")

par(pin=c(1,2))
pie(ratio,labels = "", 
    radius = 1.0,clockwise = T,
    col = adjustcolor(MDM_colors, alpha.f = 0.8),  
    border = adjustcolor(MDM_colors, alpha.f = 0.8),  
    cex = 0.6, 
    main = "con")
symbols(0, 0, circles = 1, add = TRUE, inches = FALSE)

ratio <- c(0.218623481781377,
           0.0364372469635627,
           0.198380566801619,
           0.259109311740891,
           0.287449392712551)
sub_Ol <- c( "Proinflammatory",
             "Lipid processing",
             "Antigen presentation",
             "Proliferating",
             "Calcium regulation")

pie(ratio,labels = "",
    radius = 1.0,clockwise = T,
    col = adjustcolor(MDM_colors, alpha.f = 0.8),
    border = adjustcolor(MDM_colors, alpha.f = 0.8),  
    cex = 0.6, 
    main = "gly")
symbols(0, 0, circles = 1, add = TRUE, inches = FALSE)

cluster_counts <- table(MDM_con_mseu$res0.5_clusters)
cluster_proportions <- cluster_counts / sum(cluster_counts)
cell_counts_group <- table(MDM_con_mseu$res0.5_clusters, MDM_con_mseu$Group)
print(cell_counts_group)
cluster_proportions <- prop.table(cell_counts_group, margin = 2)
print(cluster_proportions)

MDM_con_mseu$Celltype <- celltypes
celltype_counts<-table(MDM_con_mseu$Celltype)
celltype_proportions<-celltype_counts/sum(celltype_counts)
celltype_proportions
write.csv(celltype_proportions, file="MDM_con_celltype.proportions.csv")

celltype_group<-table(MDM_con_mseu$Celltype, MDM_con_mseu$Group)
print(celltype_group)

MDM_thr_mseu <- subset(MDM_mseu, subset = Group == "thr")
DimPlot(MDM_thr_mseu, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = MDM_colors,
        pt.size = 2,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()   

cluster_counts <- table(MDM_thr_mseu$res0.5_clusters)
cluster_proportions <- cluster_counts / sum(cluster_counts)
cell_counts_group <- table(MDM_thr_mseu$res0.5_clusters, MDM_thr_mseu$Group)
print(cell_counts_group)

cluster_proportions <- prop.table(cell_counts_group, margin = 2)
print(cluster_proportions)

MDM_thr_mseu$Celltype <- celltypes
celltype_counts<-table(MDM_thr_mseu$Celltype)
celltype_proportions<-celltype_counts/sum(celltype_counts)
celltype_proportions
write.csv(celltype_proportions, file="MDM_thr_celltype.proportions.csv")
celltype_group<-table(MDM_thr_mseu$Celltype, MDM_thr_mseu$Group)
print(celltype_group)


#----------------------------MDM_DEG_analysis------------------------------------
library(Seurat)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
mseu1@meta.data$Group_cell <- paste(mseu1@meta.data$orig.ident,mseu1@meta.data$Celltype,sep="_")

Idents(mseu1) <- mseu1@meta.data$Group_cell

cluster.de.markers <- FindMarkers(mseu1, ident.1 ="thr1_MDM", 
                                  ident.2 ="con1_MDM", 
                                  only.pos = F,
                                  min.pct = 0.35,
                                  min.diff.pct = 0.09,
                                  test.use = "wilcox",
                                  logfc.threshold = 0)

write.table(cluster.de.markers, file = paste(".\\MDM_DEG_thrvscon.txt",sep=""), sep = "\t", quote = FALSE)

library(tibble)
MDM_DEG <- read.table(".\\MDM_DEG_thrvscon.txt", header=T, sep="\t")
head(MDM_DEG)
data <- 
  MDM_DEG %>% 
  mutate(change = case_when(
    p_val_adj < 0.05 & avg_log2FC >= 1 ~ "Up",
    p_val_adj < 0.05 & avg_log2FC <= -1 ~ "Down",
    p_val_adj < 0.05 & avg_log2FC > -1 & avg_log2FC < 1 ~ "No change",  
    TRUE ~ "No significant"                              
  ) %>% as.factor()) %>% 
  rownames_to_column('gene')
data_significant <- data %>% filter(p_val_adj < 0.05)
write.csv(data,"./MDM_DEG_1.csv")
table(data$change) 

library(ggplot2)
library(ggrepel)
custom_colors <- c(
  "Up" = "#FF9966",    
  "Down" = "#6A3D9A",  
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
             size = 2.5,
             alpha = 0.7) +
  geom_point(data = subset(data_significant, change %in% c("Up", "Down")),
             aes(color = change),
             size = 2.5,
             alpha = 0.7) +
  scale_color_manual(values = custom_colors) +
  geom_text_repel(
    data = filter(data_significant,
                  abs(avg_log2FC) > 1 &
                    -log10(p_val_adj) > 0),
    aes(label = gene,
        color = change),
    size = 3,
    fontface = "italic",
    box.padding = 0.5,
    max.overlaps = 20,
    segment.color = "grey50",
    segment.alpha = 0.5,
    segment.size = 0.2
  ) +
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
ggsave("MDM_DEG_volcano_plot_label.pdf", p, 
       width = 10, height = 7, 
       dpi = 300)



deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC >1 ),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "MDM"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)

eG <- simplify(eG,cutoff=0.7,by="p.adjust",select_fun=min) 
eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\MDM_DEG_GO_thrvscon_up.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

#Up genekegg
kk <- enrichKEGG(gene =deg_df$ENTREZID , organism = 'mmu', 
                 pvalueCutoff = 0.05, qvalueCutoff = 0.05)
kk1 <- setReadable(kk,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(kk1, file = paste(".\\MDM_DEG_KEGG_thrvscon_up",cl,"_KEGG.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

kegg_data <- read.delim(".\\MDM_DEG_KEGG_thrvscon_upMDM_KEGG.txt")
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
    title = "Up genes KEGG Pathway Enrichment Analysis"
  )

ggsave("MDM_KEGG_bubble_plot_up.pdf", 
       plot = p,
       width = 10, 
       height = 8, 
       dpi = 300)

##down geneGO分析
deg <- cluster.de.markers[which(cluster.de.markers$avg_log2FC < -1 ),]
deg <- deg[which(deg$p_val_adj<0.05),]
geneList <- row.names(deg)
deg_df <- bitr(geneList,fromType = "SYMBOL",toType = c('ENTREZID'),OrgDb = "org.Mm.eg.db")
cl <- "MDM"
eG <- enrichGO(gene = deg_df$ENTREZID, 
               OrgDb = org.Mm.eg.db, 
               pvalueCutoff = 0.05, 
               qvalueCutoff = 0.05, 
               ont = "all", 
               readable = TRUE)
eG1 <- setReadable(eG,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(eG1, file = paste(".\\MDM_DEG_GO_thrvscon_down.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

kk <- enrichKEGG(gene =deg_df$ENTREZID , organism = 'mmu', 
                 pvalueCutoff = 0.05, qvalueCutoff = 0.05)
kk1 <- setReadable(kk,OrgDb = "org.Mm.eg.db",keyType = "ENTREZID")
write.table(kk1, file = paste(".\\MDM_DEG_KEGG_thrvscon_down",cl,"_KEGG.txt",sep=""), sep = "\t", quote = FALSE, row.names = FALSE)

kegg_data <- read.delim(".\\MDM_DEG_KEGG_thrvscon_downMDM_KEGG.txt")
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
    title = "Down genes KEGG Pathway Enrichment Analysis"
  )
ggsave("MDM_KEGG_bubble_plot_down.pdf", 
       plot = p,
       width = 10, 
       height = 8, 
       dpi = 300)



