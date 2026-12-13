
DimPlot(mseu1,reduction="pca.umap",group.by="res0.5_clusters",label=T)
DimPlot(mseu1,reduction="pca.umap",group.by="Sample",shuffle=TRUE)
DimPlot(mseu1,reduction="pca.umap",group.by="Group",shuffle=TRUE)

celltypes <- as.character(mseu1$res0.5_clusters)
celltypes[celltypes %in% c(1,17)] <- "MDM" 
celltypes[celltypes %in% c(8)] <- "Dendritic cells"
celltypes[celltypes %in% c(3,4)] <- "Monocytes"
celltypes[celltypes %in% c(2,7,11,18)] <- "T cells"
celltypes[celltypes %in% c(0,6,19)] <- "Microglia"
celltypes[celltypes %in% c(14,21)] <- "B cells"
celltypes[celltypes %in% c(5,16)] <- "Neutrophils"
celltypes[celltypes %in% c(13,22)] <- "Astrocytes"
celltypes[celltypes %in% c(12)] <- "Ependymal cells"
celltypes[celltypes %in% c(9,10)] <- "Oligodendrocytes"
celltypes[celltypes %in% c(15)] <- "Pericytes"
celltypes[celltypes %in% c(20)] <- "Endothelial cells"

mseu1$Celltype <- celltypes
saveRDS(mseu1,file="mseu1.rds")
saveRDS(mseu1,file="mseu1.pca.seu.rds")

DimPlot(mseu1,reduction="pca.umap",group.by="Celltype",label=T,shuffle=TRUE)
DimPlot(mseu1,reduction="pca.umap",group.by="Celltype",split.by = "Group",repel = TRUE,shuffle=TRUE)
DimPlot(mseu1,reduction="pca.umap",cols=pal_igv()(length(unique(mseu1$Celltype))),group.by="Celltype",shuffle=TRUE)
library(ggsci)

colors <- c("MDM" = "#D3D3D3",
            "Monocytes"= "#D3D3D3",
            "T cells" = "#D3D3D3",
            "Microglia" = "#D3D3D3",
            "B cells" = "#D3D3D3",
            "Astrocytes" = "#D3D3D3",
            "Ependymal cells" = "#D3D3D3",
            "Oligodendrocytes" = "#000000",
            "Dendritic cells" = "#D3D3D3",
            "Pericytes" = "#D3D3D3",
            "Endothelial cells" = "#D3D3D3",
            "Neutrophils" ="#D3D3D3")
DimPlot(mseu1, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = colors,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+    
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank(),
        legend.position = "none"     
  )  

colors <- c("MDM" = "#D897D8",
            "Monocytes"= "#B784A7",
            "T cells" = "#F68A3E",
            "Microglia" = "#E0463C",
            "B cells" = "#F1C232",
            "Astrocytes" = "#8BB6E0",
            "Ependymal cells" = "#EA7389",
            "Oligodendrocytes" = "#4169E1",
            "Dendritic cells" = "#DBAA77",
            "Pericytes" = "#8A3F23",
            "Endothelial cells" = "#5ABB99",
            "Neutrophils" ="#8C9C10")

DimPlot(mseu1, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = colors,
        pt.size = 0.6,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+    
  #theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())  

thr_mseu1 <- subset(mseu1, subset = Group == "thr")
DimPlot(thr_mseu1, 
        reduction = "pca.umap",
        group.by = "Celltype",
        #split.by = "Group",
        #label = T,
        shuffle = TRUE,
        cols = colors,
        pt.size = 0.6,
        alpha = 0.8)+
  labs(x = "UMAP_1",    
       y = "UMAP_2")+
  theme_dr()+
  theme(panel.grid=element_blank())+
  theme(plot.title = element_blank())+  
  NoLegend()   

features <- unique(c("P2ry12","Tmem119","Olfml3","Gpr34",
                     "Mt3","Nnat", "Dbi",
                     "Ly6c1","Cldn5", "Itm2a",
                     "S100a9", "S100a8","Retnlg",
                     "Gpnmb","Fabp5","Spp1",
                     "Bcl11a","Ly6d","Mctp2",
                     "Ms4a4b","Cd3g","Cd3d",
                     "Mag","Plp1","Mbp",
                     "Vtn","Rgs5","Atp1a2",
                     "H2-DMb2","Cbfa2t3","Dpp4",
                     "Ms4a4c","Ccr2", "Ly6c2",
                     "Plac8","Atp1b2","Slc1a2",
                     "S100a9","S100a8","Retnlg"
))

cell_colors <- c("MDM" = "#D897D8",
                 "Monocytes"= "#B784A7",
                 "T cells" = "#F68A3E",
                 "Microglia" = "#E0463C",
                 "B cells" = "#F1C232",
                 "Astrocytes" = "#8BB6E0",
                 "Ependymal cells" = "#EA7389",
                 "Oligodendrocytes" = "#4169E1",
                 "Dendritic cells" = "#DBAA77",
                 "Pericytes" = "#8A3F23",
                 "Endothelial cells" = "#5ABB99",
                 "Neutrophils" ="#8C9C10")
DotPlot(mseu1,features=features,group.by = "Celltype") +
  scale_color_gradient(low = "#4169E1", high = "#F68A3E") +
  scale_y_discrete(limits = c("Astrocytes",
                              "Monocytes",
                              "Dendritic cells",
                              "Pericytes",
                              "Oligodendrocytes",
                              "T cells",
                              "B cells",
                              "MDM",
                              "Neutrophils",
                              "Endothelial cells",
                              "Ependymal cells",
                              "Microglia")) + 
  
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10,
                               color = cell_colors[c("Astrocytes","Monocytes","Dendritic cells",
                                                     "Pericytes","Oligodendrocytes",
                                                     "T cells","B cells","MDM",
                                                     "Neutrophils","Endothelial cells",
                                                     "Ependymal cells","Microglia")]),
    axis.ticks = element_blank(),  
    axis.ticks.margin = unit(0.8, "cm"),  
    legend.text = element_text(size = 10),  
    legend.title = element_text(size = 10),  
    legend.position = "right"  
  )
ggsave("dotplot.pdf", width = 12, height = 6, units = "in")

