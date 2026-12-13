groups<-mseu1$Sample
groups[groups %in% c("con1")] <- "con"
groups[groups %in% c("thr1")] <- "thr"
mseu1$Group <- groups
mseu1 <- NormalizeData(mseu1) 
mseu1 <- FindVariableFeatures(mseu1)
mseu1 <- ScaleData(mseu1)
mseu1 <- RunPCA(mseu1) 
ElbowPlot(mseu1, ndims = 50)

pdf("pca_plot.pdf", width=8, height=6)
DimPlot(mseu1, reduction = "pca")
dev.off()

stdev <- mseu1@reductions$pca@stdev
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

sum(var[1:PCNum])/ sum(var)

mseu1 <- FindNeighbors(mseu1, reduction = "pca", dims = 1:20)
mseu1 <- FindClusters(mseu1, resolution = 0.5, cluster.name = "res0.5_clusters")
mseu1 <- RunUMAP(mseu1, reduction = "pca", dims = 1:20, reduction.name = "pca.umap")

seq = seq(0.1,1,by=0.1)
pdf("Mouse.pca.res0.1-1.clusters.pdf")
for (res in seq) {
  mseu1 = FindClusters(mseu1,resolution = res, cluster.name =paste0("res", res, "_clusters"))
  print(DimPlot(mseu1,reduction="pca.umap",group.by=paste0("res", res, "_clusters"),label=T))
}
dev.off()

mseu1 <- JoinLayers(mseu1)
mseu1 <- FindClusters(mseu1, resolution = 0.5, cluster.name = "res0.5_clusters")
mseu1.markers <- FindAllMarkers(mseu1, only.pos = TRUE)
write.csv(mseu1.markers,file="mseu1.pca.res0.5.markers.csv")