library(Seurat)
library(ggplot2)
library(ggsci)
library(scDblFinder)
library(tidydr)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 16000 * 1024^2)


samples <- list.files("./gly_data/")
for (i in 1:length(samples)) {
  counts <- Read10X(paste0("./gly_data/",samples[i],"/filtered_feature_bc_matrix"))
  colnames(counts) <- gsub("1",i,colnames(counts))
  print(dim(counts))
  seu <- CreateSeuratObject(counts = counts,project = samples[i])
  seu$Sample <- samples[i]
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")
  seu[["percent.ribo"]] <- PercentageFeatureSet(seu, pattern = "^Rp[sl]")
  seu[["percent.hb"]]<- PercentageFeatureSet(seu, features=c("Hbb-bt","Hbb-bs", "Hbb-bh2","Hbb-bh1","Hbb-y","Hba-x","Hba-a1","Hbq1b","Hba-a2","Hbq1a"))
  print(dim(seu))
  #identify doublets by scDblFinder
  dblet.re <- scDblFinder(GetAssayData(seu, slot="counts"))
  seu$scDblFinder.class=dblet.re$scDblFinder.class 
  seu$scDblFinder.score=dblet.re$scDblFinder.score
  pdf(paste0(samples[i],".QC.plots.pdf"))
  print(VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.ribo","percent.hb"), ncol = 5,pt.size =0.1))
  hist(dblet.re$scDblFinder.score[seu$scDblFinder.class=="singlet"],col = 'blue', main = "singlets", xlab = "prediction scores") 
  hist(dblet.re$scDblFinder.score[seu$scDblFinder.class=="doublet"],col = "red", main = "doublets", xlab = "prediction scores")
  dev.off()
  if (i == 1) {
    mseu1 <- seu
  } else {
    mseu1 <- merge(mseu1,seu)
  }
}

summary(mseu1$nFeature_RNA)
mseu1 <- subset(mseu1, subset = nFeature_RNA >= 200 & percent.mt <= 20 & percent.hb <= 10 & scDblFinder.class %in% "singlet")
saveRDS(mseu1, "mseu1_count.rds")

