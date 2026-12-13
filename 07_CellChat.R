
library(Seurat)
library(readr)
library(ggplot2)
library(CellChat)

seurat <- mseu1
Idents(seurat) <- "orig.ident"
con1 <- subset(seurat,idents=c("con1"))
thr1 <- subset(seurat,idents=c("thr1"))
con1_cellchat <- createCellChat(object = con1,
                                meta=con1@meta.data,
                                group.by = 'Celltype')
thr1_cellchat <- createCellChat(object = thr1,
                                meta=thr1@meta.data,
                                group.by = 'Celltype',
                                assay = 'RNA')

CellChatDB <- CellChatDB.mouse
con1_cellchat@DB <- CellChatDB
con1_cellchat <- subsetData(con1_cellchat)
con1_cellchat <- identifyOverExpressedGenes(con1_cellchat)
con1_cellchat <- identifyOverExpressedInteractions(con1_cellchat)
con1_cellchat <- computeCommunProb(con1_cellchat)
con1_cellchat <- filterCommunication(con1_cellchat, min.cells = 10)
con1_cellchat <- computeCommunProbPathway(con1_cellchat)
source_cell <- c("Microglia")
target_cell <- c("MDM")

con1_cellchat1 <- aggregateNet(con1_cellchat,remove.isolate = T)

groupSize <- table(con1_cellchat1@idents) %>% as.numeric()
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(con1_cellchat1@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge = F, 
                 title.name = "Number of interactions")
netVisual_circle(con1_cellchat1@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge = F, 
                 title.name = "Interaction weights/strength")

df.net <- subsetCommunication(con1_cellchat1)
write.csv(df.net, "con_cell-cell_communications1.all.csv")

df.net1 <- subsetCommunication(con1_cellchat1,slot.name = "netP")
write.csv(df.net, "con_cell-cell_communications1.P.csv")

CellChatDB <- CellChatDB.mouse
thr1_cellchat@DB <- CellChatDB
thr1_cellchat <- subsetData(thr1_cellchat)
thr1_cellchat <- identifyOverExpressedGenes(thr1_cellchat)
thr1_cellchat <- identifyOverExpressedInteractions(thr1_cellchat)
thr1_cellchat <- computeCommunProb(thr1_cellchat)
thr1_cellchat <- filterCommunication(thr1_cellchat, min.cells = 10)
thr1_cellchat <- computeCommunProbPathway(thr1_cellchat)
source_cell <- c("Microglia")
target_cell <- c("MDM")

thr1_cellchat1 <- aggregateNet(thr1_cellchat,remove.isolate = T)

groupSize <- table(thr1_cellchat@idents) %>% as.numeric()
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(thr1_cellchat1@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge = F, 
                 title.name = "Interaction weights/strength")

netVisual_circle(thr1_cellchat1@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge = F, 
                 title.name = "Interaction weights/strength")

df.net <- subsetCommunication(thr1_cellchat1)
write.csv(df.net, "thr_MGMPtargetMGOLTBcell-cell_communications1.all.csv")

df.net1 <- subsetCommunication(thr1_cellchat1,slot.name = "netP")
write.csv(df.net, "thr_MGMPtargetMGOLTBcell-cell_communications1.P.csv")

object.list <- list(con1 = con1_cellchat1,  thr1=thr1_cellchat1)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2

source_cell <- c("Microglia")
target_cell <- c("MDM")
my_netVisual_diffInteraction <- function (object, comparison = c(1, 2), measure = c("count", 
                                                    "weight", "count.merged", "weight.merged"), color.use = NULL, 
          color.edge = c("#b2182b", "#2166ac"), title.name = NULL, 
          sources.use = source_cell,targets.use = target_cell,remove.isolate = FALSE, 
          top = 1, weight.scale = FALSE, vertex.weight = 20, vertex.weight.max = NULL, 
          vertex.size.max = 15, vertex.label.cex = 1, vertex.label.color = "black", 
          edge.weight.max = NULL, edge.width.max = 8, alpha.edge = 0.6, 
          label.edge = FALSE, edge.label.color = "black", edge.label.cex = 0.8, 
          edge.curved = 0.2, shape = "circle", layout = in_circle(), 
          margin = 0.2, arrow.width = 1, arrow.size = 0.2) 
{
  options(warn = -1)
  measure <- match.arg(measure)
  obj1 <- object@net[[comparison[1]]][[measure]]
  obj2 <- object@net[[comparison[2]]][[measure]]
  net.diff <- obj2 - obj1
  if (measure %in% c("count", "count.merged")) {
    if (is.null(title.name)) {
      title.name = "Differential number of interactions"
    }
  }
  else if (measure %in% c("weight", "weight.merged")) {
    if (is.null(title.name)) {
      title.name = "Differential interaction strength"
    }
  }
  net <- net.diff
  if ((!is.null(sources.use)) | (!is.null(targets.use))) {
    df.net <- reshape2::melt(net, value.name = "value")
    colnames(df.net)[1:2] <- c("source", "target")
    if (!is.null(sources.use)) {
      if (is.numeric(sources.use)) {
        sources.use <- rownames(net.diff)[sources.use]
      }
      df.net <- subset(df.net, source %in% sources.use)
    }
    if (!is.null(targets.use)) {
      if (is.numeric(targets.use)) {
        targets.use <- rownames(net.diff)[targets.use]
      }
      df.net <- subset(df.net, target %in% targets.use)
    }
    cells.level <- rownames(net.diff)
    df.net$source <- factor(df.net$source, levels = cells.level)
    df.net$target <- factor(df.net$target, levels = cells.level)
    df.net$value[is.na(df.net$value)] <- 0
    net <- tapply(df.net[["value"]], list(df.net[["source"]], 
                                          df.net[["target"]]), sum)
    net[is.na(net)] <- 0
  }
  if (remove.isolate) {
    idx1 <- which(Matrix::rowSums(net) == 0)
    idx2 <- which(Matrix::colSums(net) == 0)
    idx <- intersect(idx1, idx2)
    net <- net[-idx, ]
    net <- net[, -idx]
  }
  net[abs(net) < stats::quantile(abs(net), probs = 1 - top, 
                                 na.rm = T)] <- 0
  g <- graph_from_adjacency_matrix(net, mode = "directed", 
                                   weighted = T)
  edge.start <- igraph::ends(g, es = igraph::E(g), names = FALSE)
  coords <- layout_(g, layout)
  if (nrow(coords) != 1) {
    coords_scale = scale(coords)
  }
  else {
    coords_scale <- coords
  }
  if (is.null(color.use)) {
    color.use = scPalette(length(igraph::V(g)))
  }
  if (is.null(vertex.weight.max)) {
    vertex.weight.max <- max(vertex.weight)
  }
  vertex.weight <- vertex.weight/vertex.weight.max * vertex.size.max + 
    5
  loop.angle <- ifelse(coords_scale[igraph::V(g), 1] > 0, -atan(coords_scale[igraph::V(g), 
                                                                             2]/coords_scale[igraph::V(g), 1]), pi - atan(coords_scale[igraph::V(g), 
                                                                                                                                       2]/coords_scale[igraph::V(g), 1]))
  igraph::V(g)$size <- vertex.weight
  igraph::V(g)$color <- color.use[igraph::V(g)]
  igraph::V(g)$frame.color <- color.use[igraph::V(g)]
  igraph::V(g)$label.color <- vertex.label.color
  igraph::V(g)$label.cex <- vertex.label.cex
  if (label.edge) {
    igraph::E(g)$label <- igraph::E(g)$weight
    igraph::E(g)$label <- round(igraph::E(g)$label, digits = 1)
  }
  igraph::E(g)$arrow.width <- arrow.width
  igraph::E(g)$arrow.size <- arrow.size
  igraph::E(g)$label.color <- edge.label.color
  igraph::E(g)$label.cex <- edge.label.cex
  igraph::E(g)$color <- ifelse(igraph::E(g)$weight > 0, color.edge[1], 
                               color.edge[2])
  igraph::E(g)$color <- grDevices::adjustcolor(igraph::E(g)$color, 
                                               alpha.edge)
  igraph::E(g)$weight <- abs(igraph::E(g)$weight)
  if (is.null(edge.weight.max)) {
    edge.weight.max <- max(igraph::E(g)$weight)
  }
  if (weight.scale == TRUE) {
    igraph::E(g)$width <- 0.3 + igraph::E(g)$weight/edge.weight.max * 
      edge.width.max
  }
  else {
    igraph::E(g)$width <- 0.3 + edge.width.max * igraph::E(g)$weight
  }
  igraph::E(g)$loop.angle <- 0
  if (sum(edge.start[, 2] == edge.start[, 1]) != 0) {
    igraph::E(g)$loop.angle[which(edge.start[, 2] == edge.start[, 
                                                                1])] <- loop.angle[edge.start[which(edge.start[, 
                                                                                                               2] == edge.start[, 1]), 1]]
  }
  radian.rescale <- function(x, start = 0, direction = 1) {
    c.rotate <- function(x) (x + start)%%(2 * pi) * direction
    c.rotate(scales::rescale(x, c(0, 2 * pi), range(x)))
  }
  label.locs <- radian.rescale(x = 1:length(igraph::V(g)), 
                               direction = -1, start = 0)
  label.dist <- vertex.weight/max(vertex.weight) + 7
  plot(g, edge.curved = edge.curved, vertex.shape = shape, 
       layout = coords_scale, margin = margin, vertex.label.dist = label.dist, 
       vertex.label.degree = label.locs, vertex.label.family = "Arial", 
       edge.label.family = "Arial")#Helvetica
  if (!is.null(title.name)) {
    text(0, 1.5, title.name, cex = 1.1)
  }
  gg <- recordPlot()
  return(gg)
}

environment(my_netVisual_diffInteraction) <-  environment(CellChat::netVisual_diffInteraction)
tiff("D:\\文档\\cellchatlxy\\diffinteraction_netvisual.tiff",width=12,
     height=10,units="in",res=400,compression = 'lzw')
p2<-my_netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight",vertex.label.cex = 1.5)
dev.off()

tiff("D:\\文档\\cellchatlxy\\细胞通讯热图.tiff",width=10,
     height=6,units="in",res=400,compression = 'lzw')
gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat, measure = "weight")
gg1 + gg2
dev.off()

cell_colors <- c("MDM" = "#D897D8CC",
                 "Microglia" = "#E0463C" )
my_netVisual_chord_gene <- function (object, slot.name = "net", color.use = cell_colors, signaling = NULL, 
          pairLR.use = NULL, net = NULL, sources.use = source_cell,targets.use = target_cell,
          lab.cex = 0.8, small.gap = 1, big.gap = 10, annotationTrackHeight = c(0.03), 
          link.visible = TRUE, scale = FALSE, directional = 1, link.target.prop = TRUE, 
          reduce = -1, transparency = 0.4, link.border = NA, title.name = NULL, 
          legend.pos.x = 20, legend.pos.y = 20, show.legend = TRUE, 
          thresh = 0.05, ...) 
{
  if (!is.null(pairLR.use)) {
    if (!is.data.frame(pairLR.use) | sum(c("interaction_name", 
                                           "pathway_name") %in% colnames(pairLR.use) == 0)) {
      stop("pairLR.use should be a data frame with a signle column named either 'interaction_name' or 'pathway_name' ")
    }
    else if ("pathway_name" %in% colnames(pairLR.use)) {
      message("slot.name is set to be 'netP' when pairLR.use contains signaling pathways")
      slot.name = "netP"
    }
  }
  if (!is.null(pairLR.use) & !is.null(signaling)) {
    stop("Please do not assign values to 'signaling' when using 'pairLR.use'")
  }
  if (is.null(net)) {
    prob <- slot(object, "net")$prob
    pval <- slot(object, "net")$pval
    prob[pval > thresh] <- 0
    net <- reshape2::melt(prob, value.name = "prob")
    colnames(net)[1:3] <- c("source", "target", "interaction_name")
    cols.default <- c("interaction_name_2", "pathway_name", 
                      "ligand", "receptor", "annotation", "evidence")
    cols.common <- intersect(cols.default, colnames(object@LR$LRsig))
    pairLR = dplyr::select(object@LR$LRsig, cols.common)
    idx <- match(net$interaction_name, rownames(pairLR))
    temp <- pairLR[idx, ]
    net <- cbind(net, temp)
  }
  if (!is.null(signaling)) {
    pairLR.use <- data.frame()
    for (i in 1:length(signaling)) {
      pairLR.use.i <- searchPair(signaling = signaling[i], 
                                 pairLR.use = object@LR$LRsig, key = "pathway_name", 
                                 matching.exact = T, pair.only = T)
      pairLR.use <- rbind(pairLR.use, pairLR.use.i)
    }
  }
  if (!is.null(pairLR.use)) {
    if ("interaction_name" %in% colnames(pairLR.use)) {
      net <- subset(net, interaction_name %in% pairLR.use$interaction_name)
    }
    else if ("pathway_name" %in% colnames(pairLR.use)) {
      net <- subset(net, pathway_name %in% as.character(pairLR.use$pathway_name))
    }
  }
  if (slot.name == "netP") {
    net <- dplyr::select(net, c("source", "target", "pathway_name", 
                                "prob"))
    net$source_target <- paste(net$source, net$target, sep = "sourceTotarget")
    net <- net %>% dplyr::group_by(source_target, pathway_name) %>% 
      dplyr::summarize(prob = sum(prob))
    a <- stringr::str_split(net$source_target, "sourceTotarget", 
                            simplify = T)
    net$source <- as.character(a[, 1])
    net$target <- as.character(a[, 2])
    net$ligand <- net$pathway_name
    net$receptor <- " "
  }
  if (!is.null(sources.use)) {
    if (is.numeric(sources.use)) {
      sources.use <- levels(object@idents)[sources.use]
    }
    net <- subset(net, source %in% sources.use)
  }
  else {
    sources.use <- levels(object@idents)
  }
  if (!is.null(targets.use)) {
    if (is.numeric(targets.use)) {
      targets.use <- levels(object@idents)[targets.use]
    }
    net <- subset(net, target %in% targets.use)
  }
  else {
    targets.use <- levels(object@idents)
  }
  df <- subset(net, prob > 0)
  if (nrow(df) == 0) {
    stop("No signaling links are inferred! ")
  }
  if (length(unique(net$ligand)) == 1) {
    message("You may try the function `netVisual_chord_cell` for visualizing individual signaling pathway")
  }
  df$id <- 1:nrow(df)
  ligand.uni <- unique(df$ligand)
  for (i in 1:length(ligand.uni)) {
    df.i <- df[df$ligand == ligand.uni[i], ]
    source.uni <- unique(df.i$source)
    for (j in 1:length(source.uni)) {
      df.i.j <- df.i[df.i$source == source.uni[j], ]
      df.i.j$ligand <- paste0(df.i.j$ligand, paste(rep(" ", 
                                                       j - 1), collapse = ""))
      df$ligand[df$id %in% df.i.j$id] <- df.i.j$ligand
    }
  }
  receptor.uni <- unique(df$receptor)
  for (i in 1:length(receptor.uni)) {
    df.i <- df[df$receptor == receptor.uni[i], ]
    target.uni <- unique(df.i$target)
    for (j in 1:length(target.uni)) {
      df.i.j <- df.i[df.i$target == target.uni[j], ]
      df.i.j$receptor <- paste0(df.i.j$receptor, paste(rep(" ", 
                                                           j - 1), collapse = ""))
      df$receptor[df$id %in% df.i.j$id] <- df.i.j$receptor
    }
  }
  cell.order.sources <- levels(object@idents)[levels(object@idents) %in% 
                                                sources.use]
  cell.order.targets <- levels(object@idents)[levels(object@idents) %in% 
                                                targets.use]
  df$source <- factor(df$source, levels = cell.order.sources)
  df$target <- factor(df$target, levels = cell.order.targets)
  df.ordered.source <- df[with(df, order(source, -prob)), 
  ]
  df.ordered.target <- df[with(df, order(target, -prob)), 
  ]
  order.source <- unique(df.ordered.source[, c("ligand", "source")])
  order.target <- unique(df.ordered.target[, c("receptor", 
                                               "target")])
  order.sector <- c(order.source$ligand, order.target$receptor)
  if (is.null(color.use)) {
    color.use = scPalette(nlevels(object@idents))
    names(color.use) <- levels(object@idents)
    color.use <- color.use[levels(object@idents) %in% as.character(union(df$source, 
                                                                         df$target))]
  }
  else if (is.null(names(color.use))) {
    names(color.use) <- levels(object@idents)
    color.use <- color.use[levels(object@idents) %in% as.character(union(df$source, 
                                                                         df$target))]
  }
  edge.color <- color.use[as.character(df.ordered.source$source)]
  names(edge.color) <- as.character(df.ordered.source$source)
  grid.col.ligand <- color.use[as.character(order.source$source)]
  names(grid.col.ligand) <- as.character(order.source$source)
  grid.col.receptor <- color.use[as.character(order.target$target)]
  names(grid.col.receptor) <- as.character(order.target$target)
  grid.col <- c(as.character(grid.col.ligand), as.character(grid.col.receptor))
  names(grid.col) <- order.sector

  min_prob <- min(df$prob, na.rm = TRUE)
  max_prob <- max(df$prob, na.rm = TRUE)
 
  color_gradient_func <- colorRampPalette(c("#FFB6B6", "#B6D0E5"))
  num_colors <- 20  
  colors <- color_gradient_func(num_colors)
  
  print(df.ordered.source)
  df.ordered.source$color_level <- cut(df.ordered.source$prob, breaks = num_colors, include.lowest = TRUE)
  df.ordered.source$color <- color_gradient_func(20)[as.numeric(cut((df$prob - min_prob) / (max_prob - min_prob) * (num_colors - 1), breaks = num_colors, labels = FALSE))]
  df.plot <- df.ordered.source[, c("ligand", "receptor", "prob", "color")]
  if (directional == 2) {
    link.arr.type = "triangle"
  }
  else {
    link.arr.type = "big.arrow"
  }
  circos.clear()
  chordDiagram(df.plot, order = order.sector, col =  df.ordered.source$color, 
               grid.col = grid.col, transparency = transparency, link.border = link.border, 
               directional = directional, direction.type = c("diffHeight", 
                                                             "arrows"), link.arr.type = link.arr.type, annotationTrack = "grid", 
               annotationTrackHeight = annotationTrackHeight, preAllocateTracks = list(track.height = max(strwidth(order.sector))), 
               small.gap = small.gap, big.gap = big.gap, link.visible = link.visible, 
               scale = scale, link.target.prop = link.target.prop, 
               reduce = reduce, ...)
  
  circos.track(track.index = 1, panel.fun = function(x, y) {
    xlim = get.cell.meta.data("xlim")
    xplot = get.cell.meta.data("xplot")
    ylim = get.cell.meta.data("ylim")
    sector.name = get.cell.meta.data("sector.index")
    circos.text(mean(xlim), ylim[1], sector.name, facing = "clockwise", 
                niceFacing = TRUE, adj = c(0, 0.5), cex = lab.cex)
  }, bg.border = NA)
  if (show.legend) {
    col_fun = colorRamp2(seq(min_prob, max_prob, length.out = 20), colors)
    lgd = Legend(col_fun = col_fun, title = "CCP",grid_height = unit(10, "mm"),
                 grid_width = unit(5, "mm"),title_gp = gpar(fontsize = 14, fontface = "bold"))
    ComplexHeatmap::draw(lgd, x = unit(1, "npc"), y = unit(0.9, "npc"),just = c("right","top"))
    lgd2 <- ComplexHeatmap::Legend(at = names(color.use), 
                                  type = "grid", legend_gp = grid::gpar(fill = color.use), 
                                  title = "Cell State",legend_height=5,legend_width = 2,title_gp = gpar(fontsize = 14, fontface = "bold"))
    
    ComplexHeatmap::draw(lgd2, x = unit(1, "npc") , y = unit(1, "npc"), just = c("right","top"))
    
  }
  circos.clear()
  if (!is.null(title.name)) {
    text(-0, 1.02, title.name, cex = 2)
  }
  gg <- recordPlot()
  return(gg)
}

par(mar = c(5, 6, 10, 2) + 0.1)  
my_netVisual_chord_gene(thr1_cellchat,lab.cex = 2,scale=T,title.name = "CCL pathway",signaling = "CCL" )
dev.off()

environment(my_netVisual_chord_gene) <-  environment(CellChat::netVisual_chord_gene)
pdf(".\\MDM_con_CCL_ccr5.pdf",width=15,
     height=15)


