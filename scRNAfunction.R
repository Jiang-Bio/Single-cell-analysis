scRNAprocessPipeline <- function(SRR_filedir,
                                 min.cells = 3,
                                 min.features = 200,
                                 percent.mt.cutoff = 10,
                                 nFeature_RNA.cutoff = 200,
                                 nfeatures = 2000,
                                 docluster = FALSE,
                                 doplot = FALSE,
                                 plotpath = "~/",
                                 mycolor = NULL) {
  #' Single-cell RNA-seq processing pipeline using Seurat and Harmony
  #'
  #' @param SRR_filedir Character. Path to CellRanger output folder (matrix.mtx, genes.tsv, barcodes.tsv)
  #' @param min.cells Numeric. Minimum number of cells expressing a gene
  #' @param min.features Numeric. Minimum number of genes expressed per cell
  #' @param percent.mt.cutoff Numeric. Max mitochondrial percentage per cell
  #' @param nFeature_RNA.cutoff Numeric. Min features per cell
  #' @param nfeatures Numeric. Number of variable features for downstream analysis
  #' @param docluster Logical. Whether to perform clustering and marker identification
  #' @param doplot Logical. Whether to generate UMAP plots
  #' @param plotpath Character. Folder path to save plots
  #' @param mycolor Character vector. Colors for clusters
  #'
  #' @return List with:
  #'   - scRNA1: Seurat object after processing
  #'   - scRNA1.markers: Cluster marker genes (if docluster = TRUE)
  
  library(Seurat)
  library(dplyr)
  library(harmony)
  library(ggplot2)
  library(glue)
  library(patchwork)
  counts <- Read10X(data.dir = SRR_filedir)
  scRNA1 <- CreateSeuratObject(counts = counts,
                               min.cells = min.cells,
                               min.features = min.features)
  scRNA1[["percent.mt"]] <- PercentageFeatureSet(scRNA1, pattern = "^MT-")
  scRNA1 <- subset(scRNA1,
                   subset = nFeature_RNA > nFeature_RNA.cutoff & percent.mt < percent.mt.cutoff)
  scRNA1 <- NormalizeData(scRNA1)
  scRNA1 <- FindVariableFeatures(scRNA1, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE)
  scRNA1 <- ScaleData(scRNA1)
  scRNA1 <- RunPCA(scRNA1, verbose = FALSE)
  if("orig.ident" %in% colnames(scRNA1@meta.data)) {
    scRNA1 <- RunHarmony(scRNA1, group.by.vars = "orig.ident", plot_convergence = TRUE)
  } else {
    warning("meta.data中没有 'orig.ident' 列，跳过Harmony批次校正")
  }
  scRNA1 <- RunUMAP(scRNA1, reduction = "harmony", dims = 1:20)
  scRNA1 <- FindNeighbors(scRNA1, reduction = "harmony", dims = 1:20)
  scRNA1 <- FindClusters(scRNA1, resolution = 0.6, graph.name = "RNA_snn")
  
  scRNA1.markers <- NULL
  if (docluster) {
    scRNA1.markers <- FindAllMarkers(scRNA1,
                                     only.pos = TRUE,
                                     min.pct = 0.25,
                                     logfc.threshold = 0.25) %>%
      group_by(cluster) %>%
      slice_max(n = 2, order_by = avg_log2FC)
  }
  
  if (doplot) {
    if(is.null(mycolor)) {
      mycolor <- scales::hue_pal()(length(unique(scRNA1$seurat_clusters)))
    }
    
    p1 <- DimPlot(scRNA1, group.by = "seurat_clusters", label = TRUE, cols = mycolor)
    if("orig.ident" %in% colnames(scRNA1@meta.data)) {
      p2 <- DimPlot(scRNA1, group.by = "seurat_clusters", label = TRUE,
                    split.by = "orig.ident", pt.size = 0.5, label.size = 3,
                    label.box = FALSE, reduction = "umap", repel = TRUE,
                    cols = mycolor, raster = FALSE) +
        guides(color = guide_legend(ncol = 1, override.aes = list(size = 2))) +
        NoLegend()
    } else {
      p2 <- NULL
      warning("meta.data中没有 'orig.ident' 列，跳过分组绘图")
    }
    p <- if(!is.null(p2)) p1 + p2 else p1
    ggsave(filename = glue("{plotpath}/scRNAprocessPipeline.pdf"), plot = p, width = 14, height = 7)
  }
  
  return(list(scRNA1 = scRNA1, scRNA1.markers = scRNA1.markers))
}
