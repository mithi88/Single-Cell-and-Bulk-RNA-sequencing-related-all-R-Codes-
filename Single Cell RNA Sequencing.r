# ============================================================
# Kidney scRNA-seq (GSE131685)
# QC -> SCT -> RPCA Integration -> Clustering
# -> Cell-type annotation -> Proximal Tubule specific DEGs
# All outputs saved in: GSE131685_RAW/output
# ============================================================

rm(list = ls()); gc()
set.seed(1234)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(Matrix)
  library(future)
  library(ggplot2)
})

# ---------------------------
# 1) PATH (DO NOT CHANGE others)
# ---------------------------
base_dir <- "D:/210107 _Farjana/1. Kidney/GSE131685_RAW"
out_dir  <- file.path(base_dir, "output_new")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

# ---------------------------
# 2) Sample folders
# ---------------------------
sample_folders <- c(
  s1 = "Kidney1",
  s2 = "Kidney2",
  s3 = "Kidney3"
)

# ---------------------------
# 3) Future settings
# ---------------------------
options(future.globals.maxSize = 16 * 1024^3)
plan(sequential)

# ---------------------------
# 4) Robust 10X loader
# ---------------------------
load_10x <- function(folder, sid) {

  d <- file.path(base_dir, folder)

  counts <- ReadMtx(
    mtx      = file.path(d, "matrix.mtx.gz"),
    features = file.path(d, "features.tsv.gz"),
    cells    = file.path(d, "barcodes.tsv.gz"),
    feature.column = 2
  )

  obj <- CreateSeuratObject(
    counts = counts,
    project = sid,
    min.cells = 3,
    min.features = 200
  )

  obj$sample_id <- sid
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj
}

# ---------------------------
# 5) Load samples
# ---------------------------
obj_list <- lapply(names(sample_folders), function(sid) {
  load_10x(sample_folders[[sid]], sid)
})
names(obj_list) <- names(sample_folders)

write.csv(
  data.frame(sample = names(obj_list),
             cells_raw = sapply(obj_list, ncol)),
  file.path(out_dir, "cells_raw.csv"),
  row.names = FALSE
)

# ---------------------------
# 6) QC filtering
# ---------------------------
obj_list <- lapply(obj_list, function(x)
  subset(x, subset = nFeature_RNA > 300 &
                   nFeature_RNA < 7000 &
                   percent.mt < 10))

write.csv(
  data.frame(sample = names(obj_list),
             cells_after_qc = sapply(obj_list, ncol)),
  file.path(out_dir, "cells_after_qc.csv"),
  row.names = FALSE
)

tmp <- merge(obj_list[[1]], y = obj_list[-1])
p <- VlnPlot(tmp, features = c("nFeature_RNA","nCount_RNA","percent.mt"), ncol = 3)
ggsave(file.path(out_dir, "QC_violin.png"), p, width = 10, height = 4, dpi = 300)
rm(tmp); gc()

# ---------------------------
# 7) SCTransform + PCA
# ---------------------------
obj_list <- lapply(obj_list, function(x){
  x <- SCTransform(x, vars.to.regress = "percent.mt",
                   conserve.memory = TRUE, verbose = FALSE)
  x <- RunPCA(x, npcs = 50, verbose = FALSE)
  x
})

# ---------------------------
# 8) SCT RPCA Integration
# ---------------------------
features <- SelectIntegrationFeatures(obj_list, nfeatures = 3000)
obj_list <- PrepSCTIntegration(obj_list, anchor.features = features)

anchors <- FindIntegrationAnchors(
  object.list = obj_list,
  normalization.method = "SCT",
  anchor.features = features,
  reduction = "rpca"
)

kidney <- IntegrateData(anchors, normalization.method = "SCT")
saveRDS(kidney, file.path(out_dir, "kidney_integrated.rds"))

# ---------------------------
# 9) Clustering & UMAP
# ---------------------------
DefaultAssay(kidney) <- "integrated"
kidney <- RunPCA(kidney, npcs = 50, verbose = FALSE)

ggsave(file.path(out_dir,"ElbowPlot.png"),
       ElbowPlot(kidney, ndims = 50),
       width = 6, height = 4, dpi = 300)

dims_use <- 1:30
kidney <- FindNeighbors(kidney, dims = dims_use)
kidney <- FindClusters(kidney, resolution = 0.6)
kidney <- RunUMAP(kidney, dims = dims_use)

ggsave(file.path(out_dir,"UMAP_clusters.png"),
       DimPlot(kidney, label = TRUE) + NoLegend(),
       width = 7, height = 5, dpi = 300)

ggsave(file.path(out_dir,"UMAP_by_sample.png"),
       DimPlot(kidney, group.by = "sample_id"),
       width = 7, height = 5, dpi = 300)

# ---------------------------
# 10) All cluster markers (Seurat v5 fix)
# ---------------------------
DefaultAssay(kidney) <- "RNA"
kidney <- NormalizeData(kidney, verbose = FALSE)
kidney <- JoinLayers(kidney, assay = "RNA")
Idents(kidney) <- "seurat_clusters"

all_markers <- FindAllMarkers(
  kidney,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(all_markers,
          file.path(out_dir,"all_cluster_markers.csv"),
          row.names = FALSE)

# ---------------------------
# 11) Kidney cell-type annotation
# ---------------------------
pt_genes   <- c("SLC34A1","SLC5A2","ALDOB","LRP2")
pod_genes  <- c("NPHS1","NPHS2","WT1","PODXL")
dt_genes   <- c("SLC12A1","UMOD")
cd_genes   <- c("AQP2","SCNN1A")
endo_genes <- c("PECAM1","VWF","KDR")
fib_genes  <- c("COL1A1","COL1A2","DCN")

kidney <- AddModuleScore(kidney, list(pt_genes),   name="Score_PT")
kidney <- AddModuleScore(kidney, list(pod_genes),  name="Score_Pod")
kidney <- AddModuleScore(kidney, list(dt_genes),   name="Score_DT")
kidney <- AddModuleScore(kidney, list(cd_genes),   name="Score_CD")
kidney <- AddModuleScore(kidney, list(endo_genes), name="Score_Endo")
kidney <- AddModuleScore(kidney, list(fib_genes),  name="Score_Fib")

score_cols <- c("Score_PT1","Score_Pod1","Score_DT1",
                "Score_CD1","Score_Endo1","Score_Fib1")
labels <- c("Proximal_Tubule","Podocyte","Distal_Tubule",
            "Collecting_Duct","Endothelial","Fibroblast")

cluster_scores <- kidney@meta.data %>%
  mutate(cluster = as.character(seurat_clusters)) %>%
  group_by(cluster) %>%
  summarise(across(all_of(score_cols), median), .groups="drop")

annotation <- cluster_scores %>%
  rowwise() %>%
  mutate(cell_type = labels[which.max(c_across(all_of(score_cols)))]) %>%
  ungroup() %>%
  select(cluster, cell_type)

write.csv(annotation,
          file.path(out_dir,"annotation.csv"),
          row.names = FALSE)

kidney$cell_type <- annotation$cell_type[
  match(as.character(kidney$seurat_clusters), annotation$cluster)
]

saveRDS(kidney, file.path(out_dir,"kidney_with_annotation.rds"))

# ---------------------------
# 12) Proximal Tubule specific DEG
# ---------------------------
pt <- subset(kidney, subset = cell_type == "Proximal_Tubule")

DefaultAssay(pt) <- "RNA"
pt <- NormalizeData(pt, verbose = FALSE)
pt <- JoinLayers(pt, assay = "RNA")
Idents(pt) <- "seurat_clusters"

pt_markers <- FindAllMarkers(
  pt,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(pt_markers,
          file.path(out_dir,"ProximalTubule_DEGs.csv"),
          row.names = FALSE)

saveRDS(pt, file.path(out_dir,"PT_final.rds"))

cat("\nDONE ✅ All outputs saved in:\n", out_dir, "\n")
