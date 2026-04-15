# Program : NEC
# step2 : cell annotation

# 0. 加载包 + 设置目录 + 导入上一步数据---------------------------------------------------------
library(patchwork)
library(Seurat)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(ggsci)
library(viridis)
library(dittoSeq)
library(egg)
library(SCP)

setwd("dataset/NEC/03_scRNA/02_scripts/")
combined_seurat <- readRDS(file = "../sc_out2/step1_qc/step1_combined_seurat.rds")
DefaultAssay(combined_seurat) <- "RNA"
combined_seurat@assays[["RNA"]] <- SeuratObject::JoinLayers(combined_seurat@assays[["RNA"]])

# 创建图片保存目录
if (!dir.exists("../sc_out2/step2_annotation")) {
  dir.create("../sc_out2/step2_annotation", recursive = TRUE)
}
outdir <- "../sc_out2/step2_annotation/"

# 1. 首先查看聚类结果 ---------------------------------------------------------
cat("当前聚类结果:\n")
cat("识别到", length(levels(combined_seurat)), "个聚类\n") # 识别到 17 个聚类
table(combined_seurat$seurat_clusters)

# 2. 查看每个聚类的基本信息 ---------------------------------------------------------
cat("\n各聚类大小:\n")
cluster_sizes <- table(combined_seurat$seurat_clusters)
print(cluster_sizes)

# 3. 查看UMAP聚类分布 ---------------------------------------------------------
# 使用SCP包绘制UMAP聚类分布
# 推荐用于初次聚类分布可视化
p1 <- CellDimPlot(combined_seurat, group.by = "seurat_clusters", reduction = "umap",
  theme_use = ggplot2::theme_void, pt.size = 0.5, label.size = 4) + ggtitle("Cell Clusters")
print(p1)
ggsave(filename = paste0(outdir, "step2_1_umap_scp.pdf"), plot = p1, width = 6.5, height = 4.2, bg = "white")
ggsave(filename = paste0(outdir, "step2_1_umap_scp.png"), plot = p1, width = 6.5, height = 4.2, bg = "white", dpi = 300)

p2 <- CellDimPlot(combined_seurat, group.by = "sample", reduction = "umap",
  theme_use = ggplot2::theme_void, pt.size = 0.5, label.size = 4) + ggtitle("Sample")
print(p2)
ggsave(filename = paste0(outdir, "step2_2_umap_sample.pdf"), plot = p2, width = 7, height = 4.2, bg = "white")
ggsave(filename = paste0(outdir, "step2_2_umap_sample.png"), plot = p2, width = 7, height = 4.2, bg = "white", dpi = 300)

p3 <- CellDimPlot(combined_seurat, group.by = "group", reduction = "umap",
  theme_use = ggplot2::theme_void, pt.size = 0.5, label.size = 4) + ggtitle("Group")
print(p3)
ggsave(filename = paste0(outdir, "step2_3_umap_group.pdf"), plot = p3, width = 6.5, height = 4.2, bg = "white")
ggsave(filename = paste0(outdir, "step2_3_umap_group.png"), plot = p3, width = 6.5, height = 4.2, bg = "white", dpi = 300)


# 4. 自动寻找每个聚类的标记基因 ---------------------------------------------------------
cat("正在寻找各聚类的标记基因...\n")

markers_auto <- FindAllMarkers(
  combined_seurat,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

cat("识别到", nrow(markers_auto), "个标记基因\n")
head(markers_auto, 10)

significant_markers <- markers_auto %>%
  dplyr::filter(p_val_adj < 0.01 & avg_log2FC > 0.5)

cat("严格筛选后得到", nrow(significant_markers), "个标记基因\n")

top10_markers <- significant_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 10, wt = avg_log2FC) %>%
  dplyr::arrange(cluster, desc(avg_log2FC))

write.csv(top10_markers, file = paste0(outdir, "step4_top10_markers_per_cluster.csv"), row.names = FALSE)
print(top10_markers, n = 50)

marker_sets_major <- list(
  "Epithelial" = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN4"),
  "Myeloid" = c("LST1", "TYROBP", "LYZ", "FCN1", "S100A8", "CTSS"),
  "Lymphoid" = c("TRAC", "CD3D", "NKG7", "GNLY", "MS4A1", "CD79A"),
  "Endothelial" = c("PECAM1", "VWF", "KDR", "CDH5", "CLDN5", "RAMP2"),
  "Stromal" = c("COL1A1", "DCN", "LUM", "ACTA2", "RGS5", "PDGFRB")
)

# 4b. 按 major 大类检查 marker 基因（DotPlot 快速核对）
markers_major_all <- unique(unlist(marker_sets_major, use.names = FALSE))
markers_major_present <- markers_major_all[markers_major_all %in% rownames(combined_seurat)]
write.csv(
  data.frame(gene = markers_major_all, present_in_data = markers_major_all %in% rownames(combined_seurat)),
  file = paste0(outdir, "step2_major_marker_gene_presence.csv"),
  row.names = FALSE
)

# 只对cluster进行聚类（纵坐标聚类，横坐标gene顺序保持不变）
library(dendextend) # 用于提取层次聚类顺序

# 1. 提取DotPlot底层数据
dot_data <- DotPlot(
  combined_seurat,
  features = markers_major_present,
  group.by = "seurat_clusters",
  cols = c("lightgrey", "#0072B2"),
  dot.scale = 6
)$data

# 2. 生成聚类：只对cluster（ident）进行基于表达量的层次聚类，不动gene顺序
dot_mat <- reshape2::acast(dot_data, id ~ features.plot, value.var = "avg.exp", fill = 0)
d_cluster <- dist(dot_mat)
hc_cluster <- hclust(d_cluster)
cluster_order <- hc_cluster$labels[hc_cluster$order]

dot_data$id <- factor(dot_data$id, levels = cluster_order)
dot_data$features.plot <- factor(dot_data$features.plot, levels = markers_major_present)

# 3. 绘制聚类后的点图（只聚类cluster）
p_major_dot <- ggplot(dot_data, aes(x = features.plot, y = id)) +
    geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
    scale_color_gradient(low = "lightgrey", high = "#0072B2") +
    RotatedAxis() +
    ggtitle("Major marker genes by cluster") +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(x = "Marker gene", y = "Cluster", size = "Pct Exp", color = "Avg Expr (scaled)")
print(p_major_dot)
ggsave(filename = paste0(outdir, "step2_major_markers_dotplot_by_cluster.png"), 
        plot = p_major_dot, width = 12, height = 4.5, dpi = 300, bg = "white")
ggsave(filename = paste0(outdir, "step2_major_markers_dotplot_by_cluster.pdf"), 
        plot = p_major_dot, width = 12, height = 4.5, bg = "white")

annotation_results <- data.frame()
for (clust in unique(top10_markers$cluster)) {
  clust_genes <- top10_markers$gene[top10_markers$cluster == clust]
  for (cell_type in names(marker_sets_major)) {
    known_genes <- marker_sets_major[[cell_type]]
    overlap <- length(intersect(clust_genes, known_genes))
    total_known <- length(known_genes)
    score <- overlap / total_known
    annotation_results <- rbind(annotation_results,
      data.frame(cluster = clust, cell_type = cell_type, overlap_score = score,
                 overlap_genes = paste(intersect(clust_genes, known_genes), collapse = ", ")))
  }
}

best_annotation <- annotation_results %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 3, wt = overlap_score) %>%
  dplyr::arrange(cluster, desc(overlap_score))

print(best_annotation, n = 30)
write.csv(best_annotation, file = paste0(outdir, "step4_auto_annotation_candidates.csv"), row.names = FALSE)

final_annotations <- c(
  "0" = "Lymphoid",
  "1" = "Lymphoid",
  "2" = "Lymphoid",
  "3" = "Epithelial",
  "4" = "Lymphoid",
  "5" = "Myeloid",
  "6" = "Myeloid",
  "7" = "Lymphoid",
  "8" = "Stromal",
  "9" = "Endothelial",
  "10" = "Myeloid",
  "11" = "Epithelial",
  "12" = "Endothelial",
  "13" = "Lymphoid",
  "14" = "Lymphoid",
  "15" = "Cycling",
  "16" = "Erythroid"
)

combined_seurat <- RenameIdents(combined_seurat, final_annotations)
combined_seurat$celltype <- Idents(combined_seurat)

combined_seurat <- AddModuleScore(combined_seurat, features = marker_sets_major, name = "LineageScore")
cycling_cells <- WhichCells(combined_seurat, idents = "Cycling")
score_cols <- paste0("LineageScore", seq_along(marker_sets_major))
scores <- as.matrix(combined_seurat@meta.data[cycling_cells, score_cols, drop = FALSE])
cycling_lineage <- names(marker_sets_major)[max.col(scores, ties.method = "first")]
combined_seurat$celltype <- as.character(combined_seurat$celltype)
combined_seurat$celltype[cycling_cells] <- cycling_lineage
Idents(combined_seurat) <- combined_seurat$celltype
write.csv(as.data.frame(table(seurat_clusters = combined_seurat$seurat_clusters[cycling_cells], reassigned_lineage = cycling_lineage)),
          file = paste0(outdir, "step4_cycling_cluster_reassignment_counts.csv"), row.names = FALSE)
combined_seurat <- subset(combined_seurat, cells = rownames(combined_seurat@meta.data)[combined_seurat$celltype != "Erythroid"])
Idents(combined_seurat) <- combined_seurat$celltype

celltypes <- sort(unique(as.character(combined_seurat$celltype)))
my_colors <- dittoColors()[seq_along(celltypes)]
names(my_colors) <- celltypes

# 换用CellDimPlot出图，风格更极简（去除背景等，paper-ready）
final_umap <- CellDimPlot(combined_seurat, group.by = "celltype", reduction = "umap",
  label.size = 3.5, pt.size = 0.5,
  theme_use = "theme_blank") + 
  ggtitle("Cell Type Annotations")

print(final_umap)
ggsave(filename = paste0(outdir, "step4_final_annotated_umap.pdf"), plot = final_umap, width = 4.8, height = 3.7, bg = "white")
ggsave(filename = paste0(outdir, "step4_final_annotated_umap.png"), plot = final_umap, width = 4.8, height = 3.7, bg = "white", dpi = 300)


# ==== 细分注释实现示例 ====
# 这里给出一个可直接运行的“major→minor”细分方案（module score + 最大得分归类）。
# 说明：
# - 不改动 major 的 `celltype`（用于后续大类分析），新增 `celltype_minor` 供更细分展示/下游使用
# - 上皮细分中额外加入 NEC 常见的炎症/再生相关 program（DUOX2/LCN2/REG/OLFM4 等）

combined_seurat$celltype_major <- combined_seurat$celltype
combined_seurat$celltype_minor <- NA_character_

marker_sets_minor_lymphoid <- list(
  "CD4T" = c("CD3D", "CD3E", "TRAC", "IL7R", "CCR7", "TCF7", "LTB", "MAL"),
  "CD8T" = c("CD3D", "CD3E", "TRAC", "CD8A", "CD8B", "GZMK", "CCL5", "CST7"),
  "Treg" = c("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "TNFRSF4", "BATF"),
  "NK" = c("NKG7", "GNLY", "PRF1", "GZMB", "CTSW", "KLRD1", "KLRF1"),
  "Bcell" = c("MS4A1", "CD79A", "CD79B", "CD19", "CD74", "BANK1", "CD37"),
  "Plasma" = c("MZB1", "XBP1", "JCHAIN", "SDC1", "IGHG1", "IGKC", "PRDM1")
)

marker_sets_minor_myeloid <- list(
  "Monocyte" = c("FCN1", "S100A8", "S100A9", "LYZ", "LST1", "VCAN", "CTSS"),
  "Macrophage" = c("C1QA", "C1QB", "C1QC", "APOE", "MARCO", "MSR1", "CD68"),
  "cDC2" = c("CD1C", "FCER1A", "CLEC10A", "CST3", "ITGAX", "HLA-DRA"),
  "MigratoryDC" = c("LAMP3", "CCR7", "FSCN1", "IDO1", "CCL17", "CCL22"),
  "Neutrophil" = c("CSF3R", "CXCR2", "FCGR3B", "LTF", "S100A8", "S100A9", "MPO")
)

marker_sets_minor_epithelial <- list(
  "Stem" = c("LGR5", "OLFM4", "ASCL2", "SMOC2", "SOX9", "MKI67"),
  "Enterocyte" = c("ALDOB", "APOA4", "FABP1", "SI", "SLC26A3", "APOA1"),
  "Best4" = c("BEST4", "OTOP2", "CA7", "CFTR", "GUCA2A", "GUCA2B"),
  "Goblet" = c("MUC2", "SPINK4", "CLCA1", "FCGBP", "TFF3", "AGR2"),
  "Paneth" = c("LYZ", "DEFA5", "DEFA6", "REG3A", "REG3G", "PLA2G2A"),
  "Tuft" = c("DCLK1", "POU2F3", "TRPM5", "AVIL", "IL25", "GFI1B"),
  "EEC" = c("CHGA", "CHGB", "NEUROD1", "TPH1", "PAX6", "SST"),
  "Inflammatory" = c("DUOX2", "LCN2", "REG1A", "REG4", "IFI27", "ISG15", "CXCL8", "CXCL1")
)

marker_sets_minor_endothelial <- list(
  "VascularEC" = c("PECAM1", "KDR", "FLT1", "EMCN", "PLVAP", "ESM1", "VWF"),
  "LymphaticEC" = c("PROX1", "PDPN", "LYVE1", "FLT4", "CCL21", "FOXC2")
)

marker_sets_minor_stromal <- list(
  "Fibroblast" = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FBLN1", "PDGFRA"),
  "Myofibroblast" = c("ACTA2", "TAGLN", "MYL9", "CNN1", "TPM2", "CALD1"),
  "Pericyte" = c("RGS5", "PDGFRB", "CSPG4", "MCAM", "NOTCH3", "DES"),
  "SmoothMuscle" = c("MYH11", "ACTG2", "CNN1", "TAGLN", "CALD1", "MYLK")
)

lymphoid_cells <- WhichCells(combined_seurat, idents = "Lymphoid")
myeloid_cells <- WhichCells(combined_seurat, idents = "Myeloid")
epithelial_cells <- WhichCells(combined_seurat, idents = "Epithelial")
endothelial_cells <- WhichCells(combined_seurat, idents = "Endothelial")
stromal_cells <- WhichCells(combined_seurat, idents = "Stromal")


seurat_lym <- AddModuleScore(subset(combined_seurat, cells = lymphoid_cells), features = marker_sets_minor_lymphoid, name = "LymphoidSubScore")
lym_scores <- as.matrix(seurat_lym@meta.data[, paste0("LymphoidSubScore", seq_along(marker_sets_minor_lymphoid)), drop = FALSE])
combined_seurat$celltype_minor[lymphoid_cells] <- names(marker_sets_minor_lymphoid)[max.col(lym_scores, ties.method = "first")]

seurat_mye <- AddModuleScore(subset(combined_seurat, cells = myeloid_cells), features = marker_sets_minor_myeloid, name = "MyeloidSubScore")
mye_scores <- as.matrix(seurat_mye@meta.data[, paste0("MyeloidSubScore", seq_along(marker_sets_minor_myeloid)), drop = FALSE])
combined_seurat$celltype_minor[myeloid_cells] <- names(marker_sets_minor_myeloid)[max.col(mye_scores, ties.method = "first")]

seurat_epi <- AddModuleScore(subset(combined_seurat, cells = epithelial_cells), features = marker_sets_minor_epithelial, name = "EpiSubScore")
epi_scores <- as.matrix(seurat_epi@meta.data[, paste0("EpiSubScore", seq_along(marker_sets_minor_epithelial)), drop = FALSE])
combined_seurat$celltype_minor[epithelial_cells] <- names(marker_sets_minor_epithelial)[max.col(epi_scores, ties.method = "first")]

seurat_endo <- AddModuleScore(subset(combined_seurat, cells = endothelial_cells), features = marker_sets_minor_endothelial, name = "EndoSubScore")
endo_scores <- as.matrix(seurat_endo@meta.data[, paste0("EndoSubScore", seq_along(marker_sets_minor_endothelial)), drop = FALSE])
combined_seurat$celltype_minor[endothelial_cells] <- names(marker_sets_minor_endothelial)[max.col(endo_scores, ties.method = "first")]

seurat_str <- AddModuleScore(subset(combined_seurat, cells = stromal_cells), features = marker_sets_minor_stromal, name = "StromalSubScore")
str_scores <- as.matrix(seurat_str@meta.data[, paste0("StromalSubScore", seq_along(marker_sets_minor_stromal)), drop = FALSE])
combined_seurat$celltype_minor[stromal_cells] <- names(marker_sets_minor_stromal)[max.col(str_scores, ties.method = "first")]

write.csv(as.data.frame(table(celltype_major = combined_seurat$celltype_major, celltype_minor = combined_seurat$celltype_minor)),
          file = paste0(outdir, "step4_major_minor_crosstab.csv"), row.names = FALSE)
write.csv(as.data.frame(table(celltype_minor = combined_seurat$celltype_minor)),
          file = paste0(outdir, "step4_minor_subtype_counts.csv"), row.names = FALSE)

minor_levels <- c(names(marker_sets_minor_epithelial), names(marker_sets_minor_myeloid), names(marker_sets_minor_lymphoid), names(marker_sets_minor_endothelial), names(marker_sets_minor_stromal))
combined_seurat$celltype_minor <- factor(combined_seurat$celltype_minor, levels = minor_levels)
minor_umap <- CellDimPlot(combined_seurat, group.by = "celltype_minor", reduction = "umap",
  label.size = 2.8, pt.size = 0.45,
  theme_use = "theme_blank") +
  ggtitle("Cell subtype annotations")
print(minor_umap)
ggsave(filename = paste0(outdir, "step4_minor_annotated_umap.pdf"), plot = minor_umap, width = 12, height = 4.8, bg = "white")
ggsave(filename = paste0(outdir, "step4_minor_annotated_umap.png"), plot = minor_umap, width = 12, height = 4.8, bg = "white", dpi = 300)

# 去掉CD45 dep的对照样本: sample名称后缀为 _Neonatal_CD45_dep，保存为最终 seurat_final
table(combined_seurat$sample) 
seurat_final <- subset(combined_seurat, cells = rownames(combined_seurat@meta.data)[!grepl("_Neonatal_CD45_dep$", combined_seurat$sample)])
table(seurat_final$sample) 

# 保存最终注释的Seurat对象
saveRDS(seurat_final, file = paste0(outdir, "step4_annotated_final_seurat.rds"))
saveRDS(combined_seurat, file = paste0(outdir, "step4_annotated_combined_seurat.rds"))

cat("\n=== 注释完成 ===\n")
cat("总细胞数:", ncol(seurat_final), "\n")
cat("注释的细胞类型数:", length(unique(Idents(seurat_final))), "\n")
cat("细胞类型分布:\n")
print(table(Idents(seurat_final)))

annotation_map <- seurat_final@meta.data %>%
  dplyr::transmute(original_cluster = as.character(seurat_clusters), celltype_major = as.character(celltype_major), celltype_minor = as.character(celltype_minor)) %>%
  dplyr::group_by(original_cluster) %>%
  dplyr::summarise(
    celltype_major = names(sort(table(celltype_major), decreasing = TRUE))[1],
    celltype_minor = names(sort(table(celltype_minor), decreasing = TRUE))[1],
    n_cells = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(as.numeric(original_cluster))
write.csv(annotation_map, file = paste0(outdir, "step4_final_annotations_cluster_to_major_minor.csv"), row.names = FALSE)


## 可视化
## 用CellDimPlot绘制major和minor的UMAP，整体和 group 的UMAP


p1 <- CellDimPlot(seurat_final, group.by = "celltype_major", reduction = "umap",
  label.size = 2.8, pt.size = 0.45, 
  theme_use = ggplot2::theme_void) +
  ggtitle("Cell type major annotations")
print(p1)
ggsave(filename = paste0(outdir, "step4_major_annotated_umap2.pdf"), plot = p1, width = 4.8, height = 3.7, bg = "white")
ggsave(filename = paste0(outdir, "step4_major_annotated_umap.png"), plot = p1, width = 4.8, height = 3.7, bg = "white", dpi = 300)

p2 <- CellDimPlot(seurat_final, group.by = "celltype_minor", reduction = "umap",
  label.size = 2.8, pt.size = 0.45, #theme_use = "theme_blank", 
  theme_use = ggplot2::theme_void) +
  ggtitle("Cell type minor annotations")
print(p2)
ggsave(filename = paste0(outdir, "step4_minor_annotated_umap.pdf"), plot = p2, width = 7, height = 3.7, bg = "white")
ggsave(filename = paste0(outdir, "step4_minor_annotated_umap.png"), plot = p2, width = 7, height = 3.7, bg = "white", dpi = 300)

p3 <- DimPlot(seurat_final, group.by = "celltype_major", reduction = "umap", split.by = "group",
  cols = major_colors, label = TRUE, label.size = 2.8, pt.size = 0.45) + theme_classic()
print(p3)
ggsave(filename = paste0(outdir, "step4_major_annotated_umap_by_group.pdf"), plot = p3, width = 8, height = 3.7, bg = "white")
ggsave(filename = paste0(outdir, "step4_major_annotated_umap_by_group.png"), plot = p3, width = 8, height = 3.7, bg = "white", dpi = 300)

p4 <- CellDimPlot(seurat_final, group.by = "celltype_minor", reduction = "umap", split.by = "group",
  label.size = 2.8, pt.size = 0.45, legend.position = "none", cells.highlight = TRUE,
  theme_use = "theme_blank") 
print(p4)
ggsave(filename = paste0(outdir, "step4_minor_annotated_umap_by_group.pdf"), plot = p4, width = 8, height = 3.7, bg = "white")
ggsave(filename = paste0(outdir, "step4_minor_annotated_umap_by_group.png"), plot = p4, width = 8, height = 3.7, bg = "white", dpi = 300)

## 输出一个表格，统计每个group中每个细胞类型的数量
table(seurat_final$group, seurat_final$celltype_major)
table(seurat_final$group, seurat_final$celltype_minor)
# 保存为csv文件
write.csv(table(seurat_final$group, seurat_final$celltype_major), file = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_group.csv"))
write.csv(table(seurat_final$group, seurat_final$celltype_minor), file = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_group.csv"))


p5 <- CellStatPlot(seurat_final, group.by = "group", stat.by = "celltype_major",
             plot_type = "bar")  # 或 "ring" / "bar"
print(p5)
ggsave(filename = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_group.png"), plot = p5, width = 3.2, height = 3.6, bg = "white", dpi = 300)
ggsave(filename = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_group.pdf"), plot = p5, width = 3.2, height = 3.6, bg = "white")

p6 <- CellStatPlot(seurat_final, group.by = "group", stat.by = "celltype_minor",
             plot_type = "bar")  # 或 "ring" / "bar"
print(p6)
ggsave(filename = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_group.png"), plot = p6, width = 5, height = 4.5, bg = "white", dpi = 300)
ggsave(filename = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_group.pdf"), plot = p6, width = 5, height = 4.5, bg = "white")


# 按 group 顺序排列 sample 水平
# 设定 sample 按 group 排序的 levels，保证 CellStatPlot 统计列顺序一致
sample_levels <- unique(seurat_final$sample[order(seurat_final$group)])
seurat_final$sample <- factor(seurat_final$sample, levels = sample_levels)
p6 <- CellStatPlot(
  seurat_final, 
  group.by = "sample", 
  stat.by = "celltype_major",
  plot_type = "bar"
) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
print(p6)
ggsave(filename = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_sample.png"), plot = p6, width = 6, height = 6, bg = "white", dpi = 300)
ggsave(filename = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_sample.pdf"), plot = p6, width = 6, height = 6, bg = "white")

p7 <- CellStatPlot(
  seurat_final, 
  group.by = "sample", 
  stat.by = "celltype_minor",
  plot_type = "bar"
) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
print(p7)
ggsave(filename = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_sample.png"), plot = p7, width = 8, height = 6, bg = "white", dpi = 300)
ggsave(filename = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_sample.pdf"), plot = p7, width = 8, height = 6, bg = "white")


p8 <- CellStatPlot(seurat_final, group.by = "group", stat.by = "celltype_major",
             plot_type = "ring", theme_use = ggplot2::theme_void)  # 或 "ring" / "bar"
print(p8)
ggsave(filename = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_group_ring.png"), plot = p8, width = 4.5, height = 3.6, bg = "white", dpi = 300)
ggsave(filename = paste0(outdir, "step4_major_annotated_cell_stat_plot_by_group_ring.pdf"), plot = p8, width = 4.5, height = 3.6, bg = "white")

p9 <- CellStatPlot(seurat_final, group.by = "group", stat.by = "celltype_minor",
             plot_type = "ring", theme_use = ggplot2::theme_void)  # 或 "ring" / "bar"
print(p9)
ggsave(filename = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_group_ring.png"), plot = p9, width = 5.5, height = 4.5, bg = "white", dpi = 300)
ggsave(filename = paste0(outdir, "step4_minor_annotated_cell_stat_plot_by_group_ring.pdf"), plot = p9, width = 5.5, height = 4.5, bg = "white")


## major 的 marker gene表达热图和umap图

# Figure heatmap: row-scaled [-2,2], genes clustered within each major block
major_levels_plot <- c("Epithelial", "Myeloid", "Lymphoid", "Endothelial", "Stromal")
major_colors <- c(
  "Epithelial" = "#99ccff",
  "Myeloid" = "#336699",
  "Lymphoid" = "#99cc66",
  "Endothelial" = "#339933",
  "Stromal" = "#ffcc66"
)
seurat_final$celltype_major <- factor(as.character(seurat_final$celltype_major), levels = major_levels_plot)
genes_hm <- unique(unlist(marker_sets_major, use.names = FALSE))
genes_hm <- genes_hm[genes_hm %in% rownames(seurat_final)]
mat <- AverageExpression(seurat_final, assays = "RNA", features = genes_hm, group.by = "celltype_major", verbose = FALSE)$RNA
major_lvls2 <- intersect(colnames(mat), names(marker_sets_major))
mat <- mat[, major_lvls2, drop = FALSE]
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0
mat_z[mat_z > 2] <- 2
mat_z[mat_z < -2] <- -2
gene_major <- data.frame(
  major = rep(names(marker_sets_major), times = sapply(marker_sets_major, length)),
  gene = unlist(marker_sets_major, use.names = FALSE),
  stringsAsFactors = FALSE
) %>% dplyr::filter(.data$gene %in% rownames(mat_z), .data$major %in% major_lvls2) %>% dplyr::distinct(.data$gene, .data$major)
major_of_gene <- setNames(gene_major$major, gene_major$gene)[rownames(mat_z)]
ord_all <- character()
gaps_row <- integer()
acc <- 0L
for (mj in major_lvls2) {
  g <- rownames(mat_z)[major_of_gene == mj]
  if (length(g) > 1) g <- g[hclust(dist(mat_z[g, , drop = FALSE]))$order]
  ord_all <- c(ord_all, g)
  acc <- acc + length(g)
  gaps_row <- c(gaps_row, acc)
}
if (length(gaps_row) >= 1) gaps_row <- gaps_row[-length(gaps_row)]
mat_z2 <- mat_z[ord_all, , drop = FALSE]
major_cols2 <- setNames(as.character(major_colors[major_lvls2]), major_lvls2)
anno_row <- data.frame(Major = as.character(major_of_gene[ord_all]), row.names = ord_all, stringsAsFactors = FALSE)
anno_row <- anno_row[!is.na(anno_row$Major), , drop = FALSE]
mat_z2 <- mat_z2[rownames(anno_row), , drop = FALSE]
anno_row$Major <- factor(anno_row$Major, levels = major_lvls2)
bk <- c(seq(-2, -0.1, by = 0.02), seq(0, 2, by = 0.02))
pheatmap::pheatmap(
  mat_z2,
  cluster_rows = FALSE, cluster_cols = FALSE,
  show_colnames = TRUE, show_rownames = TRUE, border_color = NA,
  color = c(colorRampPalette(c("#2166ac", "#f7fbff"))(length(bk)/2), colorRampPalette(c("#f7fbff", "#b2182b"))(length(bk)/2)),
  breaks = bk, annotation_row = anno_row, annotation_colors = list(Major = major_cols2),
  annotation_names_row = FALSE, annotation_names_col = TRUE, gaps_row = gaps_row,
  fontsize = 10, fontsize_row = 7, fontsize_col = 10,
  filename = paste0(outdir, "step4_major_marker_heatmap_figureya.png"),
  width = 4.8, height = max(6, 0.14 * nrow(mat_z2))
)
pheatmap::pheatmap(
  mat_z2,
  cluster_rows = FALSE, cluster_cols = FALSE,
  show_colnames = TRUE, show_rownames = TRUE, border_color = NA,
  color = c(colorRampPalette(c("#2166ac", "#f7fbff"))(length(bk)/2), colorRampPalette(c("#f7fbff", "#b2182b"))(length(bk)/2)),
  breaks = bk, annotation_row = anno_row, annotation_colors = list(Major = major_cols2),
  annotation_names_row = FALSE, annotation_names_col = TRUE, gaps_row = gaps_row,
  fontsize = 10, fontsize_row = 7, fontsize_col = 10,
  filename = paste0(outdir, "step4_major_marker_heatmap_figureya.pdf"),
  width = 4.8, height = max(6, 0.14 * nrow(mat_z2))
)

# Nebulosa UMAP: marker gene density on UMAP
if ("umap" %in% names(seurat_final@reductions) && requireNamespace("Nebulosa", quietly = TRUE)) {
  genes_nb <- unlist(lapply(marker_sets_major, function(x) x[seq_len(min(2, length(x)))]), use.names = FALSE)
  genes_nb <- genes_nb[genes_nb %in% rownames(seurat_final)]
  p_nb_list <- lapply(genes_nb, function(g) Nebulosa::plot_density(seurat_final, features = g, reduction = "umap", size = 0.45, joint = FALSE) + ggtitle(g))
  p_nb <- wrap_plots(p_nb_list, ncol = min(2L, length(p_nb_list))) 
  ggsave(filename = paste0(outdir, "step4_umap_nebulosa_major_markers_figureya.png"), plot = p_nb, width = 8, height = 14, dpi = 320, bg = "white")
  ggsave(filename = paste0(outdir, "step4_umap_nebulosa_major_markers_figureya.pdf"), plot = p_nb, width = 8, height = 14, bg = "white")
}



