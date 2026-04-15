# Multi-Omics Analysis Pipeline for NEC Research

本项目提供了一套完整的生物信息学分析工作流，用于处理和整合 **16S 微生物组**、**单细胞转录组 (scRNA-seq)** 以及 **Bulk 转录组/蛋白质组** 数据。该流程主要针对新生儿坏死性小肠结肠炎（NEC）等疾病模型中的跨模态生物标志物发现。

## 主要模块说明

### 1. 16S 微生物组预处理 (`prepare_16s.py`)
- **功能**: 自动化处理 16S rRNA 测序数据。
- **特性**: 
  - 支持多数据集（如 PRJEB6345, PRJNA241129 等）的一键式处理。
  - 包含库大小过滤、特征流行度清洗以及序列哈希化（MD5），确保不同研究间特征的可比性。
  - 自动生成数据质量控制（QC）报告。

### 2. 单细胞注释与分析 (`step2_cell_annotation_ref_scripts2.R`)
- **功能**: 基于 Seurat 框架的单细胞亚群鉴定。
- **特性**:
  - 实现多样本整合与批次效应校正。
  - 包含一套完整的细胞类型 Marker 基因验证流程（上皮细胞、骨髓细胞、淋巴细胞等）。
  - 提供高质量的可视化输出，包括 UMAP、Marker 热图及基因密度图（Nebulosa）。

### 3. 多组学桥接与一致性分析
- **`compare_bulk_to_16s_modules.R`**: 
  - 将 16S 预测的 MetaCyc 代谢模块与 Bulk 转录组的 Hallmark/GO 通路进行匹配。
  - 识别在不同组学层面表现一致的调节方向（Co-regulation）。
- **`14_make_bridge_figures.R`**:
  - 生成核心出版级图表，展示组学间的“桥接”关联。
  - 包含 ssGSEA 得分分布图、网络关联图及共识热图。

## 快速开始

### 环境配置
- **Python**: 3.8+
- **R**: 4.2.0+ (建议使用 Bioconductor 3.16+)

### 运行示例
```bash
# 1. 预处理16S数据
python scripts/prepare_16s.py --asv-group ./raw_data --out ./processed_data

# 2. 运行多组学对比分析
Rscript scripts/compare_bulk_to_16s_modules.R --bulk_dataset GSE297483