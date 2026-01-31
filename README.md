# microOrdination

## 微生物群落多维降维分析R包

`microOrdination` 是一个功能强大的R包，专门用于微生物组数据的降维分析和可视化。该包集成了**15种**主流降维方法，提供数据预处理、统计检验和高质量可视化功能。

---

## 🌟 主要特性

### ✅ 15种降维方法

1. **PCA** - 主成分分析 (Principal Component Analysis)
2. **PCoA** - 主坐标分析 (Principal Coordinates Analysis)
3. **NMDS** - 非度量多维尺度分析 (Non-metric Multidimensional Scaling)
4. **t-SNE** - t-分布随机邻域嵌入 (t-Distributed Stochastic Neighbor Embedding)
5. **UMAP** - 均匀流形逼近和投影 (Uniform Manifold Approximation and Projection)
6. **CA** - 对应分析 (Correspondence Analysis)
7. **DCA** - 去趋势对应分析 (Detrended Correspondence Analysis)
8. **CCA** - 典范对应分析 (Canonical Correspondence Analysis)
9. **RDA** - 冗余分析 (Redundancy Analysis)
10. **db-RDA** - 基于距离的冗余分析 (Distance-based Redundancy Analysis)
11. **MDS** - 经典多维尺度分析 (Classical Multidimensional Scaling)
12. **LDA** - 线性判别分析 (Linear Discriminant Analysis)
13. **PLS-DA** - 偏最小二乘判别分析 (Partial Least Squares Discriminant Analysis)
14. **kPCA** - 核主成分分析 (Kernel PCA)
15. **ICA** - 独立成分分析 (Independent Component Analysis)

### ✅ 数据预处理功能

- **7种数据转换方法**: log, sqrt, 相对丰度, CLR, Hellinger, 存在-缺失
- **4种标准化方法**: TSS, CSS, TMM, RLE
- **数据过滤**: 低丰度和低流行度特征过滤
- **稀疏化处理**: Rarefaction

### ✅ 统计检验

- PERMANOVA (置换多变量方差分析)
- ANOSIM (相似性分析)
- MRPP (多响应置换程序)
- Beta分散度检验
- Mantel检验
- 成对比较
- Alpha多样性分析
- 指示物种分析

### ✅ 高质量可视化

- 出版级质量图形
- 自定义颜色和形状
- 置信椭圆
- 碎石图
- 多方法对比图
- 环境变量向量图

---

## 📦 安装

### 从本地安装

```r
# 安装devtools（如果尚未安装）
install.packages("devtools")

# 从本地目录安装
devtools::install("/Users/weiweicai/vs code/microOrdination")
```

### 安装依赖包

```r
# 必需包
install.packages(c("vegan", "ggplot2", "ape", "ade4", "MASS", 
                   "RColorBrewer", "gridExtra", "scales"))

# 可选包（用于特定方法）
install.packages(c("Rtsne", "umap"))
```

---

## 🚀 快速开始

### 基础使用示例

```r
library(microOrdination)

# 1. 准备数据
set.seed(123)
# OTU表：行为样本，列为OTU/ASV
otu_data <- matrix(rpois(2000, lambda = 10), nrow = 20, ncol = 100)
rownames(otu_data) <- paste0("Sample", 1:20)
colnames(otu_data) <- paste0("OTU", 1:100)

# 样本元数据
metadata <- data.frame(
  Sample = rownames(otu_data),
  Group = rep(c("Control", "Treatment1", "Treatment2", "Treatment3"), each = 5),
  Time = rep(c("Day0", "Day7", "Day14", "Day21"), times = 5)
)

# 2. 数据预处理
# 转换为相对丰度
otu_rel <- transform_data(otu_data, method = "relabund")

# 过滤低丰度特征
otu_filtered <- filter_features(otu_rel, min_prevalence = 0.1)

# 3. 运行降维分析
# PCA
pca_result <- run_ordination(otu_filtered, method = "pca", transform = "log")

# NMDS
nmds_result <- run_ordination(otu_filtered, method = "nmds", distance = "bray")

# PCoA
pcoa_result <- run_ordination(otu_filtered, method = "pcoa", distance = "bray")

# t-SNE
tsne_result <- run_ordination(otu_filtered, method = "tsne")

# UMAP
umap_result <- run_ordination(otu_filtered, method = "umap")

# 4. 可视化
# 单个图
p1 <- plot_ordination(pca_result, metadata, 
                     color_by = "Group", 
                     shape_by = "Time",
                     ellipse = TRUE)
print(p1)

# 保存图片
save_plot(p1, "pca_plot.png", width = 10, height = 7)

# 碎石图
p_scree <- plot_scree(pca_result)
print(p_scree)

# 比较多种方法
plot_multiple_ordinations(
  otu_filtered, 
  methods = c("pca", "pcoa", "nmds", "tsne"),
  metadata = metadata,
  color_by = "Group",
  ncol = 2
)

# 5. 统计检验
# PERMANOVA
perm_result <- test_community_differences(
  otu_filtered, 
  groups = metadata$Group,
  method = "permanova",
  distance = "bray"
)
print(perm_result)

# ANOSIM
anosim_result <- test_community_differences(
  otu_filtered,
  groups = metadata$Group,
  method = "anosim"
)
print(anosim_result)

# 成对比较
pairwise_result <- pairwise_tests(
  otu_filtered,
  groups = metadata$Group,
  method = "permanova"
)
print(pairwise_result)

# 6. Alpha多样性分析
alpha_div <- calculate_alpha_diversity(
  otu_data,
  indices = c("shannon", "simpson", "richness")
)
print(alpha_div)

# Alpha多样性差异检验
alpha_test <- test_alpha_diversity(
  alpha_div,
  groups = metadata$Group,
  method = "kruskal"
)
print(alpha_test)
```

---

## 📖 详细使用指南

### 1. 查看所有可用方法

```r
# 列出所有降维方法
available_methods()
# [1] "pca"    "pcoa"   "nmds"   "tsne"   "umap"   "ca"     "dca"   
# [8] "cca"    "rda"    "dbrda"  "mds"    "lda"    "plsda"  "kpca"  
# [15] "ica"
```

### 2. 数据转换和标准化

```r
# 相对丰度转换
data_rel <- transform_data(otu_data, method = "relabund")

# Log转换
data_log <- transform_data(otu_data, method = "log")

# CLR转换（组成数据分析推荐）
data_clr <- transform_data(otu_data, method = "clr")

# Hellinger转换（生态学常用）
data_hel <- transform_data(otu_data, method = "hellinger")

# TSS标准化
data_norm <- normalize_data(otu_data, method = "tss")
```

### 3. 约束排序（需要环境变量）

```r
# 准备环境数据
env_data <- data.frame(
  pH = rnorm(20, 7, 0.5),
  Temperature = rnorm(20, 25, 3),
  Moisture = rnorm(20, 50, 10)
)

# 典范对应分析 (CCA)
cca_result <- run_ordination(
  otu_data,
  method = "cca",
  env_data = env_data
)

# 冗余分析 (RDA)
rda_result <- run_ordination(
  otu_data,
  method = "rda",
  env_data = env_data
)

# db-RDA
dbrda_result <- run_ordination(
  otu_data,
  method = "dbrda",
  env_data = env_data,
  distance = "bray"
)

# 带环境变量向量的可视化
p_vec <- plot_ordination_vectors(
  cca_result,
  metadata = metadata,
  color_by = "Group"
)
print(p_vec)
```

### 4. 监督学习方法

```r
# 线性判别分析 (LDA)
lda_result <- run_ordination(
  otu_data,
  method = "lda",
  groups = metadata$Group
)

# PLS-DA
plsda_result <- run_ordination(
  otu_data,
  method = "plsda",
  groups = metadata$Group
)
```

### 5. 指示物种分析

```r
# 识别每个组的指示物种
indicators <- indicator_species(
  otu_data,
  groups = metadata$Group,
  p_threshold = 0.05
)
print(indicators)
```

### 6. 不同距离矩阵

```r
# PCoA支持多种距离
distances <- c("bray", "jaccard", "euclidean", "manhattan", 
               "canberra", "kulczynski", "gower")

for (dist in distances) {
  result <- run_ordination(
    otu_data,
    method = "pcoa",
    distance = dist
  )
  p <- plot_ordination(result, metadata, color_by = "Group")
  save_plot(p, paste0("pcoa_", dist, ".png"))
}
```

---

## 📊 实际数据分析流程

### 完整分析pipeline

```r
library(microOrdination)

# ========== 1. 数据读取 ==========
# 读取你的OTU表
otu_table <- read.csv("your_otu_table.csv", row.names = 1)
metadata <- read.csv("your_metadata.csv", row.names = 1)

# ========== 2. 数据质量控制 ==========
# 移除测序深度过低的样本
min_reads <- 1000
otu_table <- otu_table[rowSums(otu_table) >= min_reads, ]

# 过滤低丰度特征
otu_filtered <- filter_features(
  otu_table,
  min_abundance = 0,
  min_prevalence = 0.1  # 至少在10%的样本中存在
)

# ========== 3. 数据标准化 ==========
# 选择合适的转换方法
otu_transformed <- transform_data(otu_filtered, method = "relabund")

# ========== 4. 降维分析 ==========
# 运行多种方法
pca <- run_ordination(otu_transformed, method = "pca", transform = "log")
nmds <- run_ordination(otu_transformed, method = "nmds", distance = "bray")
pcoa <- run_ordination(otu_transformed, method = "pcoa", distance = "bray")

# ========== 5. 统计检验 ==========
# PERMANOVA
perm <- test_community_differences(
  otu_transformed,
  groups = metadata$Group,
  method = "permanova",
  distance = "bray",
  permutations = 999
)
print(perm)

# 成对比较
pairwise <- pairwise_tests(
  otu_transformed,
  groups = metadata$Group,
  distance = "bray"
)
print(pairwise)

# ========== 6. 可视化 ==========
# 创建出版级图形
p1 <- plot_ordination(
  nmds,
  metadata = metadata,
  color_by = "Group",
  shape_by = "Time",
  ellipse = TRUE,
  ellipse_level = 0.95,
  point_size = 4,
  palette = "Set1"
)

# 保存为高分辨率图片
save_plot(p1, "nmds_analysis.png", width = 10, height = 7, dpi = 300)
save_plot(p1, "nmds_analysis.pdf", width = 10, height = 7)

# ========== 7. Alpha多样性 ==========
alpha <- calculate_alpha_diversity(
  otu_filtered,
  indices = c("shannon", "simpson", "richness", "chao1")
)

alpha_stat <- test_alpha_diversity(
  alpha,
  groups = metadata$Group,
  method = "kruskal"
)
print(alpha_stat)

# ========== 8. 导出结果 ==========
# 保存坐标
write.csv(nmds$scores, "nmds_coordinates.csv")
write.csv(pca$scores, "pca_coordinates.csv")

# 保存统计结果
write.csv(pairwise, "pairwise_comparisons.csv")
write.csv(alpha, "alpha_diversity.csv")
```

---

## 🎨 自定义可视化

```r
# 高度自定义的图形
p <- plot_ordination(
  result,
  metadata = metadata,
  color_by = "Group",
  shape_by = "Time",
  ellipse = TRUE,
  ellipse_level = 0.95,
  point_size = 5,
  point_alpha = 0.8,
  palette = "Dark2",
  label_samples = FALSE,
  title = "My Custom Title"
)

# 进一步自定义（使用ggplot2）
library(ggplot2)
p <- p + 
  theme_classic() +
  theme(
    legend.position = "bottom",
    text = element_text(size = 14, family = "Arial")
  ) +
  scale_color_manual(values = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3"))

print(p)
```

---

## 📚 方法选择指南

| 方法 | 适用场景 | 优点 | 注意事项 |
|-----|---------|------|---------|
| **PCA** | 线性关系，数据接近正态分布 | 快速，可解释性强 | 对异常值敏感 |
| **PCoA** | 基于距离矩阵的分析 | 适合生态学数据 | 需要选择合适的距离 |
| **NMDS** | 非线性关系，保持排序关系 | 对非正态数据稳健 | 计算较慢 |
| **t-SNE** | 探索局部结构 | 揭示聚类结构 | 不保持全局距离 |
| **UMAP** | 平衡局部和全局结构 | 速度快，效果好 | 需要调参 |
| **CA** | 物种-样本对应关系 | 适合群落数据 | 对稀有种敏感 |
| **CCA/RDA** | 环境因子驱动分析 | 探索环境关联 | 需要环境数据 |
| **LDA/PLS-DA** | 分类和预测 | 监督学习 | 需要分组信息 |

---

## 💡 最佳实践

1. **数据预处理**
   - 总是检查和过滤低质量数据
   - 根据数据特点选择合适的转换方法
   - 微生物组数据推荐使用相对丰度或CLR转换

2. **距离选择**
   - Bray-Curtis: 最常用，适合大多数情况
   - Jaccard: 关注存在/缺失，忽略丰度
   - Euclidean: 需要数据标准化

3. **统计检验**
   - PERMANOVA检验组间差异
   - Beta分散度检验组内变异
   - 多重比较时进行FDR校正

4. **可视化**
   - 使用置信椭圆展示组内变异
   - 保存为PDF格式便于编辑
   - 使用高DPI (300+) 用于出版

---

## 🔧 故障排除

### 常见问题

**Q: NMDS stress值过高怎么办？**
```r
# 尝试增加维度
nmds <- run_ordination(data, method = "nmds", dims = 3)

# 或使用其他方法
pcoa <- run_ordination(data, method = "pcoa", distance = "bray")
```

**Q: t-SNE或UMAP需要安装额外包**
```r
install.packages("Rtsne")
install.packages("umap")
```

**Q: 数据中有很多零值**
```r
# 使用适合稀疏数据的转换
data_clr <- transform_data(data, method = "clr")
# 或使用Hellinger转换
data_hel <- transform_data(data, method = "hellinger")
```

---

## 📄 引用

如果您在研究中使用了此包，请引用：

```
microOrdination: Comprehensive Dimensionality Reduction Analysis for Microbiome Data
Version 1.0.0 (2026)
```

---

## 🤝 贡献

欢迎贡献代码、报告bug或提出新功能建议！

---

## 📧 联系方式

如有问题或建议，请通过以下方式联系：
- 创建GitHub Issue
- Email: analyst@example.com

---

## 📜 许可证

MIT License

Copyright (c) 2026 microOrdination Package

---

## 🎓 参考文献

- Anderson, M.J. (2001). "A new method for non-parametric multivariate analysis of variance". Austral Ecology 26: 32-46.
- Oksanen, J. et al. (2020). "vegan: Community Ecology Package". R package version 2.5-7.
- van der Maaten, L. and Hinton, G. (2008). "Visualizing Data using t-SNE". Journal of Machine Learning Research 9: 2579-2605.
- McInnes, L., Healy, J., Melville, J. (2018). "UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction". arXiv:1802.03426.

---

**祝您分析愉快！🎉**
