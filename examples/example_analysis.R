################################################################################
# microOrdination Package - 完整使用示例
# 微生物群落降维分析示例脚本
################################################################################

# 加载包
library(microOrdination)

# 设置工作目录和创建输出文件夹
if (!dir.exists("example_output")) dir.create("example_output")
if (!dir.exists("example_output/figures")) dir.create("example_output/figures")
if (!dir.exists("example_output/results")) dir.create("example_output/results")

################################################################################
# 1. 生成示例数据
################################################################################

cat("\n=== 生成示例数据 ===\n")
set.seed(123)

# 创建OTU表（20个样本 x 100个OTU）
n_samples <- 20
n_otus <- 100

otu_data <- matrix(
  rpois(n_samples * n_otus, lambda = 10),
  nrow = n_samples,
  ncol = n_otus
)
rownames(otu_data) <- paste0("Sample", 1:n_samples)
colnames(otu_data) <- paste0("OTU", 1:n_otus)

# 创建样本元数据
metadata <- data.frame(
  Sample = rownames(otu_data),
  Group = rep(c("Control", "Treatment1", "Treatment2", "Treatment3"), each = 5),
  Time = rep(c("Day0", "Day7", "Day14", "Day21"), times = 5),
  pH = rnorm(n_samples, 7, 0.5),
  Temperature = rnorm(n_samples, 25, 3),
  stringsAsFactors = FALSE
)
rownames(metadata) <- metadata$Sample

cat("样本数量:", nrow(otu_data), "\n")
cat("OTU数量:", ncol(otu_data), "\n")
cat("分组:", paste(unique(metadata$Group), collapse = ", "), "\n")

################################################################################
# 2. 数据预处理
################################################################################

cat("\n=== 数据预处理 ===\n")

# 2.1 查看原始数据统计
cat("每个样本的总reads数:\n")
print(summary(rowSums(otu_data)))

# 2.2 过滤低丰度特征
cat("\n过滤低流行度OTU...\n")
otu_filtered <- filter_features(
  otu_data,
  min_abundance = 0,
  min_prevalence = 0.1  # 至少在10%的样本中存在
)

# 2.3 数据转换
cat("\n应用数据转换...\n")
otu_rel <- transform_data(otu_filtered, method = "relabund")
otu_log <- transform_data(otu_filtered, method = "log")
otu_clr <- transform_data(otu_filtered, method = "clr")

cat("相对丰度转换完成\n")
cat("Log转换完成\n")
cat("CLR转换完成\n")

################################################################################
# 3. 查看所有可用的降维方法
################################################################################

cat("\n=== 可用的降维方法 ===\n")
methods <- available_methods()
cat("共有", length(methods), "种降维方法:\n")
print(methods)

################################################################################
# 4. 运行多种降维分析
################################################################################

cat("\n=== 运行降维分析 ===\n")

# 4.1 PCA
cat("\n[1/8] 运行 PCA...\n")
pca_result <- run_ordination(
  otu_filtered,
  method = "pca",
  transform = "log",
  center = TRUE,
  scale = TRUE
)
cat("PCA完成 - PC1解释方差:", round(pca_result$variance[1], 2), "%\n")

# 4.2 PCoA
cat("\n[2/8] 运行 PCoA (Bray-Curtis)...\n")
pcoa_bray <- run_ordination(
  otu_rel,
  method = "pcoa",
  distance = "bray"
)
cat("PCoA完成 - Axis1解释方差:", round(pcoa_bray$variance[1], 2), "%\n")

# 4.3 NMDS
cat("\n[3/8] 运行 NMDS...\n")
nmds_result <- run_ordination(
  otu_rel,
  method = "nmds",
  distance = "bray",
  dims = 2
)
cat("NMDS完成 - Stress:", round(nmds_result$stress, 3), "\n")

# 4.4 CA (对应分析)
cat("\n[4/8] 运行 CA...\n")
ca_result <- run_ordination(
  otu_filtered,
  method = "ca"
)
cat("CA完成\n")

# 4.5 DCA (去趋势对应分析)
cat("\n[5/8] 运行 DCA...\n")
dca_result <- run_ordination(
  otu_filtered,
  method = "dca"
)
cat("DCA完成\n")

# 4.6 MDS (经典多维尺度分析)
cat("\n[6/8] 运行 MDS...\n")
mds_result <- run_ordination(
  otu_rel,
  method = "mds",
  distance = "bray"
)
cat("MDS完成\n")

# 4.7 约束排序 - RDA
cat("\n[7/8] 运行 RDA (冗余分析)...\n")
env_data <- metadata[, c("pH", "Temperature")]
rda_result <- run_ordination(
  otu_rel,
  method = "rda",
  env_data = env_data
)
cat("RDA完成\n")

# 4.8 监督学习 - LDA
cat("\n[8/8] 运行 LDA (线性判别分析)...\n")
lda_result <- run_ordination(
  otu_log,
  method = "lda",
  groups = metadata$Group
)
cat("LDA完成\n")

# 如果安装了可选包，运行t-SNE和UMAP
if (requireNamespace("Rtsne", quietly = TRUE)) {
  cat("\n运行 t-SNE...\n")
  tsne_result <- run_ordination(
    otu_rel,
    method = "tsne",
    dims = 2,
    perplexity = 5
  )
  cat("t-SNE完成\n")
}

if (requireNamespace("umap", quietly = TRUE)) {
  cat("\n运行 UMAP...\n")
  umap_result <- run_ordination(
    otu_rel,
    method = "umap",
    dims = 2
  )
  cat("UMAP完成\n")
}

################################################################################
# 5. 可视化结果
################################################################################

cat("\n=== 生成可视化图形 ===\n")

# 5.1 PCA图
cat("创建PCA图...\n")
p_pca <- plot_ordination(
  pca_result,
  metadata = metadata,
  color_by = "Group",
  shape_by = "Time",
  ellipse = TRUE,
  point_size = 4
)
save_plot(p_pca, "example_output/figures/pca_plot.png", width = 10, height = 7)
save_plot(p_pca, "example_output/figures/pca_plot.pdf", width = 10, height = 7)

# 5.2 PCA碎石图
cat("创建PCA碎石图...\n")
p_scree <- plot_scree(pca_result, n_axes = 10)
save_plot(p_scree, "example_output/figures/pca_scree.png", width = 8, height = 6)

# 5.3 PCoA图
cat("创建PCoA图...\n")
p_pcoa <- plot_ordination(
  pcoa_bray,
  metadata = metadata,
  color_by = "Group",
  shape_by = "Time",
  ellipse = TRUE
)
save_plot(p_pcoa, "example_output/figures/pcoa_plot.png", width = 10, height = 7)

# 5.4 NMDS图
cat("创建NMDS图...\n")
p_nmds <- plot_ordination(
  nmds_result,
  metadata = metadata,
  color_by = "Group",
  ellipse = TRUE,
  palette = "Set1"
)
save_plot(p_nmds, "example_output/figures/nmds_plot.png", width = 10, height = 7)

# 5.5 比较多种方法
cat("创建多方法对比图...\n")
png("example_output/figures/multiple_methods.png", width = 14, height = 10, 
    units = "in", res = 300)
plot_multiple_ordinations(
  otu_rel,
  methods = c("pca", "pcoa", "nmds", "mds"),
  metadata = metadata,
  color_by = "Group",
  distance = "bray",
  ncol = 2
)
dev.off()

# 5.6 RDA带环境变量向量图
cat("创建RDA向量图...\n")
p_rda <- plot_ordination_vectors(
  rda_result,
  metadata = metadata,
  color_by = "Group",
  arrow_scale = 2
)
save_plot(p_rda, "example_output/figures/rda_vectors.png", width = 10, height = 7)

################################################################################
# 6. 统计检验
################################################################################

cat("\n=== 统计检验 ===\n")

# 6.1 PERMANOVA
cat("\nPERMANOVA检验:\n")
permanova_result <- test_community_differences(
  otu_rel,
  groups = metadata$Group,
  method = "permanova",
  distance = "bray",
  permutations = 999
)
print(permanova_result)

# 6.2 ANOSIM
cat("\nANOSIM检验:\n")
anosim_result <- test_community_differences(
  otu_rel,
  groups = metadata$Group,
  method = "anosim",
  distance = "bray",
  permutations = 999
)
print(anosim_result)

# 6.3 MRPP
cat("\nMRPP检验:\n")
mrpp_result <- test_community_differences(
  otu_rel,
  groups = metadata$Group,
  method = "mrpp",
  distance = "bray",
  permutations = 999
)
print(mrpp_result)

# 6.4 Beta分散度检验
cat("\nBeta分散度检验:\n")
betadisper_result <- test_community_differences(
  otu_rel,
  groups = metadata$Group,
  method = "betadisper",
  distance = "bray"
)
print(betadisper_result)

# 6.5 成对比较
cat("\n成对比较:\n")
pairwise_result <- pairwise_tests(
  otu_rel,
  groups = metadata$Group,
  method = "permanova",
  distance = "bray",
  p_adjust_method = "fdr"
)
print(pairwise_result)

# 保存统计结果
write.csv(pairwise_result, 
          "example_output/results/pairwise_comparisons.csv",
          row.names = FALSE)

################################################################################
# 7. Alpha多样性分析
################################################################################

cat("\n=== Alpha多样性分析 ===\n")

# 7.1 计算多样性指数
alpha_diversity <- calculate_alpha_diversity(
  otu_filtered,
  indices = c("shannon", "simpson", "richness", "invsimpson")
)
print(head(alpha_diversity))

# 7.2 多样性差异检验
alpha_tests <- test_alpha_diversity(
  alpha_diversity,
  groups = metadata$Group,
  method = "kruskal"
)
cat("\nAlpha多样性差异检验:\n")
print(alpha_tests)

# 保存alpha多样性结果
write.csv(alpha_diversity, 
          "example_output/results/alpha_diversity.csv",
          row.names = FALSE)
write.csv(alpha_tests, 
          "example_output/results/alpha_diversity_tests.csv",
          row.names = FALSE)

################################################################################
# 8. 指示物种分析
################################################################################

cat("\n=== 指示物种分析 ===\n")

indicators <- indicator_species(
  otu_filtered,
  groups = metadata$Group,
  p_threshold = 0.05
)

if (!is.null(indicators)) {
  cat("发现", nrow(indicators), "个显著指示物种\n")
  print(head(indicators))
  write.csv(indicators, 
            "example_output/results/indicator_species.csv",
            row.names = FALSE)
} else {
  cat("未发现显著指示物种\n")
}

################################################################################
# 9. 保存坐标数据
################################################################################

cat("\n=== 保存降维坐标 ===\n")

# 保存各种降维方法的坐标
write.csv(pca_result$scores, 
          "example_output/results/pca_coordinates.csv")
write.csv(pcoa_bray$scores, 
          "example_output/results/pcoa_coordinates.csv")
write.csv(nmds_result$scores, 
          "example_output/results/nmds_coordinates.csv")

cat("坐标数据已保存\n")

################################################################################
# 10. 生成分析报告
################################################################################

cat("\n=== 生成分析报告 ===\n")

report <- paste0("
================================================================================
microOrdination Package - 分析报告
生成时间: ", Sys.time(), "
================================================================================

数据概况:
-----------
样本数量: ", nrow(otu_data), "
OTU数量: ", ncol(otu_data), "
过滤后OTU数量: ", ncol(otu_filtered), "
分组: ", paste(unique(metadata$Group), collapse = ", "), "

降维分析结果:
-----------
PCA:
  - PC1解释方差: ", round(pca_result$variance[1], 2), "%
  - PC2解释方差: ", round(pca_result$variance[2], 2), "%
  - 累计解释方差: ", round(sum(pca_result$variance[1:2]), 2), "%

PCoA (Bray-Curtis):
  - Axis1解释方差: ", round(pcoa_bray$variance[1], 2), "%
  - Axis2解释方差: ", round(pcoa_bray$variance[2], 2), "%

NMDS:
  - Stress值: ", round(nmds_result$stress, 3), "
  - 质量评价: ", ifelse(nmds_result$stress < 0.05, "优秀",
                        ifelse(nmds_result$stress < 0.1, "良好",
                              ifelse(nmds_result$stress < 0.2, "可接受", "不推荐"))), "

统计检验结果:
-----------
PERMANOVA:
  - R²: ", round(permanova_result$R2, 4), "
  - P值: ", format.pval(permanova_result$p_value, digits = 4), "
  - 结论: ", ifelse(permanova_result$p_value < 0.05, "组间存在显著差异", "组间无显著差异"), "

ANOSIM:
  - R统计量: ", round(anosim_result$statistic, 4), "
  - P值: ", format.pval(anosim_result$p_value, digits = 4), "
  - 结论: ", ifelse(anosim_result$statistic > 0.75, "组间差异很大",
                    ifelse(anosim_result$statistic > 0.5, "组间差异较大",
                          ifelse(anosim_result$statistic > 0.25, "组间有一定差异", "组间差异较小"))), "

Alpha多样性:
-----------
Shannon指数范围: ", round(min(alpha_diversity$Shannon), 2), " - ", 
                     round(max(alpha_diversity$Shannon), 2), "
Simpson指数范围: ", round(min(alpha_diversity$Simpson), 2), " - ", 
                     round(max(alpha_diversity$Simpson), 2), "
物种丰富度范围: ", min(alpha_diversity$Richness), " - ", 
                     max(alpha_diversity$Richness), "

输出文件:
-----------
所有结果已保存在 'example_output' 目录:
  - 图形: example_output/figures/
  - 数据: example_output/results/

主要图形文件:
  - pca_plot.png/pdf: PCA分析图
  - pca_scree.png: PCA碎石图
  - pcoa_plot.png: PCoA分析图
  - nmds_plot.png: NMDS分析图
  - multiple_methods.png: 多方法对比图
  - rda_vectors.png: RDA环境变量向量图

主要数据文件:
  - pca_coordinates.csv: PCA坐标
  - pcoa_coordinates.csv: PCoA坐标
  - nmds_coordinates.csv: NMDS坐标
  - pairwise_comparisons.csv: 成对比较结果
  - alpha_diversity.csv: Alpha多样性指数
  - alpha_diversity_tests.csv: Alpha多样性检验结果
  ", if (!is.null(indicators)) paste0("- indicator_species.csv: 指示物种") else "", "

================================================================================
分析完成！
================================================================================
")

# 保存报告
writeLines(report, "example_output/Analysis_Report.txt")
cat(report)

cat("\n所有分析完成！\n")
cat("结果保存在: example_output/\n")
cat("  - 图形: example_output/figures/\n")
cat("  - 数据: example_output/results/\n")
cat("  - 报告: example_output/Analysis_Report.txt\n")
