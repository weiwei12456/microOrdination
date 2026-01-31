# microOrdination 安装指南

## 📦 安装步骤

### 方法 1: 从本地目录安装（推荐）

```r
# 1. 安装 devtools 包（如果还没有安装）
install.packages("devtools")

# 2. 从本地目录安装 microOrdination
devtools::install("/Users/weiweicai/vs code/microOrdination")

# 或者在 RStudio 中，可以使用：
devtools::install_local("/Users/weiweicai/vs code/microOrdination")
```

### 方法 2: 使用 R CMD INSTALL（命令行）

```bash
# 在终端中执行
cd "/Users/weiweicai/vs code"
R CMD INSTALL microOrdination
```

---

## 📚 依赖包安装

### 必需的依赖包

这些包是使用 microOrdination 所必需的：

```r
# 安装必需包
install.packages(c(
  "vegan",        # 生态学分析
  "ggplot2",      # 可视化
  "ape",          # 系统发育分析
  "ade4",         # 多元分析
  "MASS",         # 统计函数
  "RColorBrewer", # 颜色方案
  "gridExtra",    # 图形组合
  "scales"        # 图形缩放
))
```

### 可选的依赖包

这些包是某些特定降维方法所需的：

```r
# 安装可选包
install.packages(c(
  "Rtsne",        # t-SNE方法
  "umap",         # UMAP方法
  "ca",           # 对应分析
  "FactoMineR"    # 多元分析
))
```

---

## ✅ 验证安装

安装完成后，验证包是否正常工作：

```r
# 加载包
library(microOrdination)

# 查看可用方法
available_methods()

# 运行简单测试
set.seed(123)
test_data <- matrix(rpois(200, 10), nrow = 20, ncol = 10)
result <- run_ordination(test_data, method = "pca")
print(result$scores)

# 如果以上代码运行无误，说明安装成功！
```

---

## 🚀 快速开始

### 1. 运行示例脚本

```r
# 设置工作目录到示例文件夹
setwd("/Users/weiweicai/vs code/microOrdination/examples")

# 运行完整示例
source("example_analysis.R")
```

### 2. 使用自己的数据

```r
library(microOrdination)

# 读取你的数据
otu_table <- read.csv("your_otu_table.csv", row.names = 1)
metadata <- read.csv("your_metadata.csv", row.names = 1)

# 运行分析
result <- run_ordination(
  otu_table, 
  method = "nmds",
  distance = "bray",
  transform = "relabund"
)

# 可视化
plot_ordination(
  result, 
  metadata = metadata,
  color_by = "Group"
)
```

---

## 🔧 故障排除

### 问题 1: 安装失败

**错误**: "package 'xxx' is not available"

**解决方案**:
```r
# 更新 R 和包管理器
update.packages(ask = FALSE)

# 尝试从 CRAN 镜像安装
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages("devtools")
```

### 问题 2: 依赖包安装失败

**错误**: "installation of package 'vegan' had non-zero exit status"

**解决方案**:
```r
# 逐个安装依赖包
install.packages("vegan", dependencies = TRUE)

# 如果仍然失败，尝试从源代码安装
install.packages("vegan", type = "source")
```

### 问题 3: macOS 编译问题

**错误**: "clang: error: unsupported option '-fopenmp'"

**解决方案**:
```bash
# 安装 Xcode Command Line Tools
xcode-select --install

# 或者在 R 中设置编译选项
mkdir ~/.R
echo "CXX = clang++" > ~/.R/Makevars
echo "CXXFLAGS = -O3 -Wall" >> ~/.R/Makevars
```

### 问题 4: Windows 编译问题

**解决方案**:
- 安装 Rtools: https://cran.r-project.org/bin/windows/Rtools/
- 确保 Rtools 在系统 PATH 中

### 问题 5: t-SNE 或 UMAP 不可用

**错误**: "Package 'Rtsne' is required for t-SNE"

**解决方案**:
```r
# 安装相应的包
install.packages("Rtsne")
install.packages("umap")

# 重新加载 microOrdination
library(microOrdination)
```

---

## 📊 系统要求

- **R 版本**: R >= 3.6.0
- **操作系统**: Windows, macOS, Linux
- **内存**: 建议 4GB+ RAM
- **磁盘空间**: 约 100MB（包括依赖包）

---

## 🔄 更新包

如果有新版本发布：

```r
# 卸载旧版本
remove.packages("microOrdination")

# 安装新版本
devtools::install("/Users/weiweicai/vs code/microOrdination")
```

---

## 📝 检查包版本

```r
# 查看已安装的版本
packageVersion("microOrdination")

# 查看包信息
packageDescription("microOrdination")
```

---

## 💡 开发者模式

如果你想修改或开发此包：

```r
# 加载 devtools
library(devtools)

# 设置工作目录到包目录
setwd("/Users/weiweicai/vs code/microOrdination")

# 加载包（用于开发和测试）
devtools::load_all()

# 生成文档
devtools::document()

# 检查包
devtools::check()

# 构建包
devtools::build()

# 安装开发版本
devtools::install()
```

---

## 📖 获取帮助

### 查看函数帮助

```r
# 查看主函数帮助
?run_ordination
?plot_ordination
?test_community_differences

# 查看所有函数
help(package = "microOrdination")
```

### 在线资源

- README: `/Users/weiweicai/vs code/microOrdination/README.md`
- 示例脚本: `/Users/weiweicai/vs code/microOrdination/examples/`
- GitHub Issues: 报告问题或请求功能

---

## 🎉 安装完成！

恭喜！你已成功安装 microOrdination。

**下一步**:
1. 阅读 README.md 了解详细功能
2. 运行 example_analysis.R 查看完整示例
3. 使用你自己的数据开始分析

**祝你分析顺利！** 🚀
