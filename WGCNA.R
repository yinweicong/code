# 1 环境变量准备----
## 1.1 清空环境----
rm(list=ls())
gc()

## 1.2 加载R包----
library(dplyr)
library(limma)
library(WGCNA)
library(tidyverse)
library(ggvenn)

## 1.3 创建输出文件夹----
dir.create("input/")
dir.create("output/")

## 1.4 定义变量----
treat_name = "OP"    ## 疾病组命名
con_name = "Control"  ## 对照组命名

# 2 获取数据----
## 2.1 本地获取数据----
dat_expr <- read.csv("input/GSE56815_Datasets_Matrix.csv", 
                     row.names = 1, check.names = F)
dat_group <- read.csv("input/GSE56815_Datasets_Group.csv",
                      check.names = F)
# DEGs <- read.csv("input/2-DEGs.csv", check.names = F)
# PhenoRGs <- read.csv("input/OGRGs.csv", check.names = F)
RDEGs <- read.csv("input/5-HPRDEGs.csv", check.names = F)
dat_group$group <- factor(dat_group$group, levels = c(treat_name, con_name))

## 2.2 数据处理----
## 根据方差选择部分基因，获得相应表达谱
vars_all_gene <- apply(dat_expr, 1, var)
gene0 <- names(vars_all_gene[vars_all_gene >= 
                               quantile(vars_all_gene, probs = 0.1)])
dat_expr <- dat_expr[gene0, ] %>% t() %>% as.data.frame()

## 检查数据中是否存在缺失条目、权重低于阈值的条目和零方差的基因
res_gsg <- goodSamplesGenes(datExpr = dat_expr, verbose = 3)

## 去除不好的基因和样本
if(res_gsg$allOK) {
  print('all OK')
} else{
  if (sum(!res_gsg$goodGenes) == 0) {
    print('genes OK')
  } else{
    print(paste0('Removing gene(s): ', paste(colnames(dat_expr)[!res_gsg$goodGenes], collapse = ',')))
  }
  if (sum(!res_gsg$goodSamples) == 0) {
    print('samples OK')
  } else{
    print(paste0('Removing sample(s): ', paste(rownames(dat_expr)[!res_gsg$goodSamples], collapse = ',')))
  }
  good_genes <- colnames(expr)[res_gsg$goodGenes]
  good_samples <- rownames(expr)[res_gsg$goodSamples]
  dat_expr <- dat_expr[good_samples, good_genes]
  pring('Bad gene(s) and sample(s) have been removed')
}

# 3 WGCNA分析----
## 3.1 样本聚类----
clust_sample_tree <- hclust(dist(dat_expr), method = 'average')

## 样本聚类树，检查是否有离群样本
## 本项目样本有明显离群样本，需设置剪切
par(cex = 0.9)
par(mar = c(0, 4, 2, 0))
plot(clust_sample_tree, main = 'Sample Clustering to Detect Outliers')
# ## 剪切线
abline(h = 26, col = '#E64B35')
dev.off()
## 剪切样本聚类树
cut_sample_clust <- cutreeStatic(clust_sample_tree,
                              ## 剪切线
                              cutHeight = 26,
                              ## 每个聚类所包含的最小样本数
                              minSize = 10)
table(cut_sample_clust)
dat_expr <- dat_expr[cut_sample_clust == 1, ]
dat_group <- dat_group[cut_sample_clust == 1, ]
clust_sample_tree <- hclust(dist(dat_expr), method = 'average')#重新计算聚类树
## 样品聚类热图
dat_trait <- model.matrix( ~ 0 + dat_group$group) %>% as.data.frame()
colnames(dat_trait) <- levels(dat_group$group)
rownames(dat_trait) <- dat_group$ID
color_trait <- numbers2colors(dat_trait, colors = c('#83a78d', '#F0A274'))

plotDendroAndColors(
  clust_sample_tree,
  color_trait,
  groupLabels = colnames(dat_trait),
  main = 'Sample Dendrogram and Trait Heatmap'
)
dev.off()

## 3.2 软阈值----
## 允许多线程计算
enableWGCNAThreads()
# ## Mac系统运行下面这句
# allowWGCNAThreads()

## 无标度拓扑拟合指数的软阈值范围
powers <- 1:20

## 软阈值的无标度拓扑分析
r2_cutoff = 0.9
# res_sft <- pickSoftThreshold(dat_expr,
#                              ## 软阈值
#                              powerVector = powers,
#                              ## 无标度拟合指数
#                              RsquaredCut = r2_cutoff,
#                              ## 详细程度
#                              verbose = 5)
# saveRDS(res_sft,"res_sft_0.9.Rds")
res_sft <- readRDS("./res_sft_0.9.Rds")
## 软阈值散点图
pdf(file = 'output/1-WGCNA_softpower.pdf', width = 8.1, height = 4)
## 散点图两部分，排列方式的是一行两列
par(mfrow = c(1,2))
## 拟合指数与power值的散点图
plot(
  ## 软阈值
  res_sft$fitIndices$Power,
  ## 无缩放拓扑模型拟合
  - sign(res_sft$fitIndices$slope) * res_sft$fitIndices$SFT.R.sq,
  xlab = 'Soft Threshold (power)',
  ylab = 'Scale Free Topology Model Fit, signed R^2',
  type = 'n',
  main = 'Scale Independence'
)
text(
  ## 软阈值
  res_sft$fitIndices$Power,
  ## 无缩放拓扑模型拟合
  - sign(res_sft$fitIndices$slope) * res_sft$fitIndices$SFT.R.sq,
  labels = powers,
  col = "black",
  cex = r2_cutoff
)
abline(
  ## 无标度拟合指数
  h = r2_cutoff, col = '#E64B35')
## 平均连通性与power值的散点图
plot(
  ## 软阈值
  res_sft$fitIndices$Power,
  ## 节点连接程度
  res_sft$fitIndices$mean.k.,
  xlab = 'Soft Threshold (power)',
  ylab = 'Mean Connectivity',
  type = 'n',
  main = 'Mean Connectivity'
)
text(
  ## 软阈值
  res_sft$fitIndices$Power,
  ## 节点连接程度
  res_sft$fitIndices$mean.k.,
  labels = powers,
  col = "black",
  cex = r2_cutoff
)
dev.off()

## 3.3 基因聚类----
## 查看最佳软阈值
soft_power <- res_sft$powerEstimate # 9L

## 根据最佳软阈值计算网络邻接性
mat_adjacency <- adjacency(dat_expr, power = soft_power)

# ## 计算TOM矩阵（拓扑重叠矩阵，Topological Overlap Matrix）
# mat_TOM <- TOMsimilarity(mat_adjacency)
# saveRDS(mat_TOM,"mat_TOM_0.9.Rds")
mat_TOM <- readRDS("./mat_TOM_0.9.Rds")
## 计算TOM差异矩阵
mat_dissTOM <- 1 - mat_TOM
## TOM表示基因之间相似性，dissTOM表示基因之间的距离
## TOM越接近0 = 相似性越低 = dissTOM越接近1 = 距离越远

## 关闭多线程计算
disableWGCNAThreads()

## 对基因聚类
clust_gene_tree <- hclust(as.dist(mat_dissTOM), method = 'average')

## 基因聚类树
plot(
  clust_gene_tree,
  xlab = NA,
  sub = NA,
  main = 'Gene Clustering on TOM-Based Dissimilarity',
  labels = F
)
dev.off()

## 3.4 动态剪切模块识别----
dynamic_mod <- cutreeDynamic(
  dendro = clust_gene_tree,
  distM = mat_dissTOM,
  ## 树的分裂程度
  deepSplit = 2,
  ## 将PAM算法应用于树型结构
  pamRespectsDendro = F,
  ## 模块基因的最小数量
  minClusterSize = 100
)
table(dynamic_mod)

## 模块颜色
color_dynamic <- labels2colors(dynamic_mod)
table(color_dynamic)

# 基因聚类树
plotDendroAndColors(
  clust_gene_tree,
  color_dynamic,
  groupLabels = 'Dynamic Tree Cut',
  dendroLabels = F,
  hang = 0.03,
  addGuide = T,
  guideHang = 0.05,
  main = 'Gene Dendrogram and Module Colors'
)
dev.off()

## 3.5 相似模块合并----
## 计算模块的特征基因
list_me <- moduleEigengenes(dat_expr, colors = color_dynamic)

## 提取特征基因矩阵
dat_merged_me <- list_me$eigengenes

## 计算特征基因矩阵的相关性矩阵，即特征基因之间的差异
mat_diss_me <- 1 - WGCNA::cor(dat_merged_me)

## 对特征基因聚类
clust_me_tree <- hclust(as.dist(mat_diss_me), method = 'average')

## 特征基因聚类树
pdf(file = 'output/2-WGCNA_eigengenes_cluster.pdf', width = 8, height = 5)
plot(clust_me_tree,
     main = 'Clustering of Module Eigengenes',
     xlab = NA,
     sub = NA)

## 合并相似模块的阈值
# me_diss_threshold <- 0.2
# abline(h = me_diss_threshold, col = '#E64B35')
dev.off()

# ## 合并相似模块
# res_merge <- mergeCloseModules(dat_expr,
#                                color_dynamic,
#                                cutHeight = me_diss_threshold,
#                                ## 详细程度
#                                verbose = 3)
# color_merge <- res_merge$colors
# dat_merge_me_new <- res_merge$newMEs

## 动态模块颜色的基因聚类树
pdf(file = 'output/3-WGCNA_dendrogram.pdf', width = 8, height = 4)
plotDendroAndColors(
  clust_gene_tree,
  color_dynamic,
  groupLabels = 'Dynamic Tree Cut',
  dendroLabels = F,
  hang = 0.03,
  addGuide = T,
  guideHang = 0.05,
  main = 'Gene Dendrogram and Module Colors'
)
dev.off()

## 模块颜色
color_module <- color_dynamic
table(color_module)

## 3.6 模块基因相关性热图 ----
## 计算相关性
mat_module_trait_cor <- WGCNA::cor(dat_merged_me,
                                   dat_trait,
                                   method = 'spearman',
                                   use = 'p')

mat_module_trait_cor <- as.data.frame(mat_module_trait_cor)
# 修改疾病组
mat_module_trait_cor <- mat_module_trait_cor[order(mat_module_trait_cor$OP,
                                                   decreasing = T),]
dat_merged_me <- dat_merged_me[,rownames(mat_module_trait_cor)]
mat_module_trait_cor <- as.matrix(mat_module_trait_cor)

## 计算p值
mat_module_trait_p <- corPvalueStudent(mat_module_trait_cor, nrow(dat_expr))

## 相关性和p值标注
mat_text <- paste0(
  round(mat_module_trait_cor, 2),
  "\n(",
  signif(mat_module_trait_p, 3),
  ")", sep = ""
)
dim(mat_text) <- dim(mat_module_trait_cor)

## 热图
pdf(file = 'output/4-WGCNA_heatmap.pdf', width = 8, height = 12)
par(mar = c(5, 10, 3, 5))
labeledHeatmap(
  Matrix = mat_module_trait_cor,
  xLabels = colnames(dat_trait),
  xLabelsAngle = 0,
  yLabels = colnames(dat_merged_me),
  ySymbols = colnames(dat_merged_me),
  colors = colorRampPalette(colors = c('#4DBBD5', 'white', '#E64B35'), space="Lab")(50),
  textMatrix = mat_text,
  setStdMargins = F,
  zlim = c(-1, 1),
  main = 'Module-Trait Relationship'
)
dev.off()

## 3.7 模块基因 ----
table(color_module)

## 以相关性大于0.5为筛选标准挑选模块
select_module <- c("blue","pink","green")

modGenes <- c()
## 合并模块基因
for (mod in select_module){  
  modules = mod
  probes = colnames(dat_expr)
  inModule = (color_module == modules)
  modGenes = c(modGenes,probes[inModule])
}
## 输出每个所选模块的基因
for (mod in select_module){
  modules = mod
  probes = colnames(dat_expr)
  inModule = (color_module == modules)
  Module = probes[inModule]
  write.table(Module, file =paste0("output/WGCNA_",modules,"_Genes.txt"),
              sep="\t", row.names=F, col.names=F, quote=F)
}

## 对差异基因，表型基因，模块基因取交集
#genes_module <- Reduce(intersect,list(modGenes, DEGs$x, PhenoRGs$x))
genes_module <- intersect(modGenes, RDEGs$x)
write.csv(genes_module,"output/Module Genes.csv",row.names = F)

## 韦恩图
# turquoise_genes <- colnames(dat_expr)[(color_module == "turquoise")]
# red_genes <- colnames(dat_expr)[(color_module == "red")]
# brown_genes <- colnames(dat_expr)[(color_module == "brown")]
# green_genes <- colnames(dat_expr)[(color_module == "green")]
# yellow_genes <- colnames(dat_expr)[(color_module == "yellow")]
# pink_genes <- colnames(dat_expr)[(color_module == "pink")]
# blue_genes <- colnames(dat_expr)[(color_module == "blue")]
# grey_genes <- colnames(dat_expr)[(color_module == "grey")]
 
pdf(file = 'output/5-WGCNA_Venn_module.pdf', width = 4, height = 4)
ggvenn(
  list(module_Genes = modGenes, HPRDEGs = RDEGs$x),
  c('module_Genes',  'HPRDEGs'),
  show_percentage = F,
  fill_alpha = 0.5,
  stroke_color = NA,
  fill_color = c('#c6dbef', '#ffb3bf')
)
dev.off()

#pdf(file = 'output/6-WGCNA_Venn_brown.pdf', width = 4, height = 4)
#ggvenn(
# list(brown_Genes = brown_genes, ERSRDEGs = RDEGs$x),
# c('brown_Genes',  'ERSRDEGs'),
# show_percentage = F,
# fill_alpha = 0.5,
# stroke_color = NA,
# fill_color = c('#c6dbef', '#ffb3bf')
#)
#dev.off()

# pdf(file = 'output/7-WGCNA_Venn_yellow.pdf', width = 4, height = 4)
# ggvenn(
#  list(yellow_Genes = yellow_genes, ERSRDEGs = RDEGs$x),
#  c('yellow_Genes', 'ERSRDEGs'),
#  show_percentage = F,
#  fill_alpha = 0.5,
#  stroke_color = NA,
#  fill_color = c('#c6dbef', '#ffb3bf')
# )
# dev.off()
# 4 保存工作环境----
save.image("1-WGCNA.RData.gz",compress = "gzip")


