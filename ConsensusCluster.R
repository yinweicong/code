# 1 环境变量准备----
## 1.1 清空环境----
## 需要在每个代码块之前清空所有文件及缓存
rm(list=ls())
gc()

## 1.2 加载R包----
library(ConsensusClusterPlus)
library(tidyverse)
library(FactoMineR)
library(scatterplot3d)
library(Rtsne)
library(pheatmap)
library(ggpubr)

## 1.3 创建输出文件夹----
dir.create("input/")
dir.create("output/")

# 2 获取数据----
## 2.1 本地获取数据----
dat_expr <- read.csv("input/GSE56815_Datasets_Matrix.csv", row.names = 1, check.names = F)
dat_group <- read.csv("input/GSE56815_Datasets_Group.csv", check.names = F)
KeyGenes <- read.csv("input/Key_Genes.csv", check.names = F)

## 2.2 数据处理----
dat_group_filter <- dat_group[dat_group$group == "OP",]
dat_expr_filter <- dat_expr[,dat_group_filter$ID]

input <- dat_expr[KeyGenes$x,dat_group_filter$ID]

# 3 一致性聚类分析----
res_cluster <- ConsensusClusterPlus(
  as.matrix(input),
  ## 最大聚类数量
  maxK = 6,
  ## 重复聚类次数
  reps = 500,
  ## 样本的抽样比例
  pItem = 0.9,
  ## 样本的特征比例
  pFeature = 1,
  ## 聚类算法,可选：'hc','pam','km'
  clusterAlg = 'pam',
  ## 输出文件夹名
  title = 'consensus_cluster',
  ## 子样本聚类方法和一致性矩阵聚类方法
  innerLinkage = 'average',
  finalLinkage = 'average',
  ## 聚类距离,可选：'pearson','spearman','euclidean','binary','maximum','canberra','minkowski'
  distance = 'spearman',
  plot = 'pdf',
  writeTable = T,
  seed = 2025,
  verbose = T,
  ## 如何处理相关距离
  corUse = 'everything'
)

# 4 一致性聚类分析结果输出及差异可视化----
## 4.1 亚型分组输出----
dat_cluster <- data.frame(
  sample = colnames(input),
  cluster = paste0('Cluster', res_cluster[[2]]$consensusClass)#分组修改
)

dat_cluster <- dat_cluster[order(dat_cluster$cluster),]
write.csv(dat_cluster,"output/1-Cluster_group.csv",row.names = F)

# 4.2 3D-PCA可视化----
## 数据降维处理
pca_res <- PCA(t(dat_expr_filter[,dat_cluster$sample]), graph = F)

## 整理PCA结果，提取3个主成分
dat_pca_3d <- data.frame(pca_res$ind$coord[, c(1,3,2)])
colnames(dat_pca_3d) <- paste0(colnames(dat_pca_3d), ' (', round(pca_res$eig[c(1,3,2), 2], 1), '%)')

## 绘制分组PCA图
pdf(file = 'output/2-3D_PCA_cluster.pdf', width = 8, height = 7)
scatterplot3d(
  dat_pca_3d[,c(3,2,1)],
  ## 立方体角度
  angle = 124,
  color = ifelse(dat_cluster$cluster == 'Cluster1', '#7876B1', '#f199bc'),
  ## 点型
  pch = 16
)
legend(
  'right',
  legend = factor(c('Cluster1', 'Cluster2')),
  col = c('#7876B1', '#f199bc'),
  pch = 16
)
dev.off()


# ## 鼠标旋转----
# # 安装并加载rgl包（若未安装）
# if (!require("rgl")) install.packages("rgl")
# library(rgl)
# 
# # 计算PCA（保持原有代码）
# pca_res <- PCA(t(dat_expr_filter[, dat_cluster$sample]), graph = F)
# 
# # 整理PCA结果，提取3个主成分（保持原有代码）
# dat_pca_3d <- data.frame(pca_res$ind$coord[, c(1, 3, 2)])
# colnames(dat_pca_3d) <- paste0(
#   colnames(dat_pca_3d), 
#   ' (', 
#   round(pca_res$eig[c(1, 3, 2), 2], 1), 
#   '%)'
# )
# 
# # 准备颜色向量
# colors <- ifelse(dat_cluster$cluster == 'Cluster1', '#7876B1', '#f199bc')
# 
# # 打开3D交互窗口
# open3d()
# 
# # 绘制3D散点图（支持鼠标交互）
# plot3d(
#   x = dat_pca_3d[, 3],  # X轴（对应原代码的第3列）
#   y = dat_pca_3d[, 2],  # Y轴（对应原代码的第2列）
#   z = dat_pca_3d[, 1],  # Z轴（对应原代码的第1列）
#   col = colors,         # 点颜色
#   size = 5,             # 点大小（可调整）
#   xlab = colnames(dat_pca_3d)[3],  # X轴标签
#   ylab = colnames(dat_pca_3d)[2],  # Y轴标签
#   zlab = colnames(dat_pca_3d)[1],  # Z轴标签
#   main = "3D PCA Cluster Plot"     # 标题
# )
# 
# # 添加图例
# legend3d(
#   "topright",  # 图例位置
#   legend = c('Cluster1', 'Cluster2'),
#   col = c('#7876B1', '#f199bc'),
#   pch = 16,    # 点型
#   cex = 1      # 图例大小
# )
# 
## 4.3 热图----
dat_heatmap <- dat_expr_filter[KeyGenes$x,dat_cluster$sample]
p_heatmap <- pheatmap(dat_heatmap,
                      # 对行归一化（每个基因在样本中的表达量）
                      scale = 'row',
                      # 列注释
                      annotation_col = data.frame(Group = dat_cluster$cluster, 
                                                  row.names = dat_cluster$sample),
                      # 列注释颜色
                      annotation_colors = list(Group = rlang::set_names(
                        c('#7876B1', '#f199bc'), c("Cluster1", "Cluster2"))),
                      # 热图颜色
                      color = colorRampPalette(
                        c('#4DBBD5', '#4DBBD5', 'white', '#E64B35', '#E64B35'))(50),
                      # 颜色范围（注意这里的50要和上面括号中的50保持一致）
                      breaks = c(seq(-3, 3, length = 50)),
                      # 行聚类和列聚类
                      cluster_cols = F,
                      cluster_rows = T,
                      labels_col = '',
                      border_color = NA,
                      main = "")
p_heatmap
ggsave(file = 'output/3-HeatMap.pdf', p_heatmap, width = 8, height = 6)


## 4.4 分组比较图----
# 宽形数据转长格式
ESRDEGs_long <- dat_heatmap %>%
  t() %>% 
  data.frame() %>%
  dplyr::mutate(Sample = rownames(.)) %>%
  merge(dat_cluster, by.x = "Sample", by.y = "sample")  %>%
  tidyr::gather(key = geneid, value, -c(Sample, cluster))
# 修改：疾病组和对照组名称
ESRDEGs_long$Group <- factor(ESRDEGs_long$cluster,
                             levels = c("Cluster1", "Cluster2"))

# 绘制分组箱线图

ES_barplot<-ggplot(ESRDEGs_long,aes(x=geneid,y=value,fill=Group))+
  geom_boxplot(width=0.7,size=0.3,outlier.color = NA)+
  # 修改：分组颜色
  theme_bw()+scale_fill_manual(values = c('#7876B1', '#f199bc'))+
  theme(panel.grid = element_blank())+
  stat_compare_means(method	= "wilcox.test",#hide.ns = TRUE, 
                     #comparisons = comparisons_list, 
                     symnum.args = list(cutpoints = c(0,0.001, 0.01, 0.05, 1),
                                        symbols = c("***", "**", "*", "ns")),
                     label = "p.signif")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,color="black"))+
  theme(legend.position = 'top')+xlab('')+
  ylab('Gene Expression')+labs(fill='Group')+
  theme(text = element_text(size = 14))
ES_barplot


ggsave(ES_barplot,file="output/4-Boxplot_Datasets.pdf",width = 5.6, height = 5)


# 4 保存工作环境----
save.image("ConsensusCluster.RData.gz",compress = "gzip")

