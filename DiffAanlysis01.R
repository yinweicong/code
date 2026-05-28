# 1 环境变量准备----
## 1.1 清空环境----
rm(list=ls())
gc()

## 1.2 R包安装----
# 定义一个函数来检查并安装所需的R包
install_if_missing <- function(packages) {
  installed_packages <- rownames(installed.packages())
  for (pkg in packages) {
    if (!(pkg %in% installed_packages)) {
      BiocManager::install(pkg, dependencies = TRUE, update = FALSE)
    }
  }
}

# 检查安装的包列表
required_packages <- c("dplyr", "limma",'ggplot2',
                       'corrgram','ggthemes','ggpubr','pROC')

# 调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(limma)
library(dplyr)
library(ggplot2)
library(corrgram)
library(ggthemes)
library(ggpubr)
library(pROC)

## 1.4 创建输出文件夹----
dir.create("input/")
dir.create("output/")


# 2 准备输入文件----
ES_GSE_mat <- as.data.frame(read.csv("input/GSE230665_Datasets_Matrix.csv"))
rownames(ES_GSE_mat) <- ES_GSE_mat$X
ES_GSE_mat <- ES_GSE_mat[,-1]
ES_sampleinfo <- as.data.frame(read.csv("input/GSE230665_Datasets_Group.csv"))
colnames(ES_sampleinfo) <- c('geo_accession', 'Group')
ES_GSE_mat <- ES_GSE_mat[,ES_sampleinfo$geo_accession]
identical(ES_sampleinfo$geo_accession,colnames(ES_GSE_mat))

# 3 提取关键基因表达谱----
genes <- read.csv("input/Key_Genes.csv")
colnames(genes) <- "gene_symbol"
ES_boxpgse <- ES_GSE_mat[genes$gene_symbol,]


# 4 绘制表型相关差异基因分组比较图----
# 宽形数据转长格式
ESRDEGs_long <- ES_boxpgse %>%
  t() %>% 
  data.frame() %>%
  dplyr::mutate(Sample = rownames(.)) %>%
  merge(ES_sampleinfo, by.x = "Sample", by.y = "geo_accession")  %>%
  tidyr::gather(key = geneid, value, -c(Sample, Group))
# 修改：疾病组和对照组名称
ESRDEGs_long$Group <- factor(ESRDEGs_long$Group, levels = c("Control", "OP"))

# 绘制分组箱线图

ES_barplot<-ggplot(ESRDEGs_long,aes(x=geneid,y=value,fill=Group))+
  geom_boxplot(width=0.7,size=0.3,outlier.color = NA)+
  # 修改：分组颜色
  theme_bw()+scale_fill_manual(values = c("#83a78d","#f0A274"))+
  theme(panel.grid = element_blank())+
  stat_compare_means(method	= "wilcox.test",
                     symnum.args = list(cutpoints = c(0,0.001, 0.01, 0.05, 1),
                                        symbols = c("***", "**", "*", "ns")),
                     label = "p.signif")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,color="black"))+
  theme(legend.position = 'top')+xlab('')+
  ylab('Gene Expression')+labs(fill='Group')+
  theme(text = element_text(size = 14))
ES_barplot
ggsave(ES_barplot,file="output/1-Boxplot_Datasets.pdf",width = 6.6, height = 5)


# 5 输出ROC绘图文件----
# 过滤表达差异不显著的基因
rank_results <- layer_data(ES_barplot, 2)
rank_results$gene <- genes$gene_symbol
filtered_results <- rank_results %>% filter(label != "ns")
dif_sig_genes <- filtered_results$gene

# 输出表达差异显著水平为*，**，***的基因
gene_1 <- rank_results %>% filter(label == "*") %>% pull(gene)
gene_2 <- rank_results %>% filter(label == "**") %>% pull(gene)
gene_3 <- rank_results %>% filter(label == "***") %>% pull(gene)

cat("显著水平为*的基因:\n", file = "output/报告.txt", append = TRUE)
cat(paste(gene_1, collapse = "，"), file = "output/报告.txt", append = TRUE)

cat("\n显著水平为**的基因:\n", file = "output/报告.txt", append = TRUE)
cat(paste(gene_2, collapse = "，"), file = "output/报告.txt", append = TRUE)

cat("\n显著水平为***的基因:\n", file = "output/报告.txt", append = TRUE)
cat(paste(gene_3, collapse = "，"), file = "output/报告.txt", append = TRUE)


# 准备差异基因ROC绘图文件
#ES_heatmap_c1 <- t(ES_GSE_mat[dif_sig_genes,])
ES_heatmap_c1 <- t(ES_boxpgse)
identical(rownames(ES_heatmap_c1),ES_sampleinfo$geo_accession)

# 调整ES_heatmap_c1矩阵列顺序，使其按字母升序排列
ES_heatmap_c1_sorted <- ES_heatmap_c1[,order(colnames(ES_heatmap_c1))]
# 查看表型相关差异基因
paste0(colnames(ES_heatmap_c1_sorted),collapse = ",")

# 输出绘图文件
# 修改差异基因的数目，一张ROC曲线基因数目4个
ms <- tapply(1:4, ceiling((1:4)/5), function(i) ES_heatmap_c1_sorted[,i])
ms_roc <- as.data.frame(ms[[1]])
ms_roc <- cbind(ES_sampleinfo$Group, ms_roc)
colnames(ms_roc)[1] <- 'Group'
write.csv(ms_roc,"output/ROC_genes.csv",row.names = F)


# 输出ROC图片
identical(ES_sampleinfo$geo_accession,rownames(ES_heatmap_c1_sorted))

dat_ROC <- read.csv("output/ROC_genes.csv")
# 添加ID和group列
dat_ROC <- merge(ES_sampleinfo, dat_ROC, by = "Group", all = TRUE)

y = colnames(dat_ROC)[1]
bioCol = c("#e64b35", "#FDD692", "#00a087", "#6AAFE6","#A593E0")
# 也可以自动选择曲线颜色
# if(ncol(dat_ROC) > 4){
#   bioCol = rainbow(ncol(dat_ROC))
# }

pdf("output/ROC_genes.pdf", width = 5, height = 5)
# 绘制第一个ROC曲线并计算AUC及95%CI
roc1 = roc(dat_ROC[, y], as.vector(dat_ROC[, 3]))
auc_ci <- ci.auc(roc1)  # 计算AUC的95%置信区间
aucText = c(paste0(colnames(dat_ROC)[3], 
                   ", AUC=", sprintf("%0.3f", auc(roc1)),
                   "(CI=", sprintf("%0.3f", auc_ci[1]), "-", sprintf("%0.3f", auc_ci[3]), ")"
                   ))
plot.roc(roc1, 
         col = bioCol[1],
         legacy.axes = TRUE, 
         grid = TRUE,
         auc.polygon = TRUE, 
         auc.polygon.col = adjustcolor(bioCol[1], alpha.f = 0.2),
         legacy.axes.margin = c(0, 1))

# 循环计算其他ROC曲线并绘图
for(j in 4:ncol(dat_ROC)) {
  roc1 = roc(dat_ROC[, y], as.vector(dat_ROC[, j]))
  auc_ci <- ci.auc(roc1)
  lines(roc1,
        col = bioCol[j - 2],
        legacy.axes = TRUE, 
        grid = TRUE)
  aucText = c(aucText, paste0(colnames(dat_ROC)[j], 
                              ", AUC=", sprintf("%0.3f", auc(roc1)),
                              "(CI=", sprintf("%0.3f", auc_ci[1]), "-", sprintf("%0.3f", auc_ci[3]), ")"
                              )) 
  plot.roc(roc1, 
           add = TRUE, 
           col = bioCol[j - 2], 
           auc.polygon = TRUE, 
           auc.polygon.col = adjustcolor(bioCol[j - 2], alpha.f = 0.2),
           legacy.axes.margin = c(0, 1))
}
legend("bottomright", 
       aucText, 
       lwd = 2, 
       bty = "n",
       col = bioCol[1:(ncol(dat_ROC) - 1)])

dev.off()

# #第一张ROC结束第二张ROC开始
# # 输出绘图文件
# # 修改差异基因的数目，一张ROC曲线基因数目
# ms <- tapply(5:7, ceiling((1:3)/3), function(i) ES_heatmap_c1_sorted[,i])
# ms_roc <- as.data.frame(ms[[1]])
# ms_roc <- cbind(ES_sampleinfo$Group, ms_roc)
# colnames(ms_roc)[1] <- 'Group'
# write.csv(ms_roc,"output/ROC_genes2.csv",row.names = F)
# 
# 
# # 输出ROC图片
# identical(ES_sampleinfo$geo_accession,rownames(ES_heatmap_c1_sorted))
# 
# dat_ROC <- read.csv("output/ROC_genes2.csv")
# # 添加ID和group列
# dat_ROC <- merge(ES_sampleinfo, dat_ROC, by = "Group", all = TRUE)
# 
# y = colnames(dat_ROC)[1]
# bioCol = c("#e64b35", "#FDD692", "#00a087", "#6AAFE6","#A593E0")
# # 也可以自动选择曲线颜色
# # if(ncol(dat_ROC) > 4){
# #   bioCol = rainbow(ncol(dat_ROC))
# # }
# 
# pdf("output/ROC_genes2.pdf", width = 5, height = 5)
# # 绘制第一个ROC曲线并计算AUC
# roc1 = roc(dat_ROC[, y], as.vector(dat_ROC[, 3]))
# aucText = c(paste0(colnames(dat_ROC)[3], 
#                    ", AUC=", sprintf("%0.3f", auc(roc1))))
# plot.roc(roc1, col = bioCol[1],legacy.axes = TRUE, grid = TRUE,
#          auc.polygon = TRUE, 
#          auc.polygon.col = adjustcolor(bioCol[1], alpha.f = 0.2),
#          legacy.axes.margin = c(0, 1))
# 
# # 循环计算其他ROC曲线并绘图
# for(j in 4:ncol(dat_ROC)) {
#   roc1 = roc(dat_ROC[, y], as.vector(dat_ROC[, j]))
#   lines(roc1, col = bioCol[j - 2],legacy.axes = TRUE, grid = TRUE)
#   aucText = c(aucText, paste0(colnames(dat_ROC)[j], 
#                               ", AUC=", sprintf("%0.3f", auc(roc1)))) 
#   plot.roc(roc1, add = TRUE, col = bioCol[j - 2], 
#            auc.polygon = TRUE, 
#            auc.polygon.col = adjustcolor(bioCol[j - 2], alpha.f = 0.2),
#            legacy.axes.margin = c(0, 1))
# }
# legend("bottomright", aucText, lwd = 2, bty = "n",
#        col = bioCol[1:(ncol(dat_ROC) - 1)])
# 
# dev.off()

# 6 保存工作环境----
save.image("DiffAanlysis.RData.gz",compress = "gzip")
