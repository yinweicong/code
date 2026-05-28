# 1 环境变量准备----
## 1.1 清空环境----
## 需要在每个代码块之前清空所有文件及缓存
rm(list=ls())
gc()

## 1.2 加载R包----
library(tidyverse)
library(VennDiagram)
library(ggvenn)

# 2 获取数据----
#logistic_Genes <- read.csv("../0-Logistic/output/0-Logistic_Genes.csv")
# RF_Genes <- read.csv("../1-RF/output/1-randomforest_genes.csv")
SVM_Genes <- read.csv("../2-SVM/output/2-SVM_Genes.csv")
LASSO_Genes <- read.csv("../3-LASSO/output/3-lasso_hubGenes.csv")
GBM_Genes <- read.csv("../4-GBM/output/4-GBM_Genes.csv")
#XGBoost_Genes <- read.csv("../5-XBoost/output/5-XGB_Genes.csv")
# 3 五种机器学习算法交集韦恩图----
# pdf(file = 'output/6-Venn.pdf', width = 8, height = 8)
# venn.plot <- venn.diagram(
#   x = list(
#     #logistic = logistic_Genes$x,
#     # RF = RF_Genes$x,
#     SVM = SVM_Genes$x,
#     LASSO = LASSO_Genes$x,
#     GBM = GBM_Genes$Variable
#     #XGBoost = XGBoost_Genes$Variable
#     ),
#   category.names = c( 'SVM', 'LASSO', 'GBM'),
#   # 不直接保存为文件，返回图形对象以便后续调整
#   filename = NULL,
#   # 颜色透明度
#   alpha = 0.3,
#   # 填充色
#   fill = c('#8EC0E4','#ED9282','#F6B352','#C5E99B', '#CCCCFF'),
#   # 区域边框线宽
#   lwd = 1,
#   # 边框颜色
#   col = c('#8EC0E4','#ED9282','#F6B352','#C5E99B', '#CCCCFF')
# )
# 
# grid.draw(venn.plot)
# dev.off()

# 4 四种机器学习算法交集韦恩图----
p_venn <- ggvenn(
 list(#logistic = logistic_Genes$x,
      # RF = RF_Genes$x,
      SVM = SVM_Genes$x,
      LASSO = LASSO_Genes$x,
      GBM = GBM_Genes$Variable
      #XGBoost = XGBoost_Genes$Variable
      ),
 # 下面要与列表中的命名一致
 c('SVM','LASSO', 'GBM'),
 # 不展示比例
 show_percentage = F,
 fill_alpha = 0.5,
 stroke_color = NA,
 fill_color = c('#8EC0E4','#ED9282','#F6B352'))#, '#CCCCFF'))
p_venn
ggsave(file = 'output/6_venn.pdf', p_venn, width = 5, height = 5)

# 4 五种机器学习算法交集基因----
# 对列表元素递归应用函数，逐步计算累积结果。
key_gene <- Reduce(intersect, list(#logistic_Genes$x,
                                   # RF_Genes$x,
                                   SVM_Genes$x, 
                                   LASSO_Genes$x,
                                   GBM_Genes$Variable
                                   #XGBoost_Genes$Variable
))
key_gene
write.csv(key_gene, file = 'output/Key_Genes.csv',row.names = F)
