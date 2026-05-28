# 1 环境变量准备----
## 1.1 清空环境----
rm(list=ls())
gc()

## 1.2 R包安装----
#定义一个函数来检查并安装所需的R包
install_if_missing <- function(packages) {
  installed_packages <- rownames(installed.packages())
  for (pkg in packages) {
    if (!(pkg %in% installed_packages)) {
      BiocManager::install(pkg, dependencies = TRUE, update = FALSE)
    }
  }
}

#检查安装的包列表
required_packages <- c("e1071", "parallel",'glmnet','dplyr','ggplot2')

#调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包与函数----
library(e1071)
library(parallel)
library(glmnet)
library(dplyr)
library(ggplot2)
source('msvmRFE-Function.R')

# 创建输出文件夹----
dir.create("output/")

## 1.4 自定义变量名----
cont <- "Control"
treat <- "OP"


## 1.5 读取数据----
data<-read.csv("input/GSE56815_Datasets_Matrix.csv",check.names = F,row.names = 1)
range(data)
gene<-read.csv("input/Module Genes.csv")
bb<-intersect(rownames(data),gene$x)
group <- read.csv("input/GSE56815_Datasets_Group.csv")
data1<-data[bb,group$ID]#只保留输入基因的表达矩阵，并且按分组表格中的顺序排序

all(colnames(data) == group$ID)

ferr_rt <- t(data1)

# 添加group列并移动到第一列
ferr_rt <- ferr_rt %>% 
  as.data.frame() %>% 
  mutate(group = group$group) %>% 
  select(group,everything())
ferr_rt$group <- ifelse(ferr_rt$group == cont, 0,1)
ferr_rt$group <- as.factor(ferr_rt$group)
ferr_rt_train <- ferr_rt[2:ncol(ferr_rt)]

# 2 机器学习----
## 2.1 SVM----
# 种子
set.seed(1005) 
input <- ferr_rt
svmRFE(input, k=10, halve.above=100)

#设置折数
nfold = 10
nrows = nrow(input)
folds = rep(1:nfold, len=nrows)[sample(nrows)]

# 并行计算
cl <- makeCluster(30)
clusterEvalQ(cl, {
  library(e1071)
  source("msvmRFE-Function.R")
})
clusterExport(cl, c("input", "folds"))
folds = lapply(1:nfold, function(x) which(folds == x))

#运行n折svm并计算最佳特征排序
results = parLapply(cl, folds, svmRFE.wrap, input, k=10, halve.above=100)
results
top.features = WriteFeatures(results, input, save=F)
head(top.features)

# 运行不同特征数目情况下交叉验证的错误率，精确度计算
# featsweep <- readRDS('output/featsweep.rds')
featsweep = parLapply(cl, 1:length(top.features$FeatureName),
                      FeatSweep.wrap, results, input)
stopCluster(cl)
saveRDS(featsweep,file = "output/featsweep.rds")

## 2.2 SVM结果绘图----
# 计算第一列的最小类别比例
no_info <- min(prop.table(table(input[, 1])))
errors <- sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))
which.min(errors)

pdf("output/2-SVM_Error.pdf",width = 8.1,height = 5)
PlotErrors(errors, no.info=no_info)
dev.off()

pdf("output/2-SVM_Accuracy.pdf",width = 8.1,height = 5)
Plotaccuracy(1-errors,no.info=no_info)
dev.off()
which.min(errors)

svm.res <- top.features[1:which.min(errors), "FeatureName"]
svm.res
write.csv(svm.res,"output/2-SVM_Genes.csv",row.names = F)

# ## 2.3 SVM模型基因重要度排序绘图----
# ##错误率最小的基因的平均等级
# svm_features <- top.features[top.features$FeatureName %in% svm.res,]
# p<-ggplot(svm_features, aes(x = AvgRank, y = reorder(FeatureName, AvgRank))) +
#   geom_segment(aes(xend = AvgRank, yend = FeatureName), 
#                x = 0, 
#                color = "orange") +
#   geom_point(aes(size = AvgRank), color = "orange") + 
#   scale_size_continuous(range = c(0,3))+
#   labs(x = "AvgRank", y = "Genes") +
#   theme_bw() + 
#   theme(plot.title = element_text(size = 7,face = "bold",hjust = 0.5),
#         panel.border = element_rect(fill = NA, linewidth = 0.65 * 0.25),
#         axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5),
#         axis.text = element_text(colour = "black",size=6),
#         legend.text = element_text(colour = "black",size=6),
#         legend.title = element_text(colour = "black",size=6),
#         legend.key.size = unit(0.2,"cm"),legend.spacing = unit(0.1, "cm"),
#         legend.background = element_blank(),plot.background = element_blank(), 
#         panel.grid = element_blank(),
#         axis.ticks = element_line(
#           colour = "black",
#           linewidth = 0.65 * 0.25, 
#           # 刻度线线条端点样式:圆形（round）、平直（butt）、方形（square）
#           lineend = NULL                        
#         ), 
#         axis.ticks.length = unit(0.1, "cm"), 
#         axis.line = element_line(
#           colour = "black",
#           linewidth = 0.65 * 0.25, 
#           lineend = NULL))+
#   coord_flip()
# ggsave(plot = p,file=paste0("output/2-SVM-imp.pdf"),
#        width =10,height =5,units = "cm")

# 4 保存工作环境----
save.image("2-SVM.RData.gz",compress = "gzip")
