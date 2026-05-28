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
# 创建输出文件夹----
dir.create("output/")

## 1.4 自定义变量名----
cont <- "Control"
treat <- "OPN"


## 1.5 读取数据----
data<-read.csv("input/GSE56815_Datasets_Matrix.csv",check.names = F,row.names = 1)
range(data)
gene<-read.csv("input/Module Genes.csv")
bb<-intersect(rownames(data),gene$x)
group <- read.csv("input/GSE56815_Datasets_Group.csv")
data1<-data[bb,group$ID]#只保留输入基因的表达矩阵，并且按分组表格中的顺序排序

ferr_rt <- t(data1)

# 添加group列并移动到第一列
ferr_rt <- ferr_rt %>% 
  as.data.frame() %>% 
  mutate(group = group$group) %>% 
  select(group,everything())
ferr_rt$group <- ifelse(ferr_rt$group == cont, 0,1)
ferr_rt$group <- as.factor(ferr_rt$group)
ferr_rt_train <- ferr_rt[2:ncol(ferr_rt)]



# 2 LASSO回归----
lasso_exp <- ferr_rt_train
x <- as.matrix(lasso_exp)
# 修改：对照组名称
y <- ifelse(group$group == cont, 0,1)

# 绘制变量轨迹图
set.seed(2025)
fit_lasso = glmnet(x, y, family = "binomial",alpha = 1,lambda = NULL)
pdf(file = "output/3-LASSO_Lambda.pdf",height = 5,width = 8.1)
plot(fit_lasso, xvar = "dev", label = TRUE)
dev.off()

#绘制回归模型图
cvfit = cv.glmnet(x, y, family = "binomial", type.measure = "class")
pdf(file = "output/3-LASSO_Likelihood.pdf",height = 5,width = 8.1)
plot(cvfit)
dev.off()

cvfit$lambda.min
cvfit$lambda.1se
myCoefs <- coef(cvfit, s="lambda.min")
lasso_fea<-myCoefs@Dimnames[[1]][which(myCoefs != 0 )]
lasso_fea<-lasso_fea[-1]
lasso_fea
write.csv(lasso_fea,"output/3-lasso_hubGenes.csv",row.names = F)

# 3 Risk Score计算和分组----
dat <- as.matrix(ferr_rt_train)
tmp <- data[lasso_fea,]
tmp <- t(tmp)
tmp <- as.data.frame(tmp)
lasso_coef <- myCoefs@x
lasso_coef <- cbind(lasso_fea,lasso_coef[-1])
lasso_coef <- as.data.frame(lasso_coef)
rownames(lasso_coef) <- lasso_coef$lasso_fea
lasso_coef$V2 <- as.numeric(lasso_coef$V2)

## 3.1 表达加权系数求和计算riskscore----
risk.score <- apply(tmp,1,function(x){crossprod(as.numeric(x),
                                                lasso_coef[colnames(tmp),]$V2)})
tmp$RiskScore = risk.score

tmp1 <- tmp[ferr_rt$group==1,]
high.risk <- tmp1 %>%
  filter(RiskScore >= median(tmp1$RiskScore))
low.risk <- tmp1 %>%
  filter(RiskScore < median(tmp1$RiskScore))
tmp1<-rbind(high.risk,low.risk)
tmp1$cla <- c(rep('HighRisk',length(row.names(high.risk))),
              rep('LowRisk',length(row.names(low.risk))))
write.table(tmp,file = "output/3-LASSO_RiskScore.txt",sep="\t",row.names = T,quote=F)
write.table(tmp1[,ncol(tmp1),drop = F],file="output/LASSO_RiskGroup.txt",sep="\t",
            row.names=T,quote=F)
write.table(lasso_coef,file="output/3-LASSO_Coef.txt",sep="\t",row.names = T,quote=F)

# tmp <- tmp[group$ID,]
# dat_roc <- cbind(group$group,tmp$RiskScore)
# colnames(dat_roc)[2] <- "RiskScore"
# write.csv(dat_roc,"output/3-GSE100927Datasets_ROC.csv",row.names = F)
# 
# ## 3.2 输出模型基因和风险评分计算公式----
# ps<- ''
# ps2 <- ''
# # 修改模型基因数目
# for(i in 1:11){
#   ge <- lasso_coef[i, 1]
#   va <- round(lasso_coef[i, 2], 3)
#   ps <- paste0(ps, '，', ge)
#   ps2 <- paste0(ps2, ' + ', ge, ' * (', va, ')')
# }
# print(ps)
# print(ps2)
# 
# writeLines(ps, "output/3-LASSO-报告.txt")
# cat(ps2, file = "output/3-LASSO-报告.txt", append = TRUE) 

# 4 保存工作环境----
save.image("3-LASSO.RData.gz",compress = "gzip")

