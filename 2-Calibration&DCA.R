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
required_packages <- c("ggplot2", "ggthemes", "ggpubr","rms","ggDCA","rmda",
                       'pROC')

# 调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(ggplot2)
library(ggthemes)
library(ggpubr)
library(rms)
library(ggDCA)
library(rmda)
library(pROC)

## 1.4 自定义变量名----
con_name = "Control"  # 对照组命名
treat_name = "OP"    # 疾病组命名

## 1.5 创建文件夹----
dir.create("input")
dir.create("output")


# 2 读取输入文件----
data <- data.table::fread("input/GSE56815_Datasets_Matrix.csv",data.table = F)
rownames(data) <- data$V1
data<-data[,-1]
data<-as.data.frame(t(data[,]))

group <- data.table::fread("input/GSE56815_Datasets_Group.csv", data.table = F)
table(group$group)

gene <- read.csv("input/Key_Genes.csv")
phon <- data[,gene$x]
phon$cla<-c(rep(con_name,table(group$group)[1]),
            rep(treat_name,table(group$group)[2]))
identical(rownames(phon),group$ID)


# 3 绘制LASSO模型的Nomogram图----
colnames(phon)
formula <- as.formula(paste('cla~', paste("`",colnames(phon)[1:(ncol(phon)-1)],
                                          "`",sep = "",collapse = "+")))
fit <- lrm(formula, 
           data=phon, x=T, y=T,tol=1e-9,maxit=1000)
dc<-datadist(phon)
options(datadist="dc")
nom <- nomogram(fit,fun=plogis,fun.at =c(0.5,1) ,
                funlabel=c(paste0("Risk of ",treat_name)))
pdf(width = 9,height = 8,file = "output/2-Nomogram.pdf",onefile = F)
plot(nom,cex.axis=1.2,cex.var=1.5)
dev.off()

# #系数提取
# coefficients <- coef(fit)
# variable_names <- names(coefficients)
# lasso_coef <- data.frame(Gene = variable_names, Coefficient = coefficients)
# lasso_coef<-lasso_coef[-1,]
# #表达加权系数求和计算riskscore
# tmp<-phon[,-6] #需修改，将cla列去掉
# risk.score <- apply(tmp,1,function(x){crossprod(as.numeric(x),
#                                        lasso_coef[colnames(tmp),]$coefficients)})
# tmp$RiskScore = risk.score
# tmp1$cla<-c(rep('0',table(group$group)[1]),rep('1',table(group$group)[2]))
# tmp1$cla <- tmp1$cla%>% as.numeric()

# 4 绘制nomogram的校正曲线图----
# 使用0代表对照样本，使用1代表疾病样本
phon$cla<-c(rep('0',table(group$group)[1]),rep('1',table(group$group)[2]))
phon$cla <- phon$cla%>% as.numeric()
glm <- glm(formula,data=phon,
           family = binomial(link = "logit"),control=list(maxit=1000))
P1 <- predict(glm,type = 'response')
pdf(file = "output/3-CalibrationCurve.pdf",width = 9.01,height = 8.5)
val.prob(P1,phon$cla,cex = 1.5)
dev.off()

# 5 绘制模型基因DCA图----
complex<-decision_curve(formula,data = phon,
                        family = binomial(link ='logit'), 
                        thresholds = seq(0,1, by = 0.01),
                        confidence.intervals= 0.95,study.design = 'case-control',
                        population.prevalence= 0.3)

pdf(width = 5.1,height = 5,file = "output/4-DCA.pdf")
plot_decision_curve(complex,curve.names= c('Model'),
                    cost.benefit.axis =FALSE,col = c("#eea2a4"),
                    confidence.intervals =FALSE,
                    standardize = FALSE,xlim=c(0,0.75))
dev.off()
# #risks core的DCA图
# simple<- decision_curve(cla~RiskScore,data = tmp1, family = binomial(link ='logit'),
#                         thresholds= seq(0,1, by = 0.01),
#                         confidence.intervals =0.95,study.design = 'case-control',
#                         population.prevalence = 0.3)
# #单独画LASSO回归DCA图
# pdf(width = 5.1,height = 5,file = "output/5-DCA.pdf")
# plot_decision_curve(simple,curve.names= c('RiskScore'),
#                     cost.benefit.axis =FALSE,col = c("#f0a274"),
#                     confidence.intervals =FALSE,standardize = FALSE,xlim=c(0,0.75))
# dev.off()

# 4 保存工作环境----
save.image("2-Calibration&DCA.RData.gz",compress = "gzip")
