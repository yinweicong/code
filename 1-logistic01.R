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
required_packages <- c("tidyverse", "randomForestSRC","survival","randomForest",
                       "ggplot2",'pROC')

# 调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(tidyverse)
library(randomForestSRC)
library(survival)
library(randomForest) 
library(ggplot2)
library(pROC)
## 1.4 创建文件夹----
dir.create("input")
dir.create("output")

# 2 读取输入文件----
data <- data.table::fread("input/GSE230665_Datasets_Matrix.csv",data.table = F)
rownames(data) <- data$V1
data<-data[,-1]
data<-as.data.frame(t(data[,]))

group <- data.table::fread("input/GSE230665_Datasets_Group.csv", data.table = F)

gene <- read.csv("input/Key_Genes.csv")
data <- data[,gene$x]
# 使用0代表对照样本，使用1代表疾病样本
data$group<-c(rep('0',table(group$group)[1]),rep('1',table(group$group)[2]))
identical(rownames(data),group$ID)


# # 3 划分验证集，6/4分----
# idx <- caret::createDataPartition(data$group, p = 0.6, list = F) %>% as.vector()
# dat_train <- data[idx, ]
# dat_test <- data[-idx, ]
# write.csv(dat_train,file = "output/dat_train.csv",row.names = T)
# write.csv(dat_test,file = "output/dat_test.csv",row.names = T)


# 4 Logistic----
# 分组列名称~特征列名
formula <- as.formula(paste('group~', paste("`",colnames(data)[1:(ncol(data)-1)],
                                            "`",sep = "",collapse = "+")))
data$group <- data$group%>% as.numeric()
model <- glm(formula, family = binomial(link = "logit"), 
             data = data)

# 查看模型摘要
summary(model)
# 生成验证集预测概率
predicted_probabilities2 <- predict(model, newdata = data, 
                                    type = "response") %>% as.data.frame()
colnames(predicted_probabilities2) <- "positive_class_probability"

#判断行名是否一样，若是，后续会直接加上分组
table(rownames(predicted_probabilities2) == rownames(data))
# 修改疾病对照分组名称
predicted_probabilities2$group <- ifelse(data$group == 0, "Control", "OP")

#更改列顺序，便于ROC
predicted_probabilities2 <- select(predicted_probabilities2,
                                   c("group","positive_class_probability"))

write.csv(predicted_probabilities2,
          "output/1-logisic预测概率_验证.csv",row.names = F)


# 5 绘制ROC曲线----
pdf(file = "output/1-ROC.pdf", width = 5, height = 5)
roc1 = roc(predicted_probabilities2[, 1], 
           as.vector(predicted_probabilities2[, 2]))
auc_ci <- ci.auc(roc1)
aucText = c(paste0(colnames(predicted_probabilities2)[2], 
                   "\n AUC=", sprintf("%0.3f", auc(roc1)),
                   " (95% CI: ", sprintf("%0.3f", auc_ci[1]), 
                   "-", sprintf("%0.3f", auc_ci[3]), ")"))
plot.roc(roc1, col = "#6AAFE6",legacy.axes = TRUE, grid = TRUE,
         auc.polygon = TRUE, 
         auc.polygon.col = adjustcolor("#6AAFE6", alpha.f = 0.2),
         legacy.axes.margin = c(0, 1))

legend("bottomright", aucText, lwd = 2, bty = "n",
       col = "#6AAFE6")

dev.off()

# 4 保存工作环境----
save.image("1-logistic.RData.gz",compress = "gzip")
