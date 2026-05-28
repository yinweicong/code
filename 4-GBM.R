# 1 环境变量准备----
## 1.1 清空环境----
## 需要在每个代码块之前清空所有文件及缓存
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
required_packages <- c("tidyverse", "caret",'gbm','vip','dplyr')

#调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(tidyverse)
library(caret)
library(gbm)
library(vip)
library(dplyr)

## 1.4输出文件夹----
dir.create("output/")

treat_name = "OP"    # 疾病组命名
con_name = "Control"  # 对照组命名

# 2 获取数据----
## 2.1 本地获取数据----
dat_expr <- read.csv("input/GSE56815_Datasets_Matrix.csv", row.names = 1, check.names = F)
dat_group <- read.csv("input/GSE56815_Datasets_Group.csv", check.names = F)
ModuleGenes <- read.csv("input/Module Genes.csv", check.names = F)

# 统一矩阵和分组ID
dat_group <- dat_group %>%
  mutate(
    # 将字符向量转换为因子，并指定水平顺序
    group = factor(dat_group$group, levels = c(con_name, treat_name))
  ) %>%
  arrange(group)  # 按因子水平排序
dat_expr <- dat_expr[,dat_group$ID]

# 返回TRUE再继续往下分析
all(colnames(dat_expr) == dat_group$ID) 
# TRUE

## 2.2 数据处理----
input = dat_expr[ModuleGenes$x,dat_group$ID] %>% 
  t() %>% as.data.frame()

input$group = ifelse( 
  dat_group$group == 'Control',
  '0', ## 正常组用0表示
  '1' ## 疾病组用1表示
)

# 3 GBM模型----
## 种子号
set.seed(2025)

data_train = input

## 3.1 训练集数据构建GBM模型----
## 创建模型训练配置对象
tr_control = trainControl(
  method = 'repeatedcv', ## 使用重复交叉验证的方法
  repeats = 5 ## 五折交叉验证
)

## 
model_gbm <- train(
  group ~ .,
  data = data_train,
  method = 'gbm',
  # 明确指定参数网格，避免重复
  tuneGrid = expand.grid(
    interaction.depth = 1,    # 树深度
    n.trees = 50,             # 树的数量
    shrinkage = 0.1,          # 学习率
    n.minobsinnode = 3       # 最小节点观测值（只在这里设置一次）
  ),
  trControl = tr_control,
  verbose = FALSE
)

# ## 训练模型
# model_gbm = train( 
#   group ~ .,
#   data = data_train,
#   method = 'gbm', ## 训练方法
#   tuneLength = 1, ## 只对参数进行一次调优
#   trControl = tr_control, ## 模型训练配置对象
# )

saveRDS(model_gbm,file = "output/4-GBM_model.rds")

# 4 计算变量重要度，取Top10----
vi_gbm <- vip(model_gbm, 5)$data

# 5 输出结果图及文件----
pdf(width = 8, height = 5, file = "output/6-GBM_importance.pdf")
vip(model_gbm,5) + 
  theme_classic() +
  labs(title = 'Feature Genes Importance(GBM)', x = 'Features', y = 'Importance') +
  geom_bar(stat = 'identity', fill = "#84B1ED")
dev.off()

write.csv(vi_gbm,"output/4-GBM_Genes.csv",row.names = F)

# 4 保存工作环境----
save.image("4-GBM.RData.gz",compress = "gzip")
