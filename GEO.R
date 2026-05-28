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
required_packages <- c("GEOquery","dplyr","magrittr","ggplot2","sva","limma",
                       "FactoMineR","factoextra","stringr","purrr")

# 调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(GEOquery)
library(dplyr)
library(magrittr)
library(ggplot2)
library(sva)
library(limma)
library(FactoMineR)
library(factoextra)
library(stringr)
library(purrr)

## 1.4 创建文件夹----
dir.create("input/")
dir.create("output")
dir.create("output/训练集")
dir.create("output/验证集")

## 1.5 定义变量----
GSE_1 <- "GSE56815"   # 修改：GEO数据集
GSE_2 <- "GSE230665"
treat_name = "OP"    # 修改：疾病组命名
con_name = "Control"  # 对照组命名


# 2 获取数据----
## 2.1 下载原始矩阵数据----
# 本地获取数据
aset_1 <- getGEO(GSE_1,destdir = "input", AnnotGPL = F, getGPL = F)
aset_2 <- getGEO(GSE_2,destdir = "input", AnnotGPL = F, getGPL = F)

## 2.2 定义所需函数----
# 判断是否需要log2处理
log2_if_need <- function(data)
{
  print(c("before:",range(data)))
  ex <- as.data.frame(data)
  qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = T))
  LogC <- (qx[5] > 100) ||
    (qx[6]-qx[1] > 50 && qx[2] > 0) ||
    (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
  ## 如果LogC=T,就进行循环，如果存在小于0的数，就用非数填入
  if (LogC) {
    for(i in 1:ncol(ex)){
      ex[which(ex[,i] < 0),i] <- NaN
    }
    data <- log2(data + 1)
    print("log2 transform finished")
    print(c("after:",range(data)))
  }else{
    print("log2 transform not needed")
  }
  return(data)
}

# 整理分组信息
geo_group <- function(pdata, sample_id, group_id, treat_name, con_name, 
                      treat_key, con_key, desc){
  geogroup <- pdata %>% 
    dplyr::select(ID = sample_id, group0 = group_id) %>%
    dplyr::mutate(group = dplyr::case_when(
      grepl(treat_key, group0) ~ treat_name,
      grepl(con_key, group0) ~ con_name
    )) %>% 
    dplyr::select(1,3) %>% 
    dplyr::filter(group == treat_name | group == con_name) %>% 
    dplyr::arrange(group)
  if(desc){
    geogroup <- geogroup %>% 
      dplyr::arrange(desc(group))
  }
  message("Please check the order of samples!")
  return(geogroup)
}

# 整理芯片平台
gpl_pro <- function(gpl_name, probe_id, gene_id)
{
  gpl_name$gene_id <- strsplit(gpl_name[[gene_id]], split = " /// ") %>%
    lapply(function(x){
      x1 <- x
      if(length(x1) > 1) x1 <- x1[!grepl("^OTTHU", x1)]
      if(length(x1) == 0) x1 <- x[1]
      vec_gene = strsplit(x, split = " // ") %>% lapply(
        function(x) if(length(x) > 1) 
          return(x[2]) else return(x)) %>%
        unlist() %>% unique()
      vec_gene <- vec_gene[!grepl("^OTTHU", vec_gene)]
      vec_gene <- paste0(vec_gene, collapse = " /// ")
      return(vec_gene)
    }) %>% unlist()
  gpl_name <- gpl_name %>% 
    dplyr::select(probe_id, gene_id) %>% # 选择探针名和基因名列
    dplyr::filter(!grepl("///", .[,2])) %>% # 去除基因名中有///的
    dplyr::filter(.[,2] != "") %>% # 去除基因名为空的
    dplyr::filter(!grepl("---", .[,2])) %>% # 去除基因名中有---的
    dplyr::mutate(ID = as.character(ID)) %>% # 探针列转字符
    dplyr::rename(GENE_SYMBOL = gene_id) %>%  # 重命名基因列为GENE_SYMBOL
    dplyr::select(probe_id, GENE_SYMBOL)
  return(gpl_name)
}

# 探针ID转换，同一基因取均值
geo_matrix <- function(data_matrix, data_group, gpl_name){
  data_matrix <- data_matrix[, data_group$ID] %>% # 按group筛选并排序样本
    data.frame() %>% 
    dplyr::mutate(across(!where(is.numeric), as.numeric)) %>% 
    dplyr::mutate(ID = row.names(.) %>% as.character()) %>% 
    dplyr::left_join(., gpl_name, by = "ID") %>% 
    na.omit()
  gene_row <- data_matrix$GENE_SYMBOL
  data_matrix <- data_matrix %>% 
    dplyr::select(-ID, -GENE_SYMBOL) %>% 
    as.matrix()
  rownames(data_matrix) <- gene_row
  data_matrix <- data_matrix %>%  
    limma::avereps() %>%
    data.frame()
  print(dim(data_matrix))
  return(data_matrix)
}

## 2.3 数据清洗----
#cat("先整理分组信息再进行数据清洗")
# 需修改*_matrix.txt.gz文件（先完成分组文件，去掉其他疾病）
GSE_matrix_1 <- as.data.frame(exprs(aset_1$GSE56815_series_matrix.txt.gz))
#去掉无关条目
# 1. 转为字符向量（避免因子类型）
target_columns <- as.character(group_1$ID)
# 2. 筛选列：先取列名交集（防止目标列不存在）
valid_columns <- intersect(target_columns, colnames(GSE_matrix_1))
# 用 [, 列名] 筛选列（注意逗号前为空表示保留所有行）
GSE_matrix_1 <- GSE_matrix_1[, valid_columns, drop = FALSE] 
range(GSE_matrix_1)
GSE_matrix_1 <- na.omit(GSE_matrix_1)

# 有负值的情况先进行负值处理再取log
#GSE_matrix_1 = GSE_matrix_1-apply(GSE_matrix_1,1,min) # 减去每行最小值
GSE_matrix_1 <- log2_if_need(GSE_matrix_1)

GSE_matrix_2 <- as.data.frame(exprs(aset_2$GSE230665_series_matrix.txt.gz))
#GSE_matrix_2 <- GSE_matrix_2[,-c(9,11,15,19)]####去掉空值样本列
# #去掉无关条目
# # 1. 转为字符向量（避免因子类型）
# target_columns <- as.character(group_2$ID)
# # 2. 筛选列：先取列名交集（防止目标列不存在）
# valid_columns <- intersect(target_columns, colnames(GSE_matrix_2))
# # 用 [, 列名] 筛选列（注意逗号前为空表示保留所有行）
# GSE_matrix_2 <- GSE_matrix_2[, valid_columns, drop = FALSE] 
range(GSE_matrix_2)
GSE_matrix_2 <- na.omit(GSE_matrix_2)
# 有负值的情况先进行负值处理再取log
#GSE_matrix_2 = GSE_matrix_2-apply(GSE_matrix_2,1,min) # 减去每行最小值
GSE_matrix_2 <- log2_if_need(GSE_matrix_2)

## 2.4 整理分组信息----
# 需修改*_matrix.txt.gz文件
#AS_1 <- pData(aset_1[[2]])
AS_1 <- pData(aset_1$GSE56815_series_matrix.txt.gz)
colnames(AS_1) ## 方便后续复制上述的两列列名（这里是geo_accession和characteristics_ch1）
table(AS_1$characteristics_ch1.1)
AS_1 <- AS_1 %>%
  filter(
    str_detect(characteristics_ch1.2, "postmenopausal")  # 包含第一个关键词
    #| str_detect(characteristics_ch1.2, "osteoarthritis")             # 或者包含第二个关键词（用 | 表示“或”）
  )
table(AS_1$characteristics_ch1.1)#再次确认
group_1 <- geo_group(pdata = AS_1,
                     # 样本编号列名；分组信息列名（修改）
                     sample_id = "geo_accession", group_id = "characteristics_ch1.1", 
                     # 疾病组命名；对照组命名；是否降序可修改）
                     treat_name = treat_name, con_name = con_name, desc = F, 
                     # 疾病组关键字符串；对照组关键字符串（修改）
                     treat_key = "low", con_key = "high") 
group_1 <- group_1[order(group_1$group, decreasing = F),] #样本顺序,Control在前


AS_2 <- pData(aset_2$GSE230665_series_matrix.txt.gz)
colnames(AS_2)
table(AS_2$characteristics_ch1)
group_2 <- geo_group(pdata = AS_2,
                     # 样本编号列名；分组信息列名（修改）
                     sample_id = "geo_accession", group_id = "characteristics_ch1", 
                     # 疾病组命名；对照组命名；是否降序（修改）
                     treat_name = "OP", con_name = con_name, desc = F, 
                     # 疾病组关键字符串；对照组关键字符串（修改）
                     treat_key = "osteoporosis", con_key = "control") 
group_2 <- group_2[order(group_2$group, decreasing = F),] #样本顺序,Control在前


## 2.5 探针转换,同一基因取均值----
GPL_1 <- Table(getGEO(unique(AS_1$"platform_id"), 
                      destdir = "input", AnnotGPL = F))
colnames(GPL_1)
head(GPL_1$ID)
head(GPL_1$`Gene Symbol`)
# 探针和基因ID视情况修改为相应名称
gpl_1 <- gpl_pro(gpl_name = GPL_1, probe_id = "ID", gene_id = "Gene Symbol")
GSE_matrix_processed_1 <- geo_matrix(data_matrix = GSE_matrix_1, 
                                     data_group = group_1, gpl_name = gpl_1)

GPL_2 <- Table(getGEO(unique(AS_2$"platform_id"), 
                      destdir = "input", AnnotGPL = F))
colnames(GPL_2)
head(GPL_2$ID)
head(GPL_2$GENE_SYMBOL)
gpl_2 <- gpl_pro(gpl_name = GPL_2, probe_id = "ID", gene_id = "GENE_SYMBOL")
GSE_matrix_processed_2 <- geo_matrix(data_matrix = GSE_matrix_2, 
                                     data_group = group_2, gpl_name = gpl_2)


# 3 数据集标准化----
## 3.1 GSE_1----
# 标准化
GSE_matrix_adjusted_1 <- normalizeBetweenArrays(GSE_matrix_processed_1)
# 去除方差为0的行
GSE_matrix_adjusted_1 <- GSE_matrix_adjusted_1[apply(GSE_matrix_adjusted_1,
                                                     1, var) != 0,]
GSE_matrix_adjusted_1 <- as.data.frame(GSE_matrix_adjusted_1)
# 根据数据集的分组信息对数据集样本进行重新排列
GSE_matrix_adjusted_1 <-GSE_matrix_adjusted_1 [,group_1$ID]

## 3.2 GSE_2----
GSE_matrix_adjusted_2 <- normalizeBetweenArrays(GSE_matrix_processed_2)
GSE_matrix_adjusted_2 <- GSE_matrix_adjusted_2[apply(GSE_matrix_adjusted_2,
                                                     1, var) != 0,]
GSE_matrix_adjusted_2 <- as.data.frame(GSE_matrix_adjusted_2)
GSE_matrix_adjusted_2 <-GSE_matrix_adjusted_2 [,group_2$ID]


# 4 绘制校正前后boxplot,PCA图----
## 4.1 定义绘图函数----
# mytheme
mytheme <- 
  theme(plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"),
        plot.title = element_text(size = 7)) + 
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, size = 0.75 * 0.47)) +
  theme(axis.line = element_line(size = 0.75 * 0.47),
        axis.text = element_text(size = 6, color = "black"), 
        axis.title = element_text(size = 6),
        axis.ticks = element_line(size = 0.75 * 0.47)) +
  theme(legend.key = element_rect(color = NA,fill = NA),
        legend.key.size = unit(c(0.3, 0.3), "cm"),
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.margin = margin(),
        legend.box.margin = margin(),
        legend.box.spacing = unit(0, "cm"),
        legend.background = element_blank(), legend.spacing = unit(0, "cm"),
        legend.box.background = element_blank())


# 转长数据
dat_to_long <- function(raw_dat,combined_pd,cla){
  raw_dat <- cbind(rownames(raw_dat),raw_dat)
  rownames(raw_dat) <- NULL
  colnames(raw_dat)[1] <- "Gene"
  rownames(combined_pd) <- NULL
  raw_dat<-raw_dat[,-1]
  
  dat_long <- raw_dat %>%
    t() %>%
    data.frame() %>%
    dplyr::mutate(sample = rownames(.)) %>%
    dplyr::mutate(group = cla) %>%
    dplyr::mutate(sample = factor(.$sample, levels = .$sample)) %>%
    tidyr::gather(key = geneid, value, - c(sample, group))
  dat_long$sample <- factor(dat_long$sample,
                            levels = as.vector(unique(dat_long$sample)))
  return(dat_long)
}

# Boxplot绘图
dat_boxplot <- function(dat_long,GSEID,desc,group_col,boxplot_width,boxplot_high)
{
  boxplot <- 
    ggplot(dat_long, aes(sample, value)) + 
    geom_boxplot(aes(fill = group), lwd = 0.1 *0.47, outlier.shape = NA) + 
    scale_fill_manual(values = group_col) +
    labs(title = paste0(GSEID," ",desc," Normalization")) + 
    mytheme + # 自己的主题
    theme(legend.position = 'top', 
          legend.direction = "horizontal", 
          legend.title = element_blank(), 
          axis.title.x = element_blank(), 
          axis.title.y = element_blank(), 
          #axis.text.x = element_blank(), 
          #axis.ticks.x = element_blank(),
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) + 
    scale_y_continuous(limits = boxplot.stats(dat_long$value)$stats[c(1, 5)]*1.05,
                       expand = c(0,0)) +
    coord_cartesian(clip = "off")
  boxplot
  ggsave(paste0("output/", GSEID, " Boxplot ", desc, ".pdf"), 
         plot = boxplot, units = "cm", 
         width = boxplot_width, height = boxplot_high)
}     

# # PCA绘图
# pca_plot <- function(data,GSEID,desc,group_col,pca_width,pca_height,cla){
#   data <- as.matrix(t(data))
#   iris.pca<- PCA(data,graph =F,scale.unit = TRUE)
#   pdf(paste0("output/", GSEID," PCA ", desc, ".pdf"), 
#       width = pca_width, height = pca_height)
#   ind.p <- fviz_pca_ind(iris.pca, geom.ind = "point", col.ind = cla,
#                         palette =group_col,
#                         addEllipses = TRUE,
#                         legend.title = "Group")
#   ind.p <- ggpubr::ggpar(ind.p, title = paste(GSEID,desc, "Normalization"), 
#                          ggtheme = theme_bw())
#   print(ind.p)
#   dev.off()
# }

## 4.2 GSE_1 画校正前后的boxplot图----
group_col_1 = c("#83a78d","#f0a274")  # 修改：自定义绘图分组颜色
cla1 <- factor(group_1$group, levels = c(con_name,treat_name))
### 画校正前的boxplot图----
test_before_long_1 <- dat_to_long(GSE_matrix_processed_1,group_1,cla1)
boxplot_before_1 <- dat_boxplot(test_before_long_1,GSEID = GSE_1,
                                desc = "Before", group_col_1,
                                boxplot_width=10, boxplot_high=5)
### 画校正后的boxplot图----
test_after_long_1 <- dat_to_long(GSE_matrix_adjusted_1,group_1,cla1)
boxplot_after_1 <- dat_boxplot(test_after_long_1,GSEID = GSE_1,
                               desc = "After",group_col_1,
                               boxplot_width=10, boxplot_high=5)
## 4.3 GSE_2 画校正前后的boxplot图----
group_col_1 = c("#83a78d","#f0a274")  # 修改：自定义绘图分组颜色
cla2 <- factor(group_2$group, levels = c(con_name,treat_name))
### 画校正前的boxplot图----
test_before_long_2 <- dat_to_long(GSE_matrix_processed_2,group_2,cla2)
boxplot_before_2 <- dat_boxplot(test_before_long_2,GSEID = GSE_2,
                                desc = "Before", group_col_1,
                                boxplot_width=8.1, boxplot_high=5)
### 画校正后的boxplot图----
test_after_long_2 <- dat_to_long(GSE_matrix_adjusted_2,group_2,cla2)
boxplot_after_2 <- dat_boxplot(test_after_long_2,GSEID = GSE_2,
                               desc = "After",group_col_1,
                               boxplot_width=8.1, boxplot_high=5)


# 5 输出结果----
## 5.1 保存为csv文件----
write.csv(group_1,
          file = paste0("output/训练集/",GSE_1,"_Datasets_Group.csv"), row.names = F)
write.csv(GSE_matrix_adjusted_1,
          file = paste0("output/训练集/",GSE_1,"_Datasets_Matrix.csv"))

write.csv(group_2,
          file = paste0("output/验证集/",GSE_2,"_Datasets_Group.csv"), row.names = F)
write.csv(GSE_matrix_adjusted_2,
          file = paste0("output/验证集/",GSE_2,"_Datasets_Matrix.csv"))


## 5.2 保存为工作环境----
save.image("my_workspace.RData.gz",compress = "gzip")

