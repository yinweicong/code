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
required_packages <- c("dplyr", "openxlsx", "rvest","msig","stringr")

#调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(dplyr)
library(openxlsx)
library(rvest)
library(msig)
library(stringr)

## 1.4 创建文件夹----
dir.create("input/")
dir.create("output/")

## 1.5 定义变量----
pheno1 <- "Histone phosphorylation"
pheno1_file1 <- paste0("input/GeneCards-SearchResults_",pheno1,".csv")
pheno1_file2 <- "input/HPRGs.xlsx"

pheno_abbr <- "HP"#表型缩写

# 2 表型1合并、去重----

## 2.1 GeneCards来源----
pheno1_RGs_genecards <- data.table::fread(pheno1_file1,data.table = F)

## 选择蛋白编码基因并依据相关性分数筛选基因（可修改）
pheno1_RGs_genecards_filter <- pheno1_RGs_genecards %>% 
  dplyr::filter(Category == 'Protein Coding' & `Relevance score` > 0)

## 统一命名基因列
pheno1_RGs_genecards_filter <- pheno1_RGs_genecards_filter %>% 
  dplyr::select("Gene Symbol") %>% 
  dplyr::rename("gene" = "Gene Symbol")


## 2.2 文献来源----
# 定义函数：读取 Excel 文件中指定 sheet 的第一列(视情况修改列数)数据并合并
Merge_sheets_onecol_F <- function(file_path, selected_sheets) {
  all_data <- lapply(selected_sheets, function(sheet) {
    data <- readxl::read_excel(file_path, sheet = sheet,col_names = F)
    data[, 1]
  })
  merged_data <- unlist(all_data)
  return(merged_data)
}

# 指定要合并的 sheet 名称（需改）
selected_sheets <- c("T01")
pheno1_RGs_paper <- data.frame(Merge_sheets_onecol_F(pheno1_file2, 
                                                     selected_sheets))
colnames(pheno1_RGs_paper)[1] <- "gene"


## 2.3 表型基因的合并、去重（取并集）----
pheno1_RGs <- union(pheno1_RGs_genecards_filter$gene, pheno1_RGs_paper$gene) %>% 
  as.data.frame()
colnames(pheno1_RGs) <- "symbol"

# 表型基因和所有GEO数据集基因再取交集
GEO_genes_1 <- read.csv("input/GSE56815_Datasets_Matrix.csv")[,1]
GEO_genes_2 <- read.csv("input/GSE230665_Datasets_Matrix.csv")[,1]
GEO_genes <- intersect(GEO_genes_1, GEO_genes_2)#只能用于2个数据集

OSG <- intersect(pheno1_RGs$symbol, GEO_genes)
length(OSG)

# 5 输出结果保存为csv文件----
write.csv(OSG, file = paste0("output/",pheno_abbr,"RGs.csv"), row.names = F)

# 6 保存为工作环境----
save.image("my_workspace.RData.gz",compress = "gzip")

