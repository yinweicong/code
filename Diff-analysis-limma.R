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

#检查安装的包列表
required_packages <- c('limma','dplyr','RCircos','VennDiagram','tidyverse',
                       'ggvenn','pheatmap','ggrepel')

#调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(limma)
library(dplyr)
library(RCircos)
library(VennDiagram)
library(tidyverse)
library(ggvenn)
library(pheatmap)
library(ggrepel)

## 1.4 创建文件夹----
dir.create("input/")
dir.create("output/")

## 1.5 定义变量----
pheno_abbr <- "HP"    # 表型缩写
treat_name = "OP"    # 疾病组命名
con_name = "Control"  # 对照组命名


# 2 读取数据----
RGs <- as.data.frame(data.table::fread("input/HPRGs.csv",header = T))
GSE_mat <- data.table::fread("input/GSE56815_Datasets_Matrix.csv",data.table = F)
rownames(GSE_mat)<-GSE_mat$V1
GSE_mat<-GSE_mat[,-1]
GSE_group <- data.table::fread("input/GSE56815_Datasets_Group.csv",
                               data.table = F,header = T)

GSE_mat <- GSE_mat[,GSE_group$ID]###样本对应
all(colnames(GSE_mat) == GSE_group$ID)###需要结果为TRUE

# 3 差异分析----
raw_count <- GSE_mat
df <- GSE_group
group <- factor(GSE_group$group,levels = c(treat_name,con_name))

# 实验设计矩阵
design <- model.matrix(~ 0 + group)
rownames(design) <- df$geo_accession
colnames(design) <- levels(group)
head(design)

# 线性建模
fit <- lmFit(raw_count,design)
cont.matrix <- makeContrasts(contrasts = paste0(treat_name,"-",con_name), 
                             levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)

# 经验贝叶斯调整
fit2 <- eBayes(fit2)
plotSA(fit2)

# 筛选差异基因
dif <- topTable(fit2, coef = 1, n = Inf) %>% na.omit()
dif$gene_symbol <- row.names(dif)
head(dif)

# 查看阈值的差异基因数目
length(which((abs(dif$logFC) > 1) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0.5) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0.4) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0.3) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0.25) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0.20) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0.10) & (dif$P.Value < 0.05)))
length(which((abs(dif$logFC) > 0) & (dif$P.Value < 0.05)))

# 修改筛选阈值，视情况选择adj.p或P.Value阈值
logFC_cutoff <- 0 # 修改合适阈值
dif.up <- dif %>% filter(logFC > logFC_cutoff & P.Value < 0.05)
dif.down <- dif %>% filter(logFC < -logFC_cutoff & P.Value < 0.05)

dif <- dif %>% mutate(group = case_when(
  gene_symbol %in% dif.up$gene_symbol ~ "Up",
  gene_symbol %in% dif.down$gene_symbol ~ "Down",
  TRUE ~ "Not"))


# 4 获取表型相关差异基因----
DEGs <- rbind(dif.up,dif.down)
RDEGs <- intersect(rownames(DEGs),RGs$x)


# 5 结果可视化----
## 5.1 火山图----
# 修改：P.Value或者adj.p与上面保持一致
dat_volcanoplot <- dif[, c('logFC', 'P.Value', 'group')]
dat_volcanoplot$logP <- -log10(dat_volcanoplot$P.Value)
dat_volcanoplot$change <- factor(dat_volcanoplot$group,
                                 levels = c('Down', 'Not', 'Up'))

# 火山图添加基因标签
data_label <- dat_volcanoplot[rownames(dat_volcanoplot) %in% RDEGs,]
data_label$gene_symbol <- rownames(data_label)

p_volcano <- ggplot(dat_volcanoplot, aes(logFC, logP, color = change)) +
  geom_point(alpha = 0.6) +
  theme_bw() +
  # 修改：P.Value或者adj.p
  labs(x = 'LogFC', y = '-Log10(p value)', color = 'Significance') +
  geom_hline(yintercept = -log10(0.05), lty = 2) +
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff), lty = 2) +
  #scale_x_continuous(limits = c(-1.5, 1.5)) +
  scale_color_manual(values = c('#4DBBD5', 'grey', '#E64B35'))+
  ggtitle("GSE56815_Datasets")+
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        panel.grid.major = element_blank(), # 移除主网格线
        panel.grid.minor = element_blank()   # 移除次网格线
        )#+
# #火山图添加标签基因
# geom_point(size= 1,shape=1,color="black",data=data_label)+ 
# geom_text_repel(data = data_label, aes(label = gene_symbol),
#                 color="black",size = 3,
#                 cex = 2,max.overlaps = 30,min.segment.length = 0)
p_volcano
ggsave(file = 'output/1-vocano_limma.pdf', p_volcano, width = 7, height = 6)

## 5.2 韦恩图----
p_venn <- ggvenn(
  list(DEGs = DEGs$gene_symbol, HPRGs = RGs$x),
  # 下面要与列表中的命名一致
  c('DEGs', 'HPRGs'),
  # 不展示比例
  show_percentage = F,
  fill_alpha = 0.5,
  stroke_color = NA,
  fill_color = c('#c6dbef', '#ffb3bf'))
p_venn
ggsave(file = 'output/2_venn.pdf', p_venn, width = 5, height = 5)

## 5.3 热图----
dat_RDEGs <- DEGs[RDEGs,]

# 当表型相关差异基因较多时选择logFC_top20展示热图
if (length(RDEGs)>20){
  RDEGs_sorted <- dat_RDEGs[order(dat_RDEGs$logFC), ]
  top_20 <- RDEGs_sorted[c(1:10,(nrow(RDEGs_sorted) - 9):nrow(RDEGs_sorted)), ]
  DEG_heatmap <- top_20$gene_symbol
}else{
  DEG_heatmap <- RDEGs
}
dat_heatmap <- GSE_mat[DEG_heatmap,]

p_heatmap <- pheatmap(dat_heatmap,
                      # 对行归一化（每个基因在样本中的表达量）
                      scale = 'row',
                      # 列注释
                      annotation_col = data.frame(Group = GSE_group$group, 
                                                  row.names = GSE_group$ID),
                      # 列注释颜色
                      annotation_colors = list(Group = rlang::set_names(
                        c('#83a78d', '#f0A274'), c(con_name, treat_name))),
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
                      main = "GSE56815_Datasets")
p_heatmap
ggsave(file = 'output/3-HeatMap.pdf', p_heatmap, width = 8, height = 6)

# ## 5.4 染色体定位图----
# chr <- read.csv("input/chromosome_locate_input.csv") # 输入文件，不用改
# chr_gene <- chr[which(chr$Gene %in% RDEGs),]
# 
# pdf(width = 8.1,height = 8,file = "output/4-Chromosome_Localization.pdf")
# data(UCSC.HG38.Human.CytoBandIdeogram)
# cyto.info <- UCSC.HG38.Human.CytoBandIdeogram
# RCircos.Set.Core.Components(cyto.info)
# RCircos.Set.Plot.Area()
# RCircos.Chromosome.Ideogram.Plot()
# RCircos.Gene.Connector.Plot(chr_gene, track.num = 1, side = "in")
# RCircos.Gene.Name.Plot(chr_gene, name.col=4,track.num=2, side="in")
# dev.off()

## 5.5 输出表型相关差异基因文件----
write.csv(RDEGs, file = paste0("output/5-",pheno_abbr,"RDEGs.csv"), row.names = F)
write.csv(dif, "output/DiffAnalysis_logFC=0_pvalue=0.05.csv")

## 5.6 输出GSEA富集分析输入文件----
write.csv(dif[,1,drop = F],"output/6-GSEA_input.csv")

# 6 保存工作环境----
save.image("1-diffexp.RData.gz",compress = "gzip")
