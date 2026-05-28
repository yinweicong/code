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
required_packages <- c("GSVA", "pheatmap", "ggplot2","limma","corrgram",
                       "GSEABase","ggthemes","ggpubr")

# 调用函数进行检查和安装
install_if_missing(required_packages)


## 1.3 加载R包----
library(GSVA)
library(pheatmap)
library("GSEABase")
library(ggplot2)
library(limma)
library(corrgram)
library(ggthemes)
library(ggpubr)


## 1.4 创建输出文件夹----
dir.create("input/")
dir.create("output/")


# 2 读取文件----
GSE_mat <- read.csv("input/GSE56815_Datasets_Matrix.csv",header = T)
GSE_mat <- as.data.frame(GSE_mat)
rownames(GSE_mat)<-GSE_mat[,1]
GSE_mat<-GSE_mat[,-1]

group <- read.csv("input/1-Cluster_group.csv",header = T)
data_exp<-GSE_mat[,group$sample]

geneset <- getGmt(file.path("input/c2.cp.v2023.2.Hs.symbols.gmt"))

# 3 GSVA分析----
data_exp<-as.matrix(data_exp)
GSVA_res <- gsva(data_exp, geneset, mx.diff=FALSE, verbose=FALSE, parallel.sz=1)
write.csv(GSVA_res,"output/GSVA_correlation_all.csv",row.names = T)

# 4 不同分组的功能富集差异分析----
group_list <- factor(group$cluster,levels = c("Cluster1","Cluster2"))
design <- model.matrix(~group_list)
colnames(design) <- levels(group_list)
rownames(design) <- colnames(GSVA_res)

fit <- lmFit(GSVA_res, design)
fit <- eBayes(fit, trend=TRUE)
output <- topTable(fit, coef=2,n=Inf)
nrow(output)
write.table(output,"output/GSVA_DiffAnalysis_all.txt",col.names = T,
            row.names = T,sep = "\t",quote = F )

#对结果进行筛选
output_filter<-output[(output$P.Value < 0.05),]
output_filter <- dplyr::arrange(output_filter,desc(logFC))
output_filter <- rbind(head(output_filter,10),tail(output_filter,10))
write.table(output_filter,"output/GSVA_DiffAnalysis.txt",col.names = T,
            row.names = T,sep = "\t",quote = F )

#只保留符合要求的通路相关性矩阵
deg_h<-GSVA_res[which(rownames(GSVA_res) %in% rownames(output_filter)),]
deg_h<- deg_h[order(row.names(deg_h)),]
write.csv(deg_h,"output/GSVA_correlation_diff.csv",row.names = T)

annotation_col=data.frame(Group= group_list)
rownames(annotation_col) = colnames(data_exp)

# 4 可视化----
## 4.1 热图----
group <- dplyr::arrange(group,cluster)
deg_h <- deg_h[,group$sample]
rownames(deg_h) <- rownames(deg_h) %>% 
  gsub("_", " ", .) %>%
  stringr::str_wrap(width = 50)

col1 <- colorRampPalette(colors = c("#4DBBD5","white","#E64B35"))(50)
ann_colors = list(Group = c(Cluster1 = "#7876B1",Cluster2 = "#f199bc"))

p_heatmap <- pheatmap(deg_h,cluster_col=F,cluster_rows = T,
             color =col1,
             border_color=NA,
             show_rownames = T,show_colnames = F,
             fontsize =6,
             fontsize_row = 5,
             annotation_col=annotation_col,annotation_colors = ann_colors)

ggsave(plot=p_heatmap,file="output/1-Heatmap.pdf",
       width = 16,height = 10,units = "cm")
deg_h <- deg_h[p_heatmap$tree_row$order,] # 按聚类数排序


## 4.2 分组比较图----
cb2<-as.data.frame(t(deg_h))
immu<- rep(colnames(cb2),each=nrow(cb2)) 
immu <- factor(immu,levels = rev(rownames(deg_h)))
a<-group$cluster
group <- rep(a,ncol(cb2)) 
group <- factor(group,levels = c("Cluster1","Cluster2"))
value <- c() 
for (j in 1:ncol(cb2)) { value<-c(value,cb2[,j])}
value<-as.numeric(value)
Data <- data.frame(immu_cell=immu,group=group,value=value)
Data$immu_cell <- Data$immu_cell %>% 
  gsub("_", " ", .) %>%
  stringr::str_wrap(width = 60)

# Data$immu_cell
p<-ggplot(Data,aes(x=immu_cell,y=value,fill=group))+
  geom_boxplot(width=0.7,size=0.3,outlier.color = NA,linewidth=0.35,fatten=1)+
  theme_bw()+scale_fill_manual(values = c("#7876B1","#f199bc"))+
  theme(panel.grid = element_blank())+
  stat_compare_means(method	= "t.test",
                     symnum.args = list(cutpoints = c(0,0.001, 0.01, 0.05, 1),
                                        # 把p值转换成对应的*号
                                        symbols = c("***", "**", "*", "ns")),
                     label = "p.signif",vjust = 0.7,size=2)+
  theme(legend.position = 'top')+xlab('')+ylab('GSVA score')+
  labs(fill='Group')+
  theme(axis.text = element_text(size=5,colour = "black"),
        legend.text = element_text(size=6,colour = "black"),
        legend.title = element_text(size=6,colour = "black"),
        axis.title = element_text(size=6,colour = "black"))+
  coord_flip()
p
ggsave(plot=p,file="output/2-Boxplot-t.pdf",width = 16,height = 12,units = "cm")

# 4 保存工作环境----
save.image("GSVA.RData.gz",compress = "gzip")
