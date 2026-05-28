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
required_packages <- c("ggplot2", "ggthemes", "ggpubr","corrplot",'Rmisc',
                       'plyr','Hmisc')

# 调用函数进行检查和安装
install_if_missing(required_packages)

## 1.3 加载R包----
library(data.table)
library(dplyr)
library(ggplot2)
library(corrgram)
library(ggthemes)
library(ggpubr)
library(GSVA)
library(corrplot)
library(ggplot2)
library(Hmisc)
library("Rmisc")
library("plyr")
#BiocManager::install("ComplexHeatmap")
# library(ComplexHeatmap)


## 1.4 创建文件夹----
dir.create("input/")
dir.create("output/")

## 1.5 定义变量----
treat_name = "OP"    ## 疾病组命名
con_name = "Control"  ## 对照组命名



# 2 免疫浸润----
## 2.1 读取文件 ----
dat<-data.table::fread("input/GSE56815_Datasets_Matrix.csv",check.names = F) %>% data.frame(check.names = F)
row.names(dat) <- dat[,1]
dat <- dat[,-1]

dat_group<- data.table::fread("input/GSE56815_Datasets_Group.csv",check.names = F)
# type <- data.table::fread("ID转换TCGA-KIRC.csv")
# type <- type[which(type$gene_biotype_ensembl101 =="protein_coding"),] 
# dat <- dat[which(row.names(dat) %in% type$official_name),]#保留矩阵文件中里有ID的基因信息
# colnames(dat)<-gsub("\\.","-",colnames(dat))#把列名中的点换成"-"

# 统一矩阵和分组ID
dat_group <- dat_group %>%
  mutate(
    # 将字符向量转换为因子，并指定水平顺序
    group = factor(dat_group$group, levels = c(con_name, treat_name))
  ) %>%
  arrange(group)  # 按因子水平排序
dat<-dat[,dat_group$ID]
# 返回TRUE再继续往下分析
all(colnames(dat) == dat_group$ID) 


dat_cell_marker<-read.table("input/Immune marker genes.txt",sep=",",header = TRUE)
dat_cell_marker <- lapply(split(dat_cell_marker, dat_cell_marker$V2), function(x)
  unique(x$V1))# 提取免疫细胞marker基因

## 2.2 GSVA分析-----------
gsva_es1 <- ssgseaParam(as.matrix(dat),
                              # 各免疫细胞的marker基因
                              dat_cell_marker) %>% gsva() %>% as.data.frame()
write.csv(gsva_es1, "output/0-immu_ssgsea.csv")


# 3 可视化----
# #免疫细胞的热图（分组比较图阴性结果替换，放全部免疫细胞热图和相关性图）
# anno <- data.frame(dat_group = factor(dat_group$group,levels=c("Control","KD1")))
# rownames(anno) <- dat_group$sample
# annotation_col <- list(group = c(Control = "#31b7bc", KD1 = "#ff8e90"))
# 
# set.seed(123)
# colgaps <- dplyr::filter(anno,anno$group==levels(anno$group)[1])
# p <- pheatmap::pheatmap(gsva_es1,cluster_cols =F,cluster_rows = F,
#                         scale = "row",
#                         gaps_col = nrow(colgaps),#按组分割列
#                         show_colnames = T,show_rownames = T,
#                         fontsize = 6,
#                         # border_color = NA,#去边框
#                         annotation_col=anno,annotation_colors = annotation_col,
#                         color = colorRampPalette(c("#87CEFA","white","#B32424"))(100))
# 
# ggsave(plot=p,file="output/2-heatmap.pdf",width = 17,height = 12,units = "cm")
# dev.off()


## 3.1 免疫细胞分组比较图 ----
cb2<-as.data.frame(t(gsva_es1))
# cb2<-cb2[,which(colnames(cb2)%in% rownames(output))]
immu<- rep(colnames(cb2),each=nrow(cb2)) #组别变量
immu <- factor(immu) #组别因子化
a<-c(dat_group$group)
group <- rep(a,ncol(cb2)) #每个组别的两个属性
group <- factor(group,levels = c('Control','OP')) #属性因子化
value <- c() #随机赋值
for (j in 1:ncol(cb2)) { value<-c(value,cb2[,j])}
value<-as.numeric(value)
Data <- data.frame(immu_cell=immu,group=group,value=value) #生成数据框

#免疫细胞的分组比较图
immu_pvalue <- compare_means(value~group,data = Data,group.by = "immu_cell")
immu_pvalue <- immu_pvalue %>% arrange(immu_cell)
write.csv(immu_pvalue, "output/1-boxplot-immu_pvalue.csv")
p<-ggplot(Data,aes(x=immu_cell,y=value,fill=group))+
  geom_boxplot(width=0.7,size=0.3,outlier.color = NA,linewidth=0.1,fatten=1,position=position_dodge(0.85))+
  theme_bw()+scale_fill_manual(values = c("#83a78d","#f0a274"))+#颜色顺序同前面group因子化顺序一致。
  theme(panel.grid = element_blank())+
  stat_compare_means(symnum.args = list(cutpoints = c(0,0.001, 0.01, 0.05, 1),
                                        symbols = c("***", "**", "*", "ns")),label = "p.signif",size=1.5,hjust = 0.5,vjust = 0)+
  theme(axis.text.x = element_text(angle = 45,hjust = 1))+
  theme(legend.position = 'top')+xlab('')+ylab('Infiltration Abundance')+labs(fill='Group')+
  theme(axis.text = element_text(size=6,colour = "black"),
        legend.text = element_text(size=6,colour = "black"),
        legend.title = element_text(size=6,colour = "black"),
        axis.title = element_text(size=6,colour = "black"),
        plot.background = element_blank(),
        panel.background = element_blank(),
        legend.background = element_blank(),
        legend.box.background = element_blank(),legend.box.spacing = unit(1,"pt"),
        legend.margin = margin(1,0,0,0),
        plot.margin = margin(0,2,0,1))
p
ggsave("output/1-immu_barplot2.pdf",plot=p,width = 16.5,height = 12,units = "cm")
dev.off()

##3.2 免疫细胞的相关性热图--------------------------------

#取出分组比较图中具有统计学差异的免疫细胞的相关性矩阵
immu_pvalue_sig <- filter(immu_pvalue,immu_pvalue$p.signif != "ns")
cells <- immu_pvalue_sig$immu_cell %>% as.character()
col1 <- colorRampPalette(colors = c("#4DBBD5","white","#E64B35"),space="Lab")#定义颜色,相关性排序：低，中，高
immu<-t(gsva_es1[which((rownames(gsva_es1) %in% cells)),])
write.csv(immu, "output/2.immu-pvalue0.05.csv")

#method参数圆"circle", 方块"square", 椭圆"ellipse", 数字"number", 阴影"shade", 颜色"color", 饼形图"pie"
cairo_pdf("output/2-immu_corrplot.pdf",width = 12/2.54,height = 8/2.54,pointsize = 6,onefile = T,bg=NA)

corrplot(corr =cor(immu,method = 'spearman'),order="alphabet",type="upper",tl.pos="tp",bg=NA,method="color",#method参数换成上面几个中的一个就可以
         tl.col = "black",col=col1(50),cl.cex = 1,tl.cex = 1,cl.ratio = 0.2,mar = c(1,2,1,0))
corrplot(corr = cor(immu,method = 'spearman'),add=TRUE, type="lower", method="pie",order="alphabet",bg=NA,
         diag=FALSE,tl.pos="n", cl.pos="n",col=col1(50),mar = c(1,2,1,0))#"black"
dev.off()

#保存相关性矩阵
immu_cor <- cor(immu, method = "spearman")
write.csv(
  immu_cor, 
  "output/2-immune_corr.csv", 
  row.names = TRUE  # 保留免疫细胞名称
)

## 3.3 免疫细胞与基因之间的的相关性热图--------------------
group_list <- factor(dat_group$group,levels = c('Control','OP')) #属性因子化
gene <- data.table::fread("input/Key_Genes.csv",data.table = F)
hub <- gene$x
data1<-dat[hub,]

identical(colnames(gsva_es1),colnames(data1))  ##需要为TRUE

# #合并分组比较图中具有统计学差异的免疫细胞样本矩阵与目的基因的样本矩阵，前3列为免疫细胞，后面3列为目的基因

immu1<-cbind(t(gsva_es1[which(rownames(gsva_es1)%in% cells),]),t(data1[,]))
cor<-data.frame()
for (mm in (nrow(immu_pvalue_sig)+1):ncol(immu1)) {#目的基因所在列
  cor1<-data.frame(0,0,0,0)
  for (i in 1:nrow(immu_pvalue_sig)) {#免疫细胞所在列
    c<-rcorr(immu1[,i],immu1[,mm],type = 'spearman')
    cor1[i,1]<-c$r[2]
    cor1[i,2]<-c$P[2]
    cor1[i,3]<-colnames(immu1)[i]
    cor1[i,4]<-colnames(immu1)[mm]
  }
  cor<-rbind(cor,cor1)
}
colnames(cor)<-c("correlation","Pvalue","immu_cell","gene")
write.csv(cor, "output/3-immu_cor-cells-genes.csv")

cor4<-cor
cor4<-cor4[order(cor4$Pvalue,decreasing = T),]
cor4<-na.omit(cor4)
cor4 <- cor4 %>% dplyr::mutate(p.format=case_when(0.05 < Pvalue & Pvalue < 1 ~ "0.05 ~ 1",
                                                  0.01 < Pvalue & Pvalue <= 0.05 ~ "0.01 ~ 0.05",
                                                  0.001 < Pvalue & Pvalue <= 0.01 ~ "0.001 ~ 0.01",
                                                  Pvalue <= 0.001 ~ "0 ~ 0.001"))
y=factor(cor4$gene)
x=factor(cor4$immu_cell)
a<-factor(cor4$p.format,levels = c("0.05 ~ 1","0.01 ~ 0.05","0.001 ~ 0.01","0 ~ 0.001"))

p<-ggplot(cor4,aes(x,y))+ geom_point(aes(size=a,color=correlation),shape=20)+
  scale_colour_gradient(high="#E64B35",low="#4DBBD5")+
  scale_size_discrete(range=c(1,3))+
  # theme(plot.title = element_text(hjust = 0.5)) + ggtitle("Low")+
  theme_classic()+labs(size="Pvalue",x="",y="")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.text = element_text(colour = "black",size=6),
        legend.text = element_text(colour = "black",size=6),
        legend.title = element_text(colour = "black",size=6),
        legend.key.size = unit(0.2,"cm"),legend.spacing = unit(0.1, "cm"),legend.margin = margin(6,2,0,0),
        legend.background = element_blank(),plot.background = element_blank(),
        plot.margin = margin(6,0,0,0))+
  guides(colour = guide_colourbar(order = 1),
         size = guide_legend(order = 2))
p
ggsave(plot = p,file="output/3-immu_cor-cell-genes.pdf",width =8,height =8,units = "cm")

# #全部免疫细胞的相关性热图（阴性结果替换）
# col1 <- colorRampPalette(colors = c("#87CEFA","white","#B32424"),space="Lab")#定义颜色,相关性排序：低，中，高
# immu<-t(gsva_es1)
# 
# library(corrplot)
# #method参数圆"circle", 方块"square", 椭圆"ellipse", 数字"number", 阴影"shade", 颜色"color", 饼形图"pie"
# cairo_pdf("output/5-immu_corrplot.pdf",width = 12/2.54,height = 9/2.54,pointsize = 6,onefile = T,bg=NA)
# 
# corrplot(corr = cor(immu,method = 'spearman'),order="alphabet",type="upper",tl.pos="tp",bg=NA,method="color",#method参数换成上面几个中的一个就可以
#          tl.col = NA,col=col1(50),cl.cex = 0.8,tl.cex = 0.8,cl.ratio = 0.1,mar = c(0,0,0,0))
# corrplot(corr = cor(immu,method = 'spearman'),add=TRUE, type="lower", method="number",order="alphabet",number.cex = 0.5,number.digits = 2,bg=NA,
#          diag=FALSE,tl.pos="n", cl.pos="n",col=col1(50),mar = c(0,0,0,0),addgrid.col = NA)
# dev.off()
# 
# #全部免疫细胞与基因之间的的相关性热图（阴性结果替换）
# dat_group<- openxlsx::read.xlsx("input/group1.xlsx")
# group_list <- factor(dat_group$group,levels = c('Control','KD1')) #属性因子化
# bb<-openxlsx::read.xlsx("input/key genes.xlsx",colNames = F)
# bb<-bb$X1
# data1<-dat[bb,]

# # #合并免疫细胞样本矩阵与目的基因的样本矩阵
# immu1<-cbind(t(gsva_es1),t(data1[,]))
# cor<-data.frame()
# for (mm in (nrow(gsva_es1)+1):ncol(immu1)) {#目的基因所在列
#   cor1<-data.frame(0,0,0,0)
#   for (i in 1:nrow(gsva_es1)) {#免疫细胞所在列
#     c<-rcorr(immu1[,i],immu1[,mm],type = 'spearman')
#     cor1[i,1]<-c$r[2]
#     cor1[i,2]<-c$P[2]
#     cor1[i,3]<-colnames(immu1)[i]
#     cor1[i,4]<-colnames(immu1)[mm]
#   }
#   cor<-rbind(cor,cor1)
# }
# colnames(cor)<-c("correlation","Pvalue","immu_cell","gene")
# write.csv(cor, "output/6-immu_cor-cells-genes.csv")
# cor4<-cor
# cor4<-cor4[order(cor4$Pvalue,decreasing = T),]
# cor4<-na.omit(cor4)
# cor4 <- cor4 %>% dplyr::mutate(p.format=case_when(0.05 < Pvalue & Pvalue < 1 ~ "0.05 ~ 1",
#                                                  0.01 < Pvalue & Pvalue <= 0.05 ~ "0.01 ~ 0.05",
#                                                  0.001 < Pvalue & Pvalue <= 0.01 ~ "0.001 ~ 0.01",
#                                                  Pvalue <= 0.001 ~ "0 ~ 0.001"))
# y=factor(cor4$gene)
# x=factor(cor4$immu_cell)
# a<-factor(cor4$p.format,levels = c("0.05 ~ 1","0.01 ~ 0.05","0.001 ~ 0.01","0 ~ 0.001"))
# p<-ggplot(cor4,aes(x,y))+ geom_point(aes(size=a,color=correlation),shape=20)+
#   scale_colour_gradient(high="#B32424",low="#87CEFA")+
#   scale_size_discrete(range=c(1,3))+
#   # theme(plot.title = element_text(hjust = 0.5)) + ggtitle("Low")+
#   theme_classic()+labs(size="Pvalue",x="",y="")+
#   theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
#         axis.text = element_text(colour = "black",size=6),
#         legend.text = element_text(colour = "black",size=6),
#         legend.title = element_text(colour = "black",size=6),
#         legend.key.size = unit(0.2,"cm"),legend.spacing = unit(0.1, "cm"),legend.margin = margin(0,0,0,0),legend.box.spacing = unit(0, "cm"),
#         legend.background = element_blank(),plot.background = element_blank(),panel.background = element_blank(),
#         plot.margin = margin(6,1,0,0))+
#   guides(colour = guide_colourbar(order = 1),
#          size = guide_legend(order = 2))+
#   coord_flip()
# p
# ggsave(plot = p,file="output/3-immu_cor-cell-genes.pdf",width =7.5,height =10,units = "cm")

# 4 保存工作环境----
save.image("ssGSEA.RData.gz",compress = "gzip")
