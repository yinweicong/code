library(dplyr)

GSEA_output <- read.csv("output/GSEA_MSigDb_result.csv",header = T)
#GSEA_output <- openxlsx::read.xlsx("GSEA_output.xlsx", sheet = 1)

colnames(GSEA_output)
data1 <- GSEA_output %>% 
  dplyr::filter(p.adjust<0.05 & qvalue < 0.25)
data2 <- data1 %>% 
  dplyr::filter(stringr::str_detect(Description, 'MITOPHAGY|JAK|TP53|JNK|PI3K|
                                    NF|WNT|HEDGEHOG|NOTCH|TGF|IL|INTERLEUKIN|INFLAMM|
                                    NECROPTOSIS|AUTOPH|PYROPTOSIS|FERROPTOSIS|IRON|M6A|M5C|
                                    M1A|HYPOXIA|ENDOPLAS|OXIDATIVE|GLYCOLYSIS|FATTY|HISTONE|PHOSPHORYLATION|
                                    APOPTOSIS|AGEING|SENESCENCE|EPITHELIAL|EMT|EXOSOME|METABO|CIRCADIAN'))
write.csv(data2,"input/GSEA_明星通路.csv")
write.csv(data1,"input/GSEA_padj_0.05_q_0.25.csv")



library(dplyr)
library(stringr)

# 1. 定义骨质疏松相关关键词（覆盖直接关联和核心机制）
osteo_keywords <- c(
  # 直接关联关键词（骨/骨质疏松相关）
  "OSTEO", "Osteo", "osteo",  # 如Osteoporosis, Osteoblast, Osteoclast
  "BONE", "Bone", "bone",      # 如Bone formation, Bone resorption
  # 核心机制关键词（成骨/破骨调控）
  "RUNX2", "OSTERIX", "BMP",  # 成骨细胞分化关键因子（BMP=骨形态发生蛋白）
  "RANKL", "RANK", "OPG",     # 破骨细胞激活通路（RANKL-RANK-OPG轴）
  "ESTROGEN", "Estrogen",     # 雌激素（调控骨代谢核心激素）
  "PTH", "PARATHYROID",       # 甲状旁腺激素（调节钙磷与骨吸收）
  "VITAMIN D", "Vitamin D",   # 维生素D（钙吸收与骨矿化）
  "IL-6", "TNF", "INFLAMM",   # 炎症因子（促进破骨，加剧骨丢失）
  "BMSC", "MESENCHYMAL",      # 骨髓间充质干细胞（成骨细胞前体）
  "OXIDIZED", "OXIDATIVE"     # 氧化应激（抑制成骨，促进破骨）
)

# 2. 筛选含上述关键词的条目
data_osteo <- data1 %>%
  filter(
    str_detect(
      string = Description,
      pattern = str_c(osteo_keywords, collapse = "|")
    )
  )

# 3. 输出结果并标注核心关联机制
if (nrow(data_osteo) > 0) {
  cat("筛选到", nrow(data_osteo), "个与骨质疏松相关的条目：\n")
  # 为每个条目标注关联机制（便于后续分析）
  data_osteo_annotated <- data_osteo %>%
    mutate(
      Osteo_Association = case_when(
        str_detect(Description, "OXIDIZED|OXIDATIVE") ~ "氧化应激调控骨代谢",
        str_detect(Description, "IL-6|TNF|INFLAMM") ~ "炎症介导骨丢失",
        str_detect(Description, "BMP|MESENCHYMAL") ~ "成骨细胞分化/干细胞功能",
        str_detect(Description, "ESTROGEN|PTH|VITAMIN D") ~ "激素/代谢调控",
        TRUE ~ "骨相关功能（需进一步验证）"
      )
    )
  print(data_osteo_annotated[, c("Description", "Osteo_Association")])
} else {
  cat("未筛选到直接含关键词的条目，以下是基于机制关联的潜在条目（需手动确认）：\n")
  # 若无直接关键词，输出与“氧化应激、炎症、成骨前体”相关的潜在条目
  data_potential_osteo <- data1 %>%
    filter(
      str_detect(Description, "OXIDATIVE|INFLAMM|MESENCHYMAL|APOPTOSIS|SENESCENCE")
    )
  print(data_potential_osteo$Description)
}

