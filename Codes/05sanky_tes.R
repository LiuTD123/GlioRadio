rm(list = ls())
foldpath <- paste0("D:/workdir/25_Z002-L007/05sanky")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

#相关R包载入：
library(tidyverse)
# devtools::install_github("davidsjoberg/ggsankey")
library(ggsankey)
library(ggplot2)
library(cols4all)
library(cowplot)
library(tibble)
library(GOplot)
library(clusterProfiler)
library(enrichplot)
options(stringsAsFactors = F)
library(TCGAbiolinks)
library(WGCNA)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(corrplot)
library(pheatmap)
library(dplyr)
library(ggalluvial)
library(ggplot2)
library(readxl)
library(tidyr)
library(networkD3)
library(tidyverse)

# # 有两个矩阵：genedata 和 imagedata
# # genedata: 行名为样本，列名为基因，值为表达量
# # imagedata: 行名为样本，列名为影像特征，值为特征值
# # =======================
# # imagedata
# # =======================
load("../00imagedata/data.RData")
imagedata <- dataall

# 筛选tcga影像数据
imagedata <- imagedata[grepl("^TCGA", imagedata$ID), ]

# =======================
# genedata
# =======================
load("D:/mydata/TCGA/GBM/gbm_all_diag.RData")
genedata <- rbind(gbmcount_diag,lggcount_diag)
# genedata <- data[[1]]

genedata <- genedata[(substr(genedata$ID,1,12) %in% imagedata$ID) &
                       as.numeric(substr(genedata$ID,14,15))<10,]
genedata$ID <- substr(genedata$ID,1,12)
genedata <- genedata[-which(duplicated(genedata$ID)),]

# -------------------
save(genedata,imagedata, file = "cor_data.RData")

# =======================================
load("cor_data.RData")

tcgaimage <- imagedata
copatients <- intersect(genedata$ID,tcgaimage$ID)
genedata <- genedata[genedata$ID %in% copatients,]
imagedata <- as.data.frame(tcgaimage[tcgaimage$ID %in% copatients,])

rownames(genedata) <- genedata$ID
rownames(imagedata) <- imagedata$ID
genedata <- genedata[,-c(1,2)]
imagedata <- imagedata[,-c(1,2)]

load("../04intergenes/inter.RData")
# idh <- readRDS("../03deg_IDH/tcga_filter_diff2.rds")
# # mgmt <- readRDS("../03deg_MGMTpMeth/tcga_filter_diff2.rds")
# hgglgg <- readRDS("../03deg_hgglgg/tcga_filter_diff2.rds")

# inter <- Reduce(intersect,list(
#   rownames(idh),
#   # rownames(mgmt),
#   rownames(hgglgg)
# ))

load("../01featureselect/final_df.RData")

genedata <- genedata[,inter]
colnames(imagedata) <- make.names(colnames(imagedata))
imagedata <- imagedata[,colnames(final_df)[c(3:30)]]

# ================================
method = "spearman"
cor_cut <- 0.3
p_cut <- 0.05

# 行为样本，列为特征
g1exp <- imagedata
g2exp <- genedata

for(method in c("pearson","spearman")){
  
  cor_coef <- cor(g2exp,g1exp,method = method)
  # %>% as.data.frame()
  cor_coef <- na.omit(cor_coef)
  cor_p <- corPvalueStudent(cor_coef,nrow(g2exp))
  
  cor_coef <- data.frame(cor_coef)
  
  df <- data.frame(lacgene = character(0), 
                   corgene = character(0), 
                   cor = numeric(0),
                   pvalue  = numeric(0)
  )
  
  for (i in 1:ncol(cor_coef)){
    for (n in 1:nrow(cor_coef)){
      inputgene <- colnames(cor_coef)[i]
      tesgene <- rownames(cor_coef)[n]
      
      cor <- cor_coef[n,i]
      pvalue <- cor_p[n,i]
      if (abs(cor) > cor_cut & pvalue < p_cut){
        inputdata <- data.frame(lacgene = inputgene,
                                corgene = tesgene,
                                cor = cor,
                                pvalue = pvalue)
        print(paste0(inputgene," ",tesgene," ",cor," ",pvalue))
        df <- rbind(df, inputdata)
      }
    }
  }
  
  write.csv(df, file = paste0(method,".csv"))
}

pgenes <- read.csv("pearson.csv")
sgenes <- read.csv("spearman.csv")

save(pgenes, sgenes, file = "cor_results.RData")
# ===================================
# GO Analysi
# ===================================
rm(list = ls())
load("cor_results.RData")

inputgenes <- unique(sgenes$corgene)
# inputgenes <- unique(pgenes$corgene)

GO <- enrichGO(gene = inputgenes,
               OrgDb  ="org.Hs.eg.db",
               keyType = "SYMBOL",
               pAdjustMethod = "BH",
               pvalueCutoff =0.05,
               minGSSize = 5,
               ont="all",
               readable =T)
save(GO,file = 'GO.Rdata')
write.table(GO,file = "GO.xls",sep = "\t",quote = F,row.names = F)

go_result<-read.table('GO.xls',header = T,sep = '\t',check.names = F)
# ==========================
# 桑基图
# ==========================
sgenes <- sgenes[,c(2,3)]
colnames(sgenes) <- c("ImageFeatures","geneID") 

go_result2 <- separate_rows(go_result, geneID, sep="/")

combdata <- merge(sgenes, go_result2, by = "geneID")

alluvial_data <- combdata[c("ImageFeatures","geneID","Description","Count")]
colnames(alluvial_data)[3] <- "GO"

# # 将 term 列按照 count 值从小到大排列，并且保证气泡图和桑基图的顺序一致
# term_levels <- alluvial_data %>%
#   arrange(ImageFeatures, geneID, desc(Count)) %>%
#   pull(GO) %>%
#   unique()
# alluvial_data$GO <- factor(alluvial_data$GO, levels = term_levels)

# 桑基图（Term列不显示标签）
# 计算每个 Group 的总 Count
group_order <- alluvial_data %>%
  group_by(geneID) %>%
  summarise(group_count = sum(Count, na.rm = TRUE)) %>%
  arrange(desc(group_count)) %>%
  pull(geneID)
# 设置 group 为有序因子
alluvial_data$geneID <- factor(alluvial_data$geneID, levels = group_order)
# 对 Term 列进行排序，设置 term 为有序因子
# term_order <- alluvial_data %>%
#   group_by(GO) %>%
#   summarise(total_count = sum(Count, na.rm = TRUE)) %>%
#   arrange(desc(total_count)) %>%
#   pull(GO)
term_order <- alluvial_data %>% 
  arrange(Count) %>% 
  pull(GO) %>% 
  unique()
alluvial_data$GO <- factor(alluvial_data$GO, levels = term_order)
# 重新获取 group 的有序标签
group_labels <- levels(alluvial_data$geneID)
term_labels <- levels(alluvial_data$GO)

# ====================
# mycol <- c4a('rainbow_wh_rd',25)
# p1 <- ggplot(
#   alluvial_data,
#   aes(axis1 = ImageFeatures, axis2 = geneID, axis3 = GO, y = 1)) +
#   geom_alluvium(aes(fill = geneID), width = 1/12, alpha = 0.8) +
#   geom_stratum(width = 1/12, fill = "grey", color = "black") +
#   scale_fill_manual(values = mycol) +
#   geom_text(stat = "stratum", aes(label = ifelse(
#     after_stat(stratum) %in% group_labels, after_stat(stratum),
#     ifelse(after_stat(stratum) %in% term_labels, after_stat(stratum), "")
#   )), size = 3) +
#   scale_x_discrete(
#     limits = c("ImageFeatures", "geneID", "GO"),
#     labels = c("ImageFeatures", "GeneID", "GO Term"), expand = c(.05, .05)) +
#   labs(title = NULL, y = NULL, x = NULL) +
#   theme_minimal(base_size = 12) +
#   theme(
#     axis.title.x = element_blank(),
#     axis.text.x = element_text(size = 10),
#     axis.text.y = element_blank(),
#     axis.ticks.y = element_blank(),
#     plot.margin = margin(5, 5, 5, 5), # 这里和 p2 保持一致
#     panel.grid = element_blank()
#   ) +
#   guides(fill = "none")
# 
# p1

go_result$GeneRatio_numeric <- sapply(strsplit(go_result$GeneRatio, "/"), 
                                      function(x) as.numeric(x[1]) / as.numeric(x[2]))

go_result2 <- go_result %>%
  mutate(ymax = cumsum(Count)) %>%
  mutate(ymin = ymax - Count) %>%
  mutate(label = (ymin + ymax)/2)

go_result3 <- separate_rows(go_result2, geneID, sep="/")

combdata <- merge(sgenes, go_result3, by = "geneID")

df <- combdata %>%
  make_long(ImageFeatures, geneID, Description)

# 获取功能分期的唯一顺序
description_order <- combdata %>% 
  arrange(Count) %>% 
  pull(Description) %>% 
  unique()

# 创建节点因子水平，确保顺序一致
node_levels <- c(description_order %>% rev(),
                 combdata$ImageFeatures %>% unique() %>% rev(),
                 combdata$geneID %>% unique() %>% rev())

df$node <- factor(df$node, levels = node_levels)

mytheme <- theme(axis.title = element_text(size = 13),
                 axis.text = element_text(size = 11),
                 axis.text.y = element_blank(),
                 axis.ticks.y = element_blank(),
                 legend.title = element_text(size = 13),
                 legend.text = element_text(size = 11))

mycol <- c4a('rainbow_wh_rd', length(unique(df$node)))

p1 <- ggplot(df, aes(x = x,
                     next_x = next_x,
                     node = node,
                     next_node = next_node,
                     fill = node,
                     label = node)) +
  geom_sankey(flow.alpha = 0.5,
              flow.fill = 'grey',
              flow.color = 'grey80',
              node.fill = mycol,
              smooth = 8,
              width = 0.08) +
  geom_sankey_text(size = 3.2,
                   color = "black")+
  theme_void() +
  theme(legend.position = 'none')

p1

# 气泡图（Term标签只在右侧）
# 先准备 term_levels，确保顺序和 y 轴一致
term_levels <- levels(alluvial_data$GO)
# 生成气泡图数据
# alluvial_data2 <- go_result %>%
#   select(Description, Group, Term, Count, FDR, FoldEnrichment, MainCategory)

p2 <- ggplot(go_result, aes(x = log2(FoldEnrichment), y = Description)) +
  # 虚线棒：从 x = min_x - offset 到 x = log2(FoldEnrichment)
  geom_segment(aes(
    x = min(log2(FoldEnrichment), na.rm = TRUE) - 0.5,
    xend = log2(FoldEnrichment),
    y = Description, yend = Description),
    linetype = "dashed", color = "grey50") +
  # 左侧标签
  geom_text(aes(
    x = min(log2(FoldEnrichment), na.rm = TRUE) - 0.2,
    label = Description
  ), hjust = 1, size = 3) +
  # 气泡
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_y_discrete(limits = rev(term_levels), position = "right") +
  scale_color_gradient(low = "#4659a7", high = "#de4f30") +
  labs(title = NULL, x = "log2(FoldEnrichment)", y = NULL, color = "-log10(p.adjust)") +
  theme_minimal() +
  theme(
    axis.text.y.left = element_blank(),
    axis.text.y.right = element_blank(), # 右侧不显示标签
    axis.title.y = element_blank(),
    plot.margin = margin(5, 5, 5, 0),
    panel.grid.major.y = element_blank()
  )

p2

combined_plot <- p1 + p2 + plot_layout(widths = c(3, 1.5), guides = "collect")

pdf("sankey_plot2.pdf",w = 12, h =9)
print(combined_plot)
dev.off()
