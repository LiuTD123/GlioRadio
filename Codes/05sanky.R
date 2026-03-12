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

# 修改气泡图：让气泡与功能分期一一对应
# 为每个功能分期创建对应的y坐标位置
description_positions <- data.frame(
  Description = description_order,
  y_position = seq_along(description_order)  # 均匀分布的位置
)

# 合并位置信息到气泡图数据
bubble_data <- go_result2 %>%
  inner_join(description_positions, by = "Description")

# 重新绘制气泡图，使用固定的y坐标位置
p3 <- ggplot() +
  geom_point(data = bubble_data,
             aes(x = -log10(pvalue),
                 y = y_position,  # 使用固定的y位置
                 size = Count,
                 color = zScore)) +
  scale_size_continuous(range = c(1, 8)) +
  scale_colour_distiller(palette = "Reds", direction = 1) +
  scale_y_continuous(breaks = description_positions$y_position,
                     # labels = description_positions$Description,
                     # labels = "",
                     limits = c(0, max(description_positions$y_position))) +
  labs(x = "-log10(Pvalue)",
       y = "") +
  theme_bw() +
  mytheme 
# theme(axis.text.y = element_text(size = 8))  # 显示y轴标签以便对齐
p3
mycol <- c4a('rainbow_wh_rd',63)

# 绘图：
p4 <- ggplot(df, aes(x = x,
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

# 调整页边距，为气泡图留出空间
p5 <- p4 + theme(plot.margin = unit(c(0, 8, 0, 0), units = "cm"))

# 拼图：确保气泡和功能分期在水平线上对齐
pdf("sankey_plot2.pdf",w = 12, h =9)
ggdraw() + draw_plot(p5) + 
  draw_plot(p3, 
            scale = 0.5, 
            x = 0.62, 
            y=-0.52,
            width=0.52, 
            height=2
  )
dev.off()


# 可选：创建一个对齐检查图
# 创建桑基图的功能分期节点位置参考
sankey_nodes <- ggplot_build(p4)$data[[1]] %>%  # 获取节点数据
  filter(x == 3) %>%  # 功能分期节点在x=3的位置
  arrange(y)  # 按y坐标排序

print("桑基图中功能分期的y坐标位置：")
print(sankey_nodes[, c("y", "label")])

print("气泡图中功能分期的y坐标位置：")
print(bubble_data[, c("Description", "y_position")])

