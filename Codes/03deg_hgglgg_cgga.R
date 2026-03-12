rm(list = ls())

foldpath <- paste0("D:/workdir/25_Z002-L007//03deg_hgglgg_cgga")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

mycol=rep(c("#029149","#6E568C","#E0367A","#D8D155","#223D6C","#D20A13","#431A3D","#91612D","#FFD121","#088247","#11AA4D","#58CDD9","#7A142C","#5D90BA","#64495D","#7CC767"),15)

library(DESeq2)
library(tibble)
library(limma)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(stringr)
library(pheatmap)
library(ComplexHeatmap)

deg_cutoff = 1
exprdata <- read.table("D:/mydata/CGGA/bulkRNAseq/CGGA.mRNAseq_693.Read_Counts-genes.20220620.txt",row.names = 1,header = T)
load("../00exrdata/data_diag_hgglgg.RData")
group <- data[[4]][,c(1,2)]
colnames(group)[2] <- "group"
group$group <- as.factor(group$group)
group <- na.omit(group)
exprdata <- exprdata[colnames(data[[3]]),group$ID]
exprdata <- na.omit(exprdata)

if(T){
  dds <- DESeqDataSetFromMatrix(countData = exprdata, colData = group, design = ~ group)
  dds <- DESeq(dds)
  
  resultsNames(dds)
  # res <- results(dds,contrast = c("T_stage","High","Low")) 
  res <- results(dds)
  
  DE_RNA <- res %>% as.data.frame()
  logfc <- tem1 <- deg_cutoff
  # logfc <- tem1 <- 1
  # pSig <- "p.adj"
  pSig <- "pvalue"
  str(DE_RNA)
  
  if(pSig == "pvalue"){
    DE_RNA[which(DE_RNA$log2FoldChange > logfc & DE_RNA$pvalue < 0.05),'sig'] <- 'up'
    DE_RNA[which(DE_RNA$log2FoldChange < - logfc & DE_RNA$pvalue < 0.05),'sig'] <- 'down'
    if(logfc > 0){
      DE_RNA[which(DE_RNA$pvalue >= 0.05 & abs(DE_RNA$log2FoldChange) < logfc) ,'sig'] <- 'none'
    }else{
      DE_RNA[which(DE_RNA$pvalue >= 0.05 ) ,'sig'] <- 'none'
    }
    result_up <- subset(DE_RNA, sig == 'up')
    result_down <- subset(DE_RNA, sig == 'down')
    select_DERNA <- subset(DE_RNA,sig %in% c('up','down'))
  }else{
    DE_RNA[which(DE_RNA$log2FoldChange > logfc & DE_RNA$padj < 0.05),'sig'] <- 'up'
    DE_RNA[which(DE_RNA$log2FoldChange < - logfc & DE_RNA$padj < 0.05),'sig'] <- 'down'
    if(logfc > 0){
      DE_RNA[which(DE_RNA$padj >= 0.05 & abs(DE_RNA$log2FoldChange) < logfc) ,'sig'] <- 'none'
    }else{
      DE_RNA[which(DE_RNA$padj >= 0.05 ) ,'sig'] <- 'none'
    }
    result_up <- subset(DE_RNA, sig == 'up')
    result_down <- subset(DE_RNA, sig == 'down')
    select_DERNA <- subset(DE_RNA,sig %in% c('up','down'))
  }
  
  dim(select_DERNA) 
  
  paste0("共",dim(select_DERNA)[[1]],"个，其中上调",dim(result_up)[[1]],"个，下调",dim(result_down)[[1]],"个")
  # "共1697个，其中上调639个，下调1058个"
  write.table(select_DERNA, file = "02.DEG.txt",sep="\t",quote=F,col.names=T)
  write.table(result_down,file="03.DEG_down.txt",sep="\t",quote=F,col.names=T)
  write.table(result_up, file="04.DEG_up.txt",sep="\t",quote=F,col.names=T)
  ##所有基因信息
  write.table(res, file="01.DEG_ALL.txt",sep="\t",quote=F,col.names=T)
  #差异基因名
  saveRDS(res,"tcga_DEG2_ALL.rds")
  saveRDS(select_DERNA,"tcga_filter_diff2.rds")
  # save(select_DERNA, file = "TCGA_lgghgg.RData")
  saveRDS(result_down,"TCGA_deg2_dow.rds")
  saveRDS(result_up,"TCGA_deg2_up.rds")
}
# volcanoplot ----
if(T){
  tem1 = deg_cutoff
  
  result_up <- readRDS("TCGA_deg2_up.rds") %>% as.data.frame()
  result_down <- readRDS("TCGA_deg2_dow.rds") %>% as.data.frame()
  deg_all <- readRDS("tcga_DEG2_ALL.rds") %>% as.data.frame() %>% na.omit(.)
  
  tem_up <- result_up[order(result_up$log2FoldChange,decreasing = T),]
  tem_down <- result_down[order(result_down$log2FoldChange,decreasing = T),]
  
  # 标注top10变异基因
  data_repel <- rbind(head(tem_up,5),tail(tem_down,5))
  
  data_repel$sig <- ifelse(str_detect(data_repel$log2FoldChange,"-") == TRUE,"down","up")
  data_repel <- data_repel[,-1]
  colnames(data_repel)[1] <- "logFC"
  result <- deg_all[,-1]
  colnames(result)[1] = "logFC"
  # logFC=log2(result$logFC)   #数据预处理
  cut_off_pvalue = 0.05  
  cut_off_logFC = tem1    
  result$change = ifelse(result$pvalue < cut_off_pvalue & abs(result$logFC) >= cut_off_logFC, 
                         ifelse(result$logFC> cut_off_logFC ,'up','down'),
                         'stable')
  p1 <- ggplot(
    result, aes(x = logFC, y = -log10(pvalue), colour=change)) +
    geom_point(alpha=0.6, size=2) +
    # "#223D6C","#D20A13"
    scale_color_manual(values=c("#58CDD9", "gray","#D20A13"))+
    geom_vline(xintercept=c(-tem1,tem1),lty=4,col="#828282",lwd=0.8) +
    geom_hline(yintercept = -log10(cut_off_pvalue),lty=4,col="#828282",lwd=0.8) +
    labs(x="log2FC",
         y="-log10 (pvalue)")+
    theme_bw()+
    # scale_x_continuous(limits = c(-15,18))+
    # scale_y_continuous(limits = c(0,250))+
    theme(legend.justification = c(1,1),
          legend.position.inside = c(1 ,1),
          legend.background = element_rect(fill = "white", color = "black", size = 0.2),
          panel.grid = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(face="bold",color="black",family = "Times",size=12),
          plot.title = element_text(hjust = 0.5, face = "bold",color = "black",family = "Times",size = 18),
          axis.text.x = element_text(face = "bold",color = "black",size = 12),
          axis.text.y = element_text(face = "bold",color = "black",size = 12),
          axis.title.x = element_text(face = "bold",color = "black",family = "Times",size = 18),
          axis.title.y = element_text(face = "bold",color = "black",family = "Times",size = 18),
          plot.subtitle = element_text(hjust = 0.5,family = "Times", size = 12, face = "italic", colour = "black")
    )+ 
    geom_label_repel(
      data = data_repel[which(data_repel$sig=="up"),],
      aes(label = rownames((data_repel[which(data_repel$sig=="up"),]))),
      fontface = "italic",
      force = 1,  # 设置标签重叠时的排斥力
      size = 5, #size
      color = "black",
      family = "Times",
      segment.color = "grey",
      segment.size =1,
      segment.alpha = 0.5,
      show.legend = F,
      direction = "y",    # 按y轴调整标签位置方向，若想水平对齐则为x
      # hjust = 1,   # 对齐标签：0右对齐，1左对齐，0.5居中
      # xlim = c(5, 13),
      # ylim = c(5,90)
      max.overlaps = getOption("ggrepel.max.overlaps", default = 10)               # 设置排斥重叠过多标签的阈值为无穷大，保持始终显示所有标签
    ) +
    geom_label_repel(
      data = data_repel[which(data_repel$sig=="down"),],
      aes(label = rownames((data_repel[which(data_repel$sig=="down"),]))),
      fontface = "italic",
      size = 5,
      color = "black",
      family = "Times",
      segment.color = "grey",
      segment.size = 1,
      segment.alpha = 0.5,
      show.legend = F,
      direction = "y",
      # hjust = 1,
      force = 1,   # 设置标签重叠时的排斥力
      # xlim = c(-5,-10),
      # ylim = c(5,90)
      max.overlaps = getOption("ggrepel.max.overlaps", default = 10)                # 设置排斥重叠过多标签的阈值为无穷大，保持始终显示所有标签
    ) 
  ggsave(filename = "03.DEGs_volcano.pdf", width = 6, height = 6,p1)
}
