rm(list = ls())

foldpath <- paste0("D:/workdir/25_Z002-L007//03deg_hgglgg_protein")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)
library(tibble)
library(limma)
library(dplyr)
library(edgeR)
library(base)
library(ggplot2)
library(ggthemes)
library(RColorBrewer)
library(Ipaper)
library(scales)
library(ggrepel)
# library(devtools)
# install_github("jokergoo/ComplexHeatmap")
library(ComplexHeatmap)

lggprodata <- read.table("D:/mydata/TCGA/GBM/LGG//TCGA-LGG.protein.tsv.gz",sep = "\t",check.names = F,header = T,row.names = 1)
hggprodata <- read.table("D:/mydata/TCGA/GBM/GBM/TCGA-GBM.protein.tsv.gz",sep = "\t",check.names = F,header = T,row.names = 1)

hggprodata <- as.data.frame(t(hggprodata))
lggprodata <- as.data.frame(t(lggprodata))
hggprodata$group <- "HGG"
lggprodata$group <- "LGG"
hggprodata$ID <- rownames(hggprodata)
lggprodata$ID <- rownames(lggprodata)

prodata <- rbind(hggprodata,lggprodata)
prodata <- prodata[,c(489,488,1:487)]

# =================
difflist <- list()
logFoldChange=0.5 # 取0.5的差异基因

comexp_ComBat <- prodata

comgroup <- comexp_ComBat[,c(1,2)]
rownames(comgroup) <- comgroup$ID
rownames(comexp_ComBat) <- comexp_ComBat$ID
comexp_ComBat <- as.data.frame(t(comexp_ComBat[,-c(1,2)]))  

dimnames=list(rownames(comexp_ComBat),colnames(comexp_ComBat))
rt=matrix(as.numeric(as.matrix(comexp_ComBat)),nrow=nrow(comexp_ComBat),dimnames=dimnames)

#differential
modType=comgroup$group
design <- model.matrix(~0+factor(modType))
colnames(design) <- c("HGG","LGG")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HGG-LGG,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2, 0.1)

# 开始差异化分析
allDiff=topTable(fit2,adjust='holm', sort.by="B", number=2500000)
# logFoldChange=1   # 取1的差异基因，取不到交集
allDiff$change=as.factor(
  ifelse(allDiff$P.Value<0.05&abs(allDiff$logFC)>logFoldChange,
         ifelse(allDiff$logFC>logFoldChange,'UP','DOWN'),'NOT'))

difflist <- table(allDiff$change)

write.table(allDiff,file=paste0("LimmaTab.txt"),sep="\t",quote=F,row.names=T,col.names=T)

diffSig <- allDiff[with(allDiff, (abs(logFC)>logFoldChange & P.Value < 0.05 )), ]

print(paste0("共",dim(allDiff)[[1]],"个，其中上调",dim(diffSig[diffSig$change == "UP",])[[1]],"个，下调",dim(diffSig[diffSig$change == "DOWN",])[[1]],"个"))

write.table(diffSig,file=paste0("diff.xls"),sep="\t",quote=F,row.names=T)

save(allDiff,diffSig,file=paste0("DEGs.RData"))

# ============================
genediff <- rownames(tcga_filter_diff2)

allDiff$name <-data.frame(sapply(rownames(allDiff),function(x)unlist(strsplit(x,"_"))[1]),stringsAsFactors=F)[,1]
protdiff <- allDiff$name

codiff <- intersect(genediff,protdiff)
# ---------差异基因整理-----
datasets <- names(data)

difflist <- list()

for (i in 1:length(datasets)){
  load(paste0(datasets[i],"DEGs.RData"))
  difflist[[i]] <- diffSig
  names(difflist)[i] <- datasets[i]
}

# ---------venn------
library(VennDiagram)
library(ggvenn)
library(readr)
library(tidyverse)

scdegs <- read.csv("../00scdata/04keygenescore/scDEG.csv")
scdegs <- scdegs[!scdegs$change == "no_signif",]$X

inter <- Reduce(intersect,list(
  rownames(difflist[[1]]),
  # rownames(difflist[[2]]),
  # rownames(difflist[[3]]),
  # rownames(difflist[[4]]),
  # rownames(difflist[[5]]),
  # rownames(difflist[[6]]),
  scdegs
)
)

# write.csv(inter,paste0(names(difflist)[2],"_",names(difflist)[3],"_scdegs.csv"),row.names = T)
write.csv(inter, "Traindata_scdegs.csv")
save(inter, file = "candigenes.RData")

vennlist <- list("Traindata"=rownames(difflist[[1]]),"scDEGs" = scdegs)

pdf('04.venn_degs.pdf',w=4,h=3)
ggvenn(vennlist,
       c("Traindata","scDEGs"),
       fill_color = c("#FFA07A","#ADD8E6"),
       show_percentage = T,
       fill_alpha=0.5,
       stroke_alpha=1,
       stroke_size=0.4,
       text_size=5,
       stroke_color=NA,
       stroke_linetype="solid",
       set_name_color=c("#FFA07A","#ADD8E6"),
       set_name_size=6,
       text_color="black")
dev.off()

# ---------volcano---------
difflist <- list()
diffsiglist <- list()

for (i in 1:length(datasets)){
  load(paste0(datasets[i],"DEGs.RData"))
  difflist[[i]] <- allDiff
  diffsiglist[[i]] <- diffSig
  names(difflist)[i] <- datasets[i]
}

for (i in 1:length(datasets)){
  allDiff <- difflist[[i]]
  dataset <- names(difflist)[i]
  dat_rep <- allDiff[rownames(allDiff)%in%
                       rownames(rbind(head(diffsiglist[[i]][order(diffsiglist[[i]]$logFC,decreasing = T),],10),
                                      head(diffsiglist[[i]][order(diffsiglist[[i]]$logFC,decreasing = F),],10))),]
  
  volcano_plot <- ggplot(data = allDiff, 
                         aes(x = logFC,
                             y = -log10(P.Value), 
                             color =change)) +
    scale_color_manual(values = c("#2775AB", "darkgray","#EB4B17")) +
    # scale_x_continuous(breaks = c(-6,-4,-2,-0.5,0,0.5,2,4,6)) +
    # scale_x_continuous(breaks = c(-1,-0.75,-0.25,0,0.25,0.5,0.75,1,1.25)) +
    # scale_y_continuous(trans = "log1p",
    #                    breaks = c(0,1,5,10,20,50, 100,200)) +
    geom_point(size = 1.2, alpha = 0.4, na.rm=T) +
    theme_bw(base_size = 12, base_family = "Times") +
    geom_vline(xintercept = c(-logFoldChange,logFoldChange),
               lty = 4,
               col = "darkgray",
               lwd = 0.6)+
    geom_hline(yintercept = -log10(0.05),
               lty = 4,
               col = "darkgray",
               lwd = 0.6)+
    theme(legend.position = "right",
          panel.grid = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(face="bold",
                                     color="black",
                                     family = "Times",
                                     size=13),
          plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(face = "bold",
                                     color = "black",
                                     size = 15),
          axis.text.y = element_text(face = "bold",
                                     color = "black",
                                     size = 15),
          axis.title.x = element_text(face = "bold",
                                      color = "black",
                                      size = 15),
          axis.title.y = element_text(face = "bold",
                                      color = "black",
                                      size = 15)) +
    geom_label_repel(
      data = dat_rep,
      aes(label = rownames(dat_rep)),
      max.overlaps = 20,
      size = 4,
      box.padding = unit(0.5, "lines"),
      min.segment.length = 0,
      point.padding = unit(0.8, "lines"), segment.color = "black", show.legend = FALSE )+
    labs(x = "log2 (Fold Change)",
         y = "-log10 (pvalue)")
  ggsave(paste0(dataset,'.volcano.pdf'), volcano_plot,width = 7, height = 6)
}


# -----heatmap------
rm(list = ls())

load("../00data/PD-data.RData")
datasets <- c("GSE10334",
              "GSE16134",
              "GSE23586",
              "GSE27993",
              "GSE173078")
difflist <- list()
diffsiglist <- list()

for (i in 1:5){
  load(paste0(datasets[i],"DEGs.RData"))
  difflist[[i]] <- allDiff
  diffsiglist[[i]] <- diffSig
  names(difflist)[i] <- datasets[i]
}

i = 1
rt <- data[[i]]
rownames(rt) <- rt$ID
x <- as.data.frame(t(rt[,rownames(diffsiglist[[i]])]))

heat<-rt[,colnames(rt)%in%
           rownames(rbind(head(diffsiglist[[i]][order(diffSig$logFC,decreasing = T),],300),
                          head(diffSig[order(diffSig$logFC,decreasing = F),],300)))]

x <- t(heat) #log2(heat+1)

comgroup <- data[[i]][,c(1,2)]
rownames(comgroup) <- comgroup$ID

a<-comgroup[order(comgroup$group),]
x<-x[,a$ID]

mat <- t(scale(t(x)))#归一化
df1 <- as.data.frame(mat)
mat[mat < (-1)] <- (-1)
mat[mat > 1] <- 1

pdf(paste0(names(data)[i],'03.heatmap.pdf'),  w=6,h=6,family='Times')
densityHeatmap(mat ,title = "Distribution as heatmap", ylab = " ",height = unit(6, "cm")) %v%
  HeatmapAnnotation(Group = a$group, col = list(Group = c("SLE" = "#B72230", "Control" = "#104680"))) %v%
  Heatmap(mat, 
          row_names_gp = gpar(fontsize = 9),
          show_column_names = F,
          show_row_names = F,
          ###show_colnames = FALSE,
          name = "expression", 
          ###cluster_cols = F,
          cluster_rows = T,
          height = unit(6, "cm"),
          #cluster_columns = FALSE,
          ###cluster_rows = FALSE,
          col = colorRampPalette(c("#104680", "white","#B72230"))(100))
dev.off()
