rm(list = ls())
foldpath <- "D:/workdir/25_Z002-L007//15expr"
if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)
library(pROC)
library(glmnet)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(tibble)
library(tidyr)
# -------------------------------------------训练集表达量验证
rm(list = ls())
load("../07cox/lasso_geneids.RData")
hub_gene <- lasso_geneids
load("../00exrdata/data_diag_hgglgg.RData")
data_train_hgg <- readRDS("D:/mydata/TCGA/GBM/GBM/tcga_count.rds")
data_train_lgg <- readRDS("D:/mydata/TCGA/GBM/LGG/tcga_count.rds")
data_train <- cbind(data_train_hgg,data_train_lgg)

data_train <- as.data.frame(t(data_train))
data_train$ID <- rownames(data_train)
group <- data[[1]][,c(1,2)]
data_train <- merge(group,data_train,by = "ID")

colnames(data_train)[2] <- "group"
rownames(data_train) <- data_train$ID
data_train <- as.data.frame(data_train[,c("group",hub_gene)])
data_train <- na.omit(data_train)

table(data_train$group)

aa <- gather(data = data_train,key = gene,value = exp,-c(,"group")) 

load("../03deg_hgglgg//tcga_DEG2_ALL.rds")
# -------------------做一个差异基因列表
# ------------------------------绘图
violin_dat1 <- read.table("../03degs/01.DEG_ALL.txt",sep = "\t",header = T)
violin_dat1$gene <- rownames(violin_dat1)
violin_dat1 <- violin_dat1[hub_gene,]

data <- violin_dat1 %>%
  mutate(text = case_when( #设置label，并加入判断，当P值符合特定条件就显示"\n"外加特定数量的*号
    pvalue <= 0.001 ~ "***", #P<0.001就显示回车加三个星号
    between(pvalue, 0.001, 0.01) ~ "**", #P为0.001-0.01 显示回车加两个*号
    between(pvalue, 0.01, 0.05) ~ "*",  #P为0.01-0.05 显示回车加一个星号
    T ~ "ns"))
data <- data[data$gene %in% hub_gene,]

# aa$group <- factor(aa$group, levels = c(1,0),
#                    labels = c("High","Low"))

aa$exp <- log10(aa$exp+1)
pdf("01.train_gene_hgglgg.pdf",w=6,h=4)
ggplot(aa, aes(x=gene, y=exp, fill = group)) +
  scale_fill_manual(values = c("LGG"="#4DBBD5FF","HGG"="#E64B35FF")) + #设置颜色
  # scale_fill_manual(values = c("Normal"="#4DBBD5FF","Tumor"="#E64B35FF")) + #设置颜色
  # ylim(0,5)+
  geom_boxplot()+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  annotate(geom = "text", x = data$gene, y = 5, size = 5,#(修改显著问题)
           label =as.character(data$text)) +
  xlab("") + 
  ylab("Expression") + 
  labs(title = "")+ 
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="black",angle = 70,vjust = 1, hjust = 1 ))#angle = 70表示横轴标题倾斜70度
dev.off()

# -------------------------------------------训练集表达量验证
rm(list = ls())
load("../07cox/lasso_geneids.RData")
hub_gene <- lasso_geneids
load("../00exrdata/data_IDHmutation.RData")
data_train <- read.table("D:/mydata/CGGA/bulkRNAseq/CGGA.mRNAseq_693.Read_Counts-genes.20220620.txt",header = T,sep="\t",row.names = 1)

data_train <- as.data.frame(t(data_train))
data_train$ID <- rownames(data_train)
group <- data[[3]][,c(1,2)]
data_train <- merge(group,data_train,by = "ID")

colnames(data_train)[2] <- "group"
rownames(data_train) <- data_train$ID
data_train <- as.data.frame(data_train[,c("group",hub_gene)])
data_train <- na.omit(data_train)

table(data_train$group)

aa <- gather(data = data_train,key = gene,value = exp,-c(,"group")) 

load("../03deg_hgglgg//tcga_DEG2_ALL.rds")
# -------------------做一个差异基因列表
# ------------------------------绘图
violin_dat1 <- read.table("../03degs/01.DEG_ALL.txt",sep = "\t",header = T)
violin_dat1$gene <- rownames(violin_dat1)
violin_dat1 <- violin_dat1[hub_gene,]

data <- violin_dat1 %>%
  mutate(text = case_when( #设置label，并加入判断，当P值符合特定条件就显示"\n"外加特定数量的*号
    pvalue <= 0.001 ~ "***", #P<0.001就显示回车加三个星号
    between(pvalue, 0.001, 0.01) ~ "**", #P为0.001-0.01 显示回车加两个*号
    between(pvalue, 0.01, 0.05) ~ "*",  #P为0.01-0.05 显示回车加一个星号
    T ~ "ns"))
data <- data[data$gene %in% hub_gene,]

# aa$group <- factor(aa$group, levels = c(1,0),
#                    labels = c("High","Low"))

aa$exp <- log10(aa$exp+1)
pdf("01.train_gene_IDH.pdf",w=6,h=4)
ggplot(aa, aes(x=gene, y=exp, fill = group)) +
  scale_fill_manual(values = c("Wildtype"="#4DBBD5FF","Mutant"="#E64B35FF")) + #设置颜色
  # scale_fill_manual(values = c("Normal"="#4DBBD5FF","Tumor"="#E64B35FF")) + #设置颜色
  # ylim(0,5)+
  geom_boxplot()+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  annotate(geom = "text", x = data$gene, y = 5, size = 5,#(修改显著问题)
           label =as.character(data$text)) +
  xlab("") + 
  ylab("Expression") + 
  labs(title = "")+ 
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="black",angle = 70,vjust = 1, hjust = 1 ))#angle = 70表示横轴标题倾斜70度
dev.off()

# -------------------------------------------训练集表达量验证
rm(list = ls())
load("../07cox/lasso_geneids.RData")
hub_gene <- lasso_geneids
load("../00exrdata/data_MGMTpMeth.RData")

data_train <- data[[3]]
# data_train <- tcga_fpkm

# data_train <- as.data.frame(t(data_train))
# data_train$sample <- rownames(data_train)
# data_train <- merge(samples_group,data_train,by = "sample")

colnames(data_train)[2] <- "group"
rownames(data_train) <- data_train$ID
data_train <- as.data.frame(data_train[,c("group",hub_gene)])
data_train <- na.omit(data_train)

table(data_train$group)

aa <- gather(data = data_train,key = gene,value = exp,-c(,"group")) 

degs <- readRDS("../03deg_MGMTpMeth///tcga_DEG2_ALL.rds")
# -------------------做一个差异基因列表
# ------------------------------绘图
violin_dat1 <- read.table("../03deg_MGMTpMeth/01.DEG_ALL.txt",sep = "\t",header = T)
violin_dat1$gene <- rownames(violin_dat1)
violin_dat1 <- violin_dat1[hub_gene,]

data <- violin_dat1 %>%
  mutate(text = case_when( #设置label，并加入判断，当P值符合特定条件就显示"\n"外加特定数量的*号
    pvalue <= 0.001 ~ "***", #P<0.001就显示回车加三个星号
    between(pvalue, 0.001, 0.01) ~ "**", #P为0.001-0.01 显示回车加两个*号
    between(pvalue, 0.01, 0.05) ~ "*",  #P为0.01-0.05 显示回车加一个星号
    T ~ "ns"))
data <- data[data$gene %in% hub_gene,]

# aa$group <- factor(aa$group, levels = c(1,0),
#                    labels = c("High","Low"))

pdf("01.train_gene_IDH.pdf",w=6,h=4)
ggplot(aa, aes(x=gene, y=exp, fill = group)) +
  scale_fill_manual(values = c("un-methylated"="#4DBBD5FF","methylated"="#E64B35FF")) + #设置颜色
  # scale_fill_manual(values = c("Normal"="#4DBBD5FF","Tumor"="#E64B35FF")) + #设置颜色
  # ylim(0,5)+
  geom_boxplot()+
  # stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  annotate(geom = "text", x = data$gene, y = 5, size = 5,#(修改显著问题)
           label =as.character(data$text)) +
  xlab("") + 
  ylab("Expression") + 
  labs(title = "")+ 
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="black",angle = 70,vjust = 1, hjust = 1 ))#angle = 70表示横轴标题倾斜70度
dev.off()
