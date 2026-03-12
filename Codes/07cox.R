options(timeout = Inf)
rm(list = ls())
foldpath <- paste0("D:/workdir/25_Z002-L007//07cox")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

library(ggthemes)
library(survivalROC)
library(survminer)
library(grid)
library(ggvenn)
library(pROC)
library(xgboost)
library(randomForest)
library(caret)
library(DALEX)
library(stats)
library(e1071)
library(glmnet)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(ggsci)
library(scales)
library(survminer)
library(glmnet)
library(readxl)
library(readr)
library(tidyverse)
library(plyr)
library(glmnet)
library(survminer)
library(gridExtra)
library(patchwork)
library(forestplot)
library(survival)
library(dplyr)
library(plyr)
library(tibble)
library(tidyr)

load("../00exrdata/data_surv_os.RData")
load("../06featureselect_gene/final_df.RData")
hub_gene <- colnames(final_df)[c(3:22)]

rs <- data[-c(6,7,8)]
cogenes <- lapply(rs,colnames)
cogenes <- Reduce(intersect,cogenes)
cogenes <- intersect(cogenes,hub_gene)
# unicox ------------------------------------------------------------------

diff_expr_clinical <- data[[1]]
diff_expr_clinical <- diff_expr_clinical[,c("OS", "OS.time",cogenes)]

colnames_sum <- colnames(diff_expr_clinical)
covariates <- colnames_sum[-which(colnames_sum %in% c("OS", "OS.time"))]

univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste("Surv(OS.time, OS)~", x)))
univ_models <- lapply(univ_formulas,
                      function(x) coxph(x, data = diff_expr_clinical))

univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         #获取p值
                         p.value<-signif(x$wald["pvalue"], digits=3)
                         #获取HR
                         HR <-signif(x$coef[2], digits=3);
                         #获取95%置信区间
                         HR.confint.lower <- signif(x$conf.int[,"lower .95"],3)
                         HR.confint.upper <- signif(x$conf.int[,"upper .95"],3)
                         HR <- paste0(HR, " (", 
                                      HR.confint.lower, "-", 
                                      HR.confint.upper, ")")
                         res<-c(p.value,HR)
                         names(res)<-c("p.value","HR (95% CI for HR)")
                         return(res)
                       })

res <- as.data.frame(t(as.data.frame(univ_results, check.names = FALSE)))
write.table(res, file = "03.uni_cox_OS_res.txt", sep = "\t", quote = F, row.names = T)

# 选择单因素P值 0.05
res_results<- na.omit(res[which(as.numeric(res$p.value) < 0.05),])
write.table(res_results, file = "04.uni_cox_OS_sig0.05.txt", sep = "\t", quote = F, row.names = T)
dim(res_results)
# [1] 18 2

res_results_all <- res_results
# res_results1 <- res_results_all[! rownames(res_results_all)%in%c("CHST8","HS6ST3","EXTL1"),]
# res_results2 <- res_results_all[c("CHST8","HS6ST3","EXTL1"),]
# 单因素cox森林图----
res_results<- res_results_all[order(res_results_all$p.value),]
# res_results <- res_results[-5,]
# res_results <- res_results[-3,]
# res_results <- res_results[-9,]
res_results_plot <- res_results
unix_res <- tidyr::separate(res_results_plot, "HR (95% CI for HR)", into = c("HR", "HR.95L", "HR.95H"), sep = " ") %>% 
  tidyr::separate("HR.95L", into = c("HR.95L", "HR.95H"), sep = "\\-") %>% 
  tibble::rownames_to_column(var="GeneName")
unix_res$HR.95L <- gsub("\\(", "", unix_res$HR.95L)
unix_res$HR.95H <- gsub("\\)", "", unix_res$HR.95H)
unix_res[, 2:ncol(unix_res)] <- as.data.frame(apply(unix_res[, 2:ncol(unix_res)], 2, as.numeric))
unix_res <- unix_res[order(unix_res$p.value),]

hz <- paste(round(unix_res$HR,4),
            "(",round(unix_res$HR.95L,3),
            "-",round(unix_res$HR.95H,3),")",sep = "")
tabletext <- cbind(c(NA,"GeneName", unix_res$GeneName),
                   c(NA,"P value", ifelse(unix_res$p.value<0.001,
                                          "< 0.001",
                                          round(unix_res$p.value,4))),
                   c(NA,"Hazard Ratio(95% CI)",hz))
nrow(tabletext) + 1
# 12

pdf(file = "13.univariate_cox_forest.pdf", height = 14, width = 10, onefile = F)
forestplot(labeltext=tabletext, 
           graph.pos=4,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE, rep(FALSE, 54)),
           col=fpColors(box="red", lines="royalblue", zero = "gray50"),
           mean=c(NA,NA,unix_res$HR),
           lower=c(NA,NA,unix_res$HR.95L), #95%置信区间下限
           upper=c(NA,NA,unix_res$HR.95H), #95%置信区间上限
           boxsize=0.2,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0, 1, 2,4), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(1,"cm"), #固定行高
           graphwidth = unit(.5,"npc"), #图在表中的宽度比例
           cex=1.2, fn.ci_norm = fpDrawCircleCI, #误差条显示方式
           hrzl_lines = list("3" = gpar(col = "black", lty = 1, lwd = 2)),
           # hrzl_lines=list("2" = gpar(lwd=2, col="black"),
           #                 "3" = gpar(lwd=2, col="black"), #第三行顶部加黑线，引号内数字标记行位置
           #                 "59" = gpar(lwd=2, col="black")),#最后一行底部加黑线,"16"中数字为nrow(tabletext)+1
           # mar=unit(rep(0.01, times = 4), "cm"),#图形页边距
           #fpTxtGp函数中的cex参数设置各个组件的大小
           txt_gp=fpTxtGp(label=gpar(cex=1, fontface = "bold", fontfamily="Times"),
                          summary = gpar(cex=1.2, fontfamily = "Times"),
                          ticks=gpar(cex=0.8, fontface = "bold", fontfamily="Times"),
                          xlab=gpar(cex = 1.2, fontface = "bold", fontfamily="Times"),
                          title=gpar(cex = 1.25, fontface = "bold", fontfamily="Times")),
           xlab="Hazard Ratio",
           cex.lab=2,
           grid = T) # 垂直于x轴的网格线，对应每个刻度

dev.off()

save.image("unicox.Rdata")
# -------------------------multivariate------------------------------------------------
unisig <- unix_res$GeneName 
cox_data <- as.formula(paste0('Surv(OS.time, OS)~', paste(unisig, collapse = "+")))
# diff_expr_clinical$OS <- as.numeric(diff_expr_clinical$OS)
cox_more <- coxph(cox_data, data = diff_expr_clinical)

cox_zph <- cox.zph(cox_more)
cox_table <- cox_zph$table[-nrow(cox_zph$table),]
# names(cox_more$coefficients) <- c(CP[1:5],
#                                   "T2", 
#                                   "T3",
#                                   "N2", 
#                                   "N3")

# cox_formula <- as.formula(paste("Surv(OS, censor)~",
#                                 paste(rownames(cox_table)[cox_table[,3]>0.05],
#                                       collapse = "+")))
# cox_more_2 <- coxph(cox_formula, data = data)
mul_cox_result <- summary(cox_more)$coefficients

summary_cox <- summary(cox_more)

coef <- summary_cox$coefficients[, "coef"]
hr <- summary_cox$coefficients[, "exp(coef)"]
ci <- summary_cox$conf.int[, c("lower .95", "upper .95")]
p_value <- summary_cox$coefficients[, "Pr(>|z|)"]

results <- data.frame(Variable = character(), Coefficient = numeric(), 
                      HR = numeric(), CI_lower = numeric(), CI_upper = numeric(), P_value = numeric(), 
                      stringsAsFactors = FALSE)

if (is.matrix(ci)){
  for (i in 1:nrow(ci)){
    results <- rbind(results, data.frame(Variable = rownames(summary_cox$coefficients)[i], Coefficient = coef[i], HR = hr[i], 
                                         CI_lower = ci[,1][i], CI_upper = ci[,2][i], P_value = p_value[i]))
  }} else {
    results <- rbind(results, data.frame(Variable = rownames(summary_cox$coefficients)[i], Coefficient = coef, HR = hr, 
                                         CI_lower = ci[1], CI_upper = ci[2], P_value = p_value))
  }

multi_os_cp <- results$Variable[which(results$P_value < 0.05)]

res <- data.frame(p.value=results$P_value,
                  HR=results$HR,
                  HR.95L=results$CI_lower,
                  HR.95H=results$CI_upper,
                  Indicator=results$Variable)

res.ref <- c(1, 1, 1, 1, 1)

res2 <- rbind(res,res.ref,res.ref) %>% as.data.frame()
res2 <- res2[c(1:5,11,6,7,10,8,9),]

# res2$Indicator <- c(res2$Indicator[1:5],
#                     "T Stage\n(T1 Reference)", 
#                     "T2", 
#                     "T3", 
#                     "N Stage\n(N1 Reference)", 
#                     "N2", 
#                     "N3")

rownames(res) <- res$Indicator
write.table(res, file = "01.multivariate_cox_os_CP.xls", sep = "\t", quote = F)
res2 <- subset(res, select = -c(Indicator))

hz <- paste(round(res2$HR,3),
            "(",round(res2$HR.95L,3),
            "-",round(res2$HR.95H,3),")",sep = "")
hz
# hz[c(4,8,11,14,18)] <- ""
tabletext <- cbind(c(NA,rownames(res2)),
                   c("P value",ifelse(res2$p.value<0.001,
                                      "< 0.001",
                                      round(res2$p.value,4))),
                   c("Hazard Ratio(95% CI)",hz))
nrow(tabletext) + 1

# -----------多因素画图---------------
pdf(file = "07.multi_cox_OS.pdf", family = "Times", height = 14, width = 10, onefile = F)
forestplot(labeltext=tabletext, 
           graph.pos=4,  #为Pvalue箱线图所在的位置
           # is.summary = c(TRUE,rep(FALSE,3),TRUE,rep(FALSE,3),TRUE,rep(FALSE,2),TRUE,rep(FALSE,4)),
           # is.summary = c(rep(FALSE,7),TRUE,rep(FALSE,2),TRUE,rep(FALSE,2)),
           # is.summary = c(rep(FALSE,16),TRUE,rep(FALSE,2),TRUE,rep(FALSE,2)),
           col=fpColors(box="red", lines="royalblue", zero = "gray50"),
           mean=c(NA,res2$HR),
           lower=c(NA,res2$HR.95L), #95%置信区间下限
           upper=c(NA,res2$HR.95H), #95%置信区间上限
           boxsize=0.1,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           # xticks = c(0, 1, 2, 4, 6, 8), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(1.4,"cm"), #固定行高
           graphwidth = unit(.6,"npc"), #图在表中的宽度比例
           cex=0.9, fn.ci_norm = fpDrawCircleCI, #误差条显示方式
           hrzl_lines = list("2" = gpar(col = "black", lty = 1, lwd = 2)),
           # hrzl_lines=list("2" = gpar(lwd=2, col="black"),
           #                 "3" = gpar(lwd=2, col="black"), #第三行顶部加黑线，引号内数字标记行位置
           #                 "59" = gpar(lwd=2, col="black")),#最后一行底部加黑线,"16"中数字为nrow(tabletext)+1
           # mar=unit(rep(0.01, times = 4), "cm"),#图形页边距
           #fpTxtGp函数中的cex参数设置各个组件的大小
           txt_gp=fpTxtGp(label=gpar(cex=1, fontfamily = "Times"),
                          ticks=gpar(cex=0.8, fontface = "bold", fontfamily = "Times"),
                          xlab=gpar(cex = 1, fontface = "bold", fontfamily = "Times"),
                          title=gpar(cex = 1.25, fontface = "bold", fontfamily = "Times")),
           xlab="Hazard Ratio",
           grid = T,
           title = "Multivariate",
           clip = c(0,7)) # 垂直于x轴的网格线，对应每个刻度
dev.off()

# Lasso -------------------------------------------------------------------
set.seed(99999)

# genes <- unix_res$GeneName
genes <- rownames(res[res$p.value<0.1,])

diff_expr_clinical <- diff_expr_clinical[,c("OS.time","OS", genes)]
x_all <- subset(diff_expr_clinical, select = -c(OS, OS.time))
# x_all <- x_all[,rownames(res_results)]
y_all <- subset(diff_expr_clinical, select = c(OS, OS.time))

fit <- glmnet(as.matrix(x_all), Surv(y_all$OS.time,y_all$OS),
              family = "cox")
plot(fit, xvar = "lambda",label = TRUE, las=1)

png(filename = "05.lasso_model.png", height = 450, width = 600)
plot(fit, xvar = "lambda",label = TRUE, las=1)
dev.off()
pdf(file = "05.lasso_model.pdf", height = 5)
plot(fit, xvar = "lambda",label = TRUE, las=1)
dev.off()

set.seed(99999)
cvfit = cv.glmnet(as.matrix(x_all),
                  Surv(y_all$OS.time,y_all$OS),
                  nfold=10,
                  family = "cox")
plot(cvfit, las =1)

png(filename = "06.lasso_verify.png", height = 450, width = 600)
plot(cvfit, las =1)
dev.off()
pdf(file = "06.lasso_verify.pdf", height = 5)
plot(cvfit, las =1)
dev.off()

# 1.Lasso模型   ----------------
# library(lance）

##  04.拟合模型 ----------------------------------------------------------------
fit <- glmnet(as.matrix(x_all), Surv(y_all$OS.time,y_all$OS), 
              family = "cox") 

## 05.交叉验证 -----------------------------------------------------------------
cvfit = cv.glmnet(as.matrix(x_all),
                  Surv(y_all$OS.time,y_all$OS),nfold=10,
                  family = "cox") 
##画图

coef.min = coef(cvfit, s = "lambda.min")  ## lambda.min & lambda.1se 取一个
cvfit$lambda.min
# [1]  0.01637452

# 找出那些回归系数没有被惩罚为0的
active.min = which(coef.min@i != 0)
length(coef.min)
# 19
# coef.min
# 19 x 1 sparse Matrix of class "dgCMatrix"
# 1
# GHR       0.218422910
# FNDC1     0.058541256
# CHRDL1    .          
# ADH1B     .          
# ASPA      .          
# BGN       .          
# COL3A1    .          
# COL3A1.1  .          
# EFS       .          
# FAP       .          
# LGI4      .          
# CADM3     .          
# STIL      .          
# THBS2     .          
# KIF18B    .          
# KHK      -0.101646739
# ANKRD35   .          
# TIAM1     0.007329178
# KCNA5     .  

# 提取基因名称
lasso_geneids <- coef.min@Dimnames[[1]][coef.min@i+1]
lasso_geneids

save(lasso_geneids, file= "lasso_geneids.RData")

saveRDS(coef.min, file="coef.min.rds")

lasso_geneids <- data.frame(symbol=lasso_geneids)
write.csv(lasso_geneids, "01.lasso_genes.csv",quote = F,row.names = F)

x <- coef(fit) 
tmp <- as.data.frame(as.matrix(x)) 
tmp$coef <- row.names(tmp) 
tmp <- reshape::melt(tmp, id = "coef") 
tmp$variable <- as.numeric(gsub("s", "", tmp$variable)) 
tmp$coef <- gsub('_','-',tmp$coef) 
tmp$lambda <- fit$lambda[tmp$variable+1] 
# extract the lambda values 
tmp$norm <- apply(abs(x[-1,]), 2, sum)[tmp$variable+1] 
# compute L1 norm

#图片美化
head(tmp)

pdf("02.lasso_model_name.pdf",height = 5, width = 8,family='Times')
ggplot(tmp,aes(log(lambda),value,color = coef)) + 
  geom_vline(xintercept = log(cvfit$lambda.min),
             size=0.8,color='grey60',
             alpha=0.8,linetype=2)+
  geom_line(size=1) + 
  xlab("Log(Lambda)") + 
  ylab('Coefficients')+ 
  theme_bw(base_rect_size = 2)+ 
  scale_color_manual(values= rep(c('#ff9898','#dedb8e','#99e0ab','#D94F04','#007172',"#E9967A","#FA8072",
                                   '#025259','#c49d93','#aec6e8','#F2C6C2','#86A69D',"black",  "#FFA07A"),2))+
  
  scale_x_continuous(expand = c(0.01,0.01))+ 
  scale_y_continuous(expand = c(0.01,0.01))+ 
  theme(panel.grid = element_blank(), 
        axis.title = element_text(size=15,color='black'), 
        axis.text = element_text(size=12,color='black'), 
        legend.title = element_blank(), 
        legend.text = element_text(size=12,color='black'), 
        legend.position = 'right')+ 
  annotate('text',x = -4.3,y=0.18,
           label=paste0('Optimal Lambda =', round(cvfit$lambda.min,5)),
           color='black')+ 
  guides(col=guide_legend(ncol = 2))
dev.off()

#--------------------------- 提取指定lambda时特征的系数
coef.min = coef(cvfit, s = cvfit$lambda.min)  ## lambda.min & lambda.1se 取一个
cvfit$lambda.min
# 0.007088138
df.coef = cbind(gene = rownames(coef.min), coefficient = coef.min[,1]) %>% as.data.frame()
df.coef = subset(df.coef, coefficient != 0) %>% as.data.frame
write.table(df.coef, "Lasso_Coefficients.xls", sep = "\t", quote = F, col.names = T, row.names = F)  #6个

save.image("lasso_over.Rdata")
load("lasso_over.Rdata")

