rm(list = ls())

foldpath <- paste0("D:/workdir/25_Z002-L007//08auc")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

library(survivalROC)
library(survminer)
library(survival)
library(patchwork)
library(timeROC)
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

# ------------风险评分----------
load("../00exrdata/data_surv_os.RData")
load("../07cox/lasso_geneids.RData")
# 
# genelist2 <- Reduce(intersect, lapply(data, 
#                                      function(df) intersect(colnames(df), genes)))
# 

# ----------timeROC----------------
# ---------COX拟合----------
rs <- data[-c(6,7,8)]
# cogenes <- lapply(rs,colnames)
# cogenes <- Reduce(intersect,cogenes)
# cogenes <- intersect(cogenes,lasso_geneids$symbol)

coxsig <- lasso_geneids

rs <- lapply(rs,
             function (x) x[,c("ID","OS.time","OS",coxsig)])

cox_data <- as.formula(paste0('Surv(OS.time, OS)~', paste(coxsig, collapse = "+")))

cox_model_all <- coxph(cox_data,data = data[[1]])
coef <- cox_model_all$coefficients
write.csv(cox_model_all$coefficients,file = "coef.csv")

# risk_scores <- predict(cox_model_all, newdata = data[[1]], type = "risk")
# rs[[1]]$RS <- risk_scores
# 
# for (i in 1:5){
#   cox_model_all <- coxph(cox_data,data = data[[i]])
#   risk_scores <- predict(cox_model_all, newdata = data[[i]], type = "risk")
#   rs[[i]]$RS <- risk_scores
# }

# # --------cox系数拟合----
coef <- as.data.frame(coef)
astive.coefficients <- as.numeric(coef$coef)
tem1 <- rownames(coef)

for (i in 1:9){
  # rs[[i]] <- rs[[i]][,c(1:3,tem1)]
  cnt <- 1
  while (cnt < nrow(rs[[i]])) {
    rs[[i]]$RS[cnt]<-sum(astive.coefficients*subset(rs[[i]], select=tem1)[cnt,])
    cnt = cnt + 1
  }
}
# 
# # # --------LASSO拟合-----------------
# df.coef <- read.csv("../07cox/Lasso_Coefficients.csv")
# astive.coefficients <- as.numeric(df.coef$coefficient)
# tem1 <- df.coef$gene
# 
# for (i in 1:9){
#   # rs[[i]] <- rs[[i]][,c(1:3,tem1)]
#   cnt <- 1
#   while (cnt < nrow(rs[[i]])) {
#     rs[[i]]$RS[cnt]<-sum(astive.coefficients*subset(rs[[i]], select=tem1)[cnt,])
#     cnt = cnt + 1
#   }
# }

# ------------
save(rs, file = "riskscore.RData")
# ---------------------------
load("riskscore.RData")
dataspan = seq(180,180*10,180)
dataspan[length(dataspan)]
# rs <- rs[c(1:7,9)]
# for (i in 1:length(rs)){
#   if (!nrow(data[[i]]) == nrow(rs[[i]])){
#     sample <- intersect(data[[i]]$ID,rs[[i]]$ID)
#     data[[i]] <- data[[i]][data[[i]]$ID %in% sample,]
#     rs[[i]] <- rs[[i]][rs[[i]]$ID %in% sample,]
#   }
# }

# 确保时间点不超过最大观察时间
for(i in 1:2) {
  max_time <- max(rs[[i]]$OS.time, na.rm = TRUE)
  cat("Dataset", i, "max OS.time:", max_time, "\n")
  # 如果dataspan中有超过最大时间的点，需要调整
  valid_times <- dataspan[dataspan <= max_time]
  if(length(valid_times) == 0) {
    # 如果没有有效时间点，使用中位数时间
    valid_times <- median(rs[[i]]$OS.time, na.rm = TRUE)
  }
  cat("Valid times for dataset", i, ":", valid_times, "\n\n")
}

ROC_merge <- list()
for (i in c(1:9)){
  ROC_merge[[i]] <- timeROC(T=rs[[i]]$OS.time,   
                            delta=rs[[i]]$OS,   
                            marker=rs[[i]]$RS,   
                            cause=1,                #阳性结局指标数值
                            weighting="marginal",   #计算方法，默认为marginal
                            times=dataspan,       #时间点，选取1年，3年和5年的生存率
                            iid=TRUE)
}

save(ROC_merge,file = "roc_merge.RData")
# ----------绘图----------------
# mycol=rep(c("#029149","#6E568C","#E0367A","#D8D155","#223D6C","#D20A13","#431A3D","#91612D","#FFD121","#088247","#11AA4D","#58CDD9","#7A142C","#5D90BA","#64495D","#7CC767"),15)

col=c("#EB4B17", "#2775AB", '#4C8045',"#D8D155","#E0367A","#91612D","#E0867B","#35112D","#58CDD9")
# --------时间推移----------
selecteddata <- c(1,2,3,4)
pdf("timeauc.pdf",w=7,h=4)
par(mai=c(1,1,1,3))
plot(dataspan, ROC_merge[[1]]$AUC, lwd=3, type = "l", col = col[1], 
     ylim = c(0.6, 1),
     xlim = c(dataspan[1],dataspan[length(dataspan)]),
     xlab = "Time (days)", ylab = "AUC", main = paste0("AUC"), bty = "l", xaxt = "n")
axis(1, dataspan)
for (i in selecteddata){
  lines(dataspan, lwd=3, ROC_merge[[i]]$AUC, col = col[i])
}

legendtxt <- c()
for (i in selecteddata){
  legendtxt <- c(legendtxt,paste0(names(rs[i])," AUC=",round(median(ROC_merge[[i]][["AUC"]],na.rm=T),3),
                                  " CI(",round(median(confint(ROC_merge[[i]], level = 0.95)$CI_AUC[,1])/100,2),
                                  "-",round(median(confint(ROC_merge[[i]], level = 0.95)$CI_AUC[,2])/100,2),")\n"))
}
# legendtxt <- c()
# for (i in c(1:5)[-3]){
#   legendtxt <- c(legendtxt,paste0(names(rs[i])," AUC=",round(mean(ROC_merge[[i]][["AUC"]],na.rm=T),3)))
# }
legend(x= 1900,y= 0.9,xpd = TRUE,
       legendtxt,
       col= col[selecteddata],
       lty=1, lwd=3, cex = 0.8)

dev.off()
