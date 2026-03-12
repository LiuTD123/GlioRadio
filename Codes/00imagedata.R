rm(list = ls())

foldpath <- "D:/workdir/25_Z002-L007//00imagedata"

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)
library(glmnet)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(xgboost)
library(randomForest)
library(caret)
library(DALEX)
library(stats)
library(e1071)
library(readxl)
library(gplots)
library(tableone)
library(readxl)
# set.seed(9999999)
# ----数据集整理---------
hggdata <- read_excel("D:/radiomicworkdir/glioblastoma/HGG.xlsx")
colnames(hggdata)[1] <- "ID"
hggdata$group <- "HGG"
hggdata <- hggdata[,c(1,1053,2:1052)]

lggdata <- read_excel("D:/radiomicworkdir/glioblastoma/LGG.xlsx")
colnames(lggdata)[1] <- "ID"
lggdata$group <- "LGG"
lggdata <- lggdata[,c(1,1053,2:1052)]

owndata <- read_excel("D:/radiomicworkdir/glioblastoma/own.xlsx")
colnames(owndata)[1] <- "ID"
owngroup <- read.csv("groupdata.csv")
owngroup$ID <- as.character(owngroup$ID)
owndata <- merge(owngroup,owndata,by = "ID")

dataall <- rbind(
  owndata,
  lggdata,
  hggdata
)
save(owndata,hggdata,lggdata,dataall,file = "data.RData")

table(dataall$group)

owndata <- dataall[!substr(dataall$ID,1,4) == "TCGA",]
table(owndata$group)

tcgadata <- dataall[substr(dataall$ID,1,4) == "TCGA",]
table(tcgadata$group)
# ===========================================
load("data.RData")

index <- createDataPartition(dataall$group, p = 0.8, list = FALSE)
trainData <- dataall[index, ]
testData <- dataall[-index, ]

data <- list(
  "TrainData" = trainData,
  "TestData" = testData
)

save(index,data,file = "groupdata.RData")


