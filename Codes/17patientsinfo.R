rm(list = ls())

foldpath <- paste0("D:/workdir/24_Z002-L005//21patientsinfo")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

library(readxl)
library(tableone)

clidata <- read_excel("../clidata2.xlsx")
imagedata <- read_excel("D:/radiomicworkdir/CRC/outall.xlsx")

hospdata <- read.csv("../../23_Z002-L004/15hospgroup/hospdata.csv")
load("../../23_Z002-L004/15hospgroup/data.RData")

colnames(clidata)[1] <- "ID"
data <- data[,c(1,2)]

patientinfo <- merge(data,clidata,by = "ID")
save(patientinfo, file = "imagepatientinfo.RData")

load("imagepatientinfo.RData")
# ===================================
# baseline
# ===================================
patientinfo <- patientinfo[,c(1:4,6:9)]
patientinfo <- patientinfo[which(!duplicated(patientinfo$ID)),]

colnames(patientinfo) <- c("ID",
                           "Group",
                           "Sex",
                           "Age",
                           "Smoking",
                           "Drinking",
                           "Height",
                           "Weight")
# ===========================
outcome <- "Group"

factor_variable <- c("Sex",
                     "Smoking",
                     "Drinking")

all_variable <- colnames(patientinfo)[3:8]

table_statistics <- CreateTableOne(vars = all_variable, 
                                   strata = outcome, 
                                   data = patientinfo, 
                                   factorVars = factor_variable)

table_statistics <- print(table_statistics, 
                          showAllLevels = TRUE ## 表示展示分类变量所有分类因子的结果
)

write.csv(table_statistics, '03.table_statistics_group_based_all.csv')

library(openxlsx)
write.xlsx(table_statistics,
           asTable = T,
           rowNames = T,
           "table_statistics.xlsx")#导出为xlsx格式发储存在桌面

table_statistics[,2] <- trimws(table_statistics[,2])
table_statistics[,3] <- trimws(table_statistics[,3])
table_statistics[,4] <- trimws(table_statistics[,4])

