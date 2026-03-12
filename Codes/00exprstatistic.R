rm(list = ls())
foldpath <- "D:/workdir/25_Z002-L007//00exrdata/"
foldpath <- "D:/mydata/CGGA/bulkRNAseq/"
if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

library(tableone)

# load("data_diag_hgglgg.RData")

# for (i in 1:length(data)){
#   print(names(data)[i])
#   print(table(data[[i]]$group))
# }

# ================
cgga301_cli <- read.table("CGGA.mRNA_array_301_clinical.20200506.txt",
                          sep = "\t",
                          header = T,
                          row.names = 1
)
cgga301_cli <- cgga301_cli[,-1]
colnames(cgga301_cli)[11] <- "X1p19q_codeletion_status"

cgga325_cli <- read.table("CGGA.mRNAseq_325_clinical.20200506.txt",
                          sep = "\t",
                          header = T,
                          row.names = 1
)

cgga693_cli <- read.table("CGGA.mRNAseq_693_clinical.20200506.txt",
                          sep = "\t",
                          header = T,
                          row.names = 1
)

cocol <- Reduce(intersect,list(colnames(cgga301_cli),
                               colnames(cgga325_cli),
                               colnames(cgga693_cli)))

cgga_cliall <- rbind(cgga693_cli,
                     cgga325_cli,
                     cgga301_cli)

save(cgga_cliall, file = "cgga_cliall.RData")

# ======================
colnames(cgga_cliall)

load("D:/mydata/CGGA/bulkRNAseq/cgga_cliall.RData")

load("D:/mydata/TCGA/GBM/gbm_all_cliall.RData")

gbmcli <- gbmcli[,c("gender.demographic",
                    "age_at_index.demographic")]
lggcli <- lggcli[,c("gender.demographic",
                    "age_at_index.demographic")]
tcga_cliall <- rbind(gbmcli,
                     lggcli)

load("../00exrdata/data_diag_hgglgg.RData")
tcgaexpr <- data[[1]]

tcga_cliall <- tcga_cliall[tcgaexpr$ID,]

table(tcga_cliall$gender.demographic)

# tcga_cliall <- na.omit(tcga_cliall, cols = "age_at_index.demographic")
meanage <- mean(tcga_cliall$age_at_index.demographic)
sdage <- sd(tcga_cliall$age_at_index.demographic)

print(paste0(round(meanage,2),"±",round(sdage,2)))

# ============================
load("data_diag_hgglgg.RData")
hgglgg_group <- rbind(data[[2]][,c(1,2)],
                      data[[3]][,c(1,2)],
                      data[[4]][,c(1,2)])
cgga_cliall$ID <- rownames(cgga_cliall)

cgga_cliall <- merge(hgglgg_group,cgga_cliall,by = "ID")

colnames(cgga_cliall) <- c("ID",
                           "Group",
                           "PRS_type",
                           "Histology",
                           "Grade",
                           "Gender",
                           "Age",
                           "OS.time",
                           "OS",
                           "Radio_status",
                           "Chemo_status",
                           "IDH_Mutation",
                           "X1p19q_codeletion",
                           "MGMTp_Methylation")

save(cgga_cliall, file = "cgga_cliall.RData")

factor_variable <- c("PRS_type",
                     "Histology",
                     "Grade",
                     "Gender",
                     "OS",
                     "Radio_status",
                     "Chemo_status",
                     "IDH_Mutation",
                     "X1p19q_codeletion",
                     "MGMTp_Methylation")

numericvar <- c("Age",
                "OS.time")

for (var in numericvar){
  data[[var]] <- as.numeric(data[[var]])
}

all_variable <- c(factor_variable,numericvar)

outcome <- "Group"
table_statistics <- CreateTableOne(vars = all_variable, 
                                   strata = outcome, 
                                   data = cgga_cliall, 
                                   factorVars = factor_variable)

table_statistics <- print(table_statistics, 
                          showAllLevels = TRUE ## 表示展示分类变量所有分类因子的结果
)

write.csv(table_statistics, '03.table_statistics_group_based_all.csv')

# ====================
brcacli <- read.table("D:/testdir/TCGA-BRCA.clinical.tsv.gz",sep = "\t", header = T, row.names = 1)

table(brcacli$ajcc_pathologic_stage.diagnoses)

load("D:/mydata/TCGA/GBM/gbm_all_cliall.RData")

gbmcli <- gbmcli[,c("gender.demographic","age_at_index.demographic")]
lggcli <- lggcli[,c("gender.demographic","age_at_index.demographic")]
tcgacli <- rbind(gbmcli,lggcli)
tcgacli$ID <- substr(rownames(tcgacli),1,12)

tcgacli2 <- tcgacli[tcgacli$ID %in% dataall$ID,]

library(readxl)
owdata <- read_excel("D:/radiomicworkdir/glioblastoma/胶质瘤数据.xlsx")

owcli <- owdata[,c(3,4)]

colnames(owcli) <- c("gender","age")
owcli$gender <- ifelse(owcli$gender == "男","male","female")

tcgacli2 <- tcgacli2[,-3]
colnames(tcgacli2) <- c("gender","age")

totalcli <- rbind(tcgacli2,owcli)

mean(totalcli$age)
median(totalcli$age)
range(totalcli$age)
sd(totalcli$age)
