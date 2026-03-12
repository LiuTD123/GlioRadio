rm(list = ls())

foldpath <- paste0("D:/workdir/25_Z002-L007/00exrdata")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

# =========================================================================
# 整合
# =========================================================================

# =========================================================================
# Surv
# =========================================================================
rm(list = ls())

load("D:/mydata/TCGA/GBM/gbm_all_surv.RData")

TCGA_OS <- rbind(gbmfpkm,lggfpkm)

# =====GEO====
dir ="D:/mydata/GEO/glioblastoma/"
pattern <- "^GSE[0-9]{4,6}\\_surv.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# =====CGGA===
dir ="D:/mydata/CGGA/bulkRNAseq/"
pattern <- "_surv.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# ----
for (i in samples){
  load(paste0(dir,"/",i))
}

data <- list("TCGA"=TCGA_OS,
             "CGGA301" = cgga301_surv,
             "CGGA325" = cgga325_surv,
             "CGGA693" = cgga693_surv,
             "GSE108474" = GSE108474_surv,
             "GSE13041" = GSE13041_surv,
             "GSE4271" = GSE4271,
             "GSE4412" = GSE4412_surv,
             "GSE74187" = GSE74187_surv,
             "GSE7696" = GSE7696_surv,
             "GSE78220" = GSE78220_surv,
             "GSE83300" = GSE83300_surv
             )

save(data, file = "data_surv_os.RData")

# =========================================================================
# hgglgg
# =========================================================================
rm(list = ls())

load("D:/mydata/TCGA/GBM/gbm_all_diag.RData")
TCGA_diag <- rbind(gbmfpkm_diag,lggfpkm_diag)

# =====GEO====
dir ="D:/mydata/GEO/glioblastoma/"
pattern <- "^GSE[0-9]{4,6}\\_diag_hgglgg.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# =====CGGA===
dir ="D:/mydata/CGGA/bulkRNAseq/"
pattern <- "_diag_hgglgg.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# ----
for (i in samples){
  load(paste0(dir,"/",i))
}

# =================
# 整理分组
# 分组依据参考TCGA

# ------------GSE108474--------------
table(GSE108474_diag_hgglgg$group)
GSE108474_diag_hgglgg <- GSE108474_diag_hgglgg[!GSE108474_diag_hgglgg$group %in% c("unclassified","unknown","normal"),]
GSE108474_diag_hgglgg$group <- ifelse(GSE108474_diag_hgglgg$group == "glioblastoma multiforme","HGG","LGG")

# ------------GSE43378--------------
table(GSE43378_group$group)
GSE43378_group$group <- ifelse(GSE43378_group$group == "GBM","HGG","LGG")

# ------------GSE4412--------------
table(GSE4412_diag_hgglgg$group)
GSE4412_diag_hgglgg$group <- ifelse(GSE4412_diag_hgglgg$group == "GBM","HGG","LGG")

# ------------CGGA301--------------
table(cgga301_group$group)
cgga301_group$group <- ifelse(cgga301_group$group %in% c("GBM",
                                                         "rGBM",
                                                         "sGBM"), "HGG","LGG")

# ------------CGGA325--------------
table(cgga325_group$group)
cgga325_group$group <- ifelse(cgga325_group$group %in% c("GBM",
                                                         "rGBM",
                                                         "sGBM"), "HGG","LGG")

# ------------CGGA693--------------
table(cgga693_group$group)
cgga693_group$group <- ifelse(cgga693_group$group %in% c("GBM",
                                                         "rGBM",
                                                         "sGBM"), "HGG","LGG")
# =================
data <- list("TCGA"=TCGA_diag,
             "CGGA301" = cgga301_group,
             "CGGA325" = cgga325_group,
             "CGGA693" = cgga693_group,
             "GSE108474" = GSE108474_diag_hgglgg,
             "GSE43378" = GSE43378_group,
             "GSE4412" = GSE4412_diag_hgglgg
)

save(data, file = "data_diag_hgglgg.RData")

# =========================================================================
# dfs
# =========================================================================
rm(list = ls())

# =====GEO====
dir ="D:/mydata/GEO/glioblastoma/"
pattern <- "^GSE[0-9]{4,6}\\_dfs.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# ----
for (i in samples){
  load(paste0(dir,"/",i))
}

data <- list("GSE42669"=GSE42669_dfs,
             "GSE74187" = GSE74187_dfs
)

save(data, file = "data_surv_dfs.RData")

# =========================================================================
# IDHmutation
# =========================================================================
rm(list = ls())

# =====CGGA===
dir ="D:/mydata/CGGA/bulkRNAseq/"
pattern <- "_IDHmutation.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# ----
for (i in samples){
  load(paste0(dir,"/",i))
}

# ------------CGGA301--------------
table(cgga301_IDHmutation$IDHmutation)

# ------------CGGA325--------------
table(cgga325_IDHmutation$IDHmutation)

# ------------CGGA693--------------
table(cgga693_IDHmutation$IDHmutation)

# =================
data <- list("CGGA301" = cgga301_IDHmutation,
             "CGGA325" = cgga325_IDHmutation,
             "CGGA693" = cgga693_IDHmutation
)

save(data, file = "data_IDHmutation.RData")

# =========================================================================
# MGMTpMeth
# =========================================================================
rm(list = ls())

# =====CGGA===
dir ="D:/mydata/CGGA/bulkRNAseq/"
pattern <- "_MGMTpMeth.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# ----
for (i in samples){
  load(paste0(dir,"/",i))
}

# ------------CGGA301--------------
table(cgga301_MGMTpMeth$MGMTpMeth)

# ------------CGGA325--------------
table(cgga325_MGMTpMeth$MGMTpMeth)

# ------------CGGA693--------------
table(cgga693_MGMTpMeth$MGMTpMeth)

# =================
data <- list("CGGA301" = cgga301_MGMTpMeth,
             "CGGA325" = cgga325_MGMTpMeth,
             "CGGA693" = cgga693_MGMTpMeth
)

save(data, file = "data_MGMTpMeth.RData")

# =========================================================================
# X1p19q
# =========================================================================
rm(list = ls())

# =====CGGA===
dir ="D:/mydata/CGGA/bulkRNAseq/"
pattern <- "_X1p19q.RData"
# 列出所有匹配的文件
samples <- list.files(path = dir, pattern = pattern, full.names = FALSE)

# ----
for (i in samples){
  load(paste0(dir,"/",i))
}

# ------------CGGA301--------------
table(cgga301_X1p19q$X1p19q)

# ------------CGGA325--------------
table(cgga325_X1p19q$X1p19q)

# ------------CGGA693--------------
table(cgga693_X1p19q$X1p19q)

# =================
data <- list("CGGA301" = cgga301_X1p19q,
             "CGGA325" = cgga325_X1p19q,
             "CGGA693" = cgga693_X1p19q
)

save(data, file = "data_X1p19q.RData")
# =========================================================================
# 
# # # 获取所有数据框的列名
# all_colnames <- lapply(data, colnames)
# 
# # 找到所有列名的交集
# common_colnames <- Reduce(intersect, all_colnames)
# 
# # 使用交集列名统一所有数据框的列名
# data <- lapply(data, function(df) {
#   df <- df[common_colnames]
#   setNames(df, common_colnames)
# })
# 
# save(data, file = "t_data.RData")
# 
# for (i in 1:length(data)){
#   dataname = names(data[i])
#   print(dataname)
#   print(table(data[[i]]$T_stage))
# }
