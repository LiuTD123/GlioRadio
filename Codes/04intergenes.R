rm(list = ls())

foldpath <- paste0("D:/workdir/25_Z002-L007//04intergenes")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

library(VennDiagram)
library(ggvenn)
library(readr)
library(readxl)
library(tidyverse)
# ===========
idh <- readRDS("../03deg_IDH/tcga_filter_diff2.rds")
mgmt <- readRDS("../03deg_MGMTpMeth/tcga_filter_diff2.rds")
hgglgg <- readRDS("../03deg_hgglgg/tcga_filter_diff2.rds")
hgglgg_cgga <- readRDS("../03deg_hgglgg_cgga/tcga_filter_diff2.rds")

inter <- Reduce(intersect,list(
  rownames(idh),
  # rownames(mgmt),
  rownames(hgglgg),
  rownames(hgglgg_cgga)
))

save(inter,file = "inter.RData")
write.csv(inter,"intergenes.csv",row.names = T)
vennlist <- list("TCGA"=rownames(hgglgg),
                 "CGGA"=rownames(hgglgg_cgga),
                 "IDHmutation"=rownames(idh))

pdf('04.venn.pdf',w=6,h=8)
ggvenn(vennlist,
       c("TCGA",
         "CGGA",
         "IDHmutation"),
       fill_color = c("#ADD8E6",
                      "#FFB6C1",
                      "#FFA07A"),
       show_percentage = T,
       fill_alpha=0.5,
       stroke_alpha=1,
       stroke_size=0.4,
       text_size=5,
       stroke_color=NA,
       stroke_linetype="solid",
       set_name_color= c("#ADD8E6",
                         # "#FFB6C1",
                         "#FFA07A"),
       set_name_size=6,
       text_color="black")
dev.off()
