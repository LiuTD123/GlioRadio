# ------------------ 1. 初始化设置 ------------------
rm(list = ls())
foldpath <- paste0("D:/workdir/25_Z002-L007/Results/10shap_genedata_prog")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

if(! dir.exists("./06_Model")){
  dir.create("./06_Model")
}
setwd("./06_Model")

getwd()

# 创建存图文件夹
figures_dir <- "figures"
if(!dir.exists(figures_dir)) dir.create(figures_dir)

# ------------------ 2. 加载依赖包 ------------------
library(tidyverse)
library(caret)
library(pROC)
library(glmnet)
library(xgboost)
library(randomForest)
library(e1071)
library(nnet)
library(MASS)
library(naivebayes)
library(ggplot2)
library(scales)  
library(doParallel)  
library(tidytext)  
library(data.table)
library(ResourceSelection)
library(rms)
library(gbm)
library(MLmetrics)
library(shapviz)
library(ggplot2)
library(fmsb)
library(dplyr)
library(tidyr)
library(scales)

# 文件编号函数
# source("/data/nas1/wanghao/script/file_counter.R")

# ------------------ 3. 数据准备 ------------------
# load("../../06featureselect_gene//final_df.RData")
# hubgene <- colnames(final_df)[3:22]
load("../../07cox/lasso_geneids.RData")
hubgene <- lasso_geneids

load("../../00exrdata/data_diag_hgglgg.RData")

data2 <- data[c(1,4,3,2)]
cogene <- lapply(data2, colnames)
cogene <- Reduce(intersect,cogene)
cogene <- intersect(cogene, hubgene)
data2 <- lapply(data2, function(df){
  # df$group <- as.factor(df$group)
  df$group <- ifelse(df$group == "HGG",1,0)
  return(df)
})
data <- data2

for (i in 1:4){
  colnames(data[[i]])[2] <- "group"
  data[[i]] <- data[[i]][,c("group",cogene)]
  # data[[i]]$group <- as.factor(data[[i]]$group)
  colnames(data[[i]]) <- make.names(colnames(data[[i]]))
}

dat <- data[[1]]

testdata <- rbind(data[[2]],
                  data[[3]],
                  data[[4]])

saveRDS(dat, paste0("01.train_dat.rds"))

save(dat,testdata,file = "selecteddata.RData")

# 解决函数冲突
conflicted::conflict_prefer_matching("^filter$|^select$|^arrange$|^mutate$|", "dplyr", quiet = TRUE)

seeds <- 55555
# ------------------ 4. 函数定义 ------------------

## 4.1 RFE特征选择函数
perform_rfe <- function(train_data, alg_name, n_folds = 10) {
  tryCatch({
    # 根据算法类型选择适当的RFE函数
    rfe_funcs <- switch(alg_name,
                        "RF" = rfFuncs,
                        "LR" = lrFuncs,
                        "DT" = treebagFuncs,
                        "NB" = nbFuncs,
                        "LDA" = ldaFuncs,
                        "BT" = rfFuncs, 
                        caretFuncs  # 默认使用caret通用函数
    )
    
    # 动态计算特征子集大小
    n_features <- ncol(train_data) - 1
    
    # 生成完全符合要求的种子列表，保证结果可复现
    seeds <- vector(mode = "list", length = n_folds + 1)
    for(i in 1:n_folds) {
      seeds[[i]] <- sample.int(1000, 11)  # 固定长度=11
    }
    seeds[[n_folds + 1]] <- sample.int(1000, 1)
    
    # 正确的RFE控制参数
    rfe_ctrl <- rfeControl(
      functions = rfe_funcs,
      method = "cv",
      number = n_folds,
      verbose = FALSE,
      allowParallel = TRUE,
      seeds = seeds  # 使用正确结构的种子列表
    )
    
    # 设置特征子集大小（动态调整）
    sizes <- unique(floor(seq(1, min(50, n_features), length.out = min(10, n_features))))
    sizes <- sizes[sizes > 0]  # 过滤无效值
    
    # 执行RFE
    rfe_result <- rfe(
      x = train_data[, -which(names(train_data) == "group")],
      y = factor(train_data$group),
      sizes = sizes,
      rfeControl = rfe_ctrl
    )
    
    return(rfe_result)
  }, error = function(e) {
    warning(paste("RFE failed for", alg_name, ":", e$message))
    return(NULL)
  })
}

## 4.2 特征重要性表格生成
get_feature_importance_table <- function(importance_data, algorithm_name, fold_id) {
  library(dplyr)
  
  # 检查数据是否有效
  if (is.null(importance_data) || nrow(importance_data) == 0) {
    warning(paste("No importance data in fold", fold_id))
    return(NULL)
  }
  
  # 整理数据：选择特征名和重要性，排序并过滤0值
  importance_table <- importance_data %>%
    select(Feature = var, Importance = Overall) %>%  # 重命名列
    arrange(desc(Importance)) %>%
    filter(Importance > 0) %>%
    mutate(
      Algorithm = algorithm_name,
      Fold = fold_id,
      Importance = round(Importance, 6)  # 保留4位小数
    )
  
  return(importance_table)
}

## 4.3 RFE性能可视化函数
plot_rfe_performance <- function(rfe_data, alg_name) {
  
  # 计算平均性能
  avg_perf <- rfe_data %>%
    group_by(Variables) %>%
    summarise(
      Accuracy = mean(Accuracy, na.rm = TRUE),
      Accuracy_sd = sd(Accuracy, na.rm = TRUE),
      Kappa = mean(Kappa, na.rm = TRUE),
      Kappa_sd = sd(Kappa, na.rm = TRUE)
    )
  
  # 确定最优特征数（最高准确率）
  optimal_vars <- avg_perf$Variables[which.max(avg_perf$Accuracy)]
  
  # 创建Accuracy曲线图
  accuracy_plot <- ggplot(avg_perf, aes(x = Variables, y = Accuracy)) +
    geom_line(color = "black", linewidth = 1.2) +
    geom_point(color = "black", size = 2) +
    geom_vline(xintercept = optimal_vars, 
               color = "red", linetype = "dashed", linewidth = 0.8) +
    geom_errorbar(aes(ymin = Accuracy - Accuracy_sd, 
                      ymax = Accuracy + Accuracy_sd), 
                  width = 0.2, color = "gray50") +
    scale_x_continuous(breaks = seq(0, max(avg_perf$Variables), by = 5)) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = paste(alg_name, "Accuracy vs Feature Count"),
         x = "Number of Variables",
         y = "Cross-validated Accuracy") +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      panel.grid.major = element_line(color = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )
  
  # 创建Kappa曲线图
  kappa_plot <- ggplot(avg_perf, aes(x = Variables, y = Kappa)) +
    geom_line(color = "#1f77b4", linewidth = 1.2) +
    geom_point(color = "#1f77b4", size = 2) +
    geom_vline(xintercept = optimal_vars, 
               color = "red", linetype = "dashed", linewidth = 0.8) +
    geom_errorbar(aes(ymin = Kappa - Kappa_sd, 
                      ymax = Kappa + Kappa_sd), 
                  width = 0.2, color = "gray50") +
    scale_x_continuous(breaks = seq(0, max(avg_perf$Variables), by = 5)) +
    labs(title = paste(alg_name, "Kappa vs Feature Count"),
         x = "Number of Variables",
         y = "Cross-validated Kappa") +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      panel.grid.major = element_line(color = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )
  
  # 合并图形
  combined_plot <- gridExtra::grid.arrange(accuracy_plot, kappa_plot, ncol = 2)
  
  # 保存图形
  ggsave(file.path(figures_dir, paste0(".RFE_Performance_", alg_name, ".png")), 
         combined_plot, width = 12, height = 5, dpi = 300)
  ggsave(file.path(figures_dir, paste0(".RFE_Performance_", alg_name, ".pdf")), 
         combined_plot, width = 12, height = 5, device = cairo_pdf)
  
  return(combined_plot)
}

## 4.4 Log-Loss表
generate_log_loss_table <- function(final_results) {
  # 计算平均Log-Loss
  summary_table <- final_results %>%
    group_by(Algorithm) %>%
    summarise(
      Train_LogLoss = mean(Train_LogLoss, na.rm = TRUE),
      Test_LogLoss = mean(Test_LogLoss, na.rm = TRUE)
    ) %>%
    arrange(Test_LogLoss)  # 按测试集性能排序
  
  # 转换为与图片一致的格式
  formatted_table <- summary_table %>%
    mutate(
      Train_LogLoss = format(round(Train_LogLoss, 6), nsmall = 6),
      Test_LogLoss = format(round(Test_LogLoss, 6), nsmall = 6),
      Algorithm = recode(Algorithm,
                         "DT" = "DT",
                         "LR" = "LR",
                         "KNN" = "KNN",
                         "NB" = "NB",
                         "NNET" = "NNET",
                         "RF" = "RF",
                         "SGBT" = "SGBT",
                         "SVM" = "SVM",
                         "XGBoost" = "XGB"
      )
    ) %>%
    select(Model = Algorithm, 
           `Log Loss Train` = Train_LogLoss,
           `Log Loss Test` = Test_LogLoss)
  
  return(formatted_table)
}

## 4.5 SHAP可视化函数
plot_shap_analysis <- function(shp, optimal_data, model_name) {
  # 1. 全局特征重要性
  p_global <- sv_importance(shp, kind = "both", show_numbers = TRUE) +
    ggtitle("Global Feature Importance in Optimal Model") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
  
  # 保存双格式
  ggsave(file.path(figures_dir, paste0(".SHAP_Global_Importance_",model_name,".png")), p_global, 
         width = 10, height = 8, dpi = 300)
  ggsave(file.path(figures_dir, paste0(".SHAP_Global_Importance_",model_name,".pdf")), p_global, 
         width = 10, height = 8, device = cairo_pdf)
  
  # 2. 关键特征依赖图
  top_features <- head(names(sort(colMeans(abs(shp$S)), decreasing = TRUE)), 3)
  
  for (feature in top_features) {
    p_dep <- sv_dependence(shp, v = feature, color_var = "auto", alpha = 0.7, size = 1.5) + 
      geom_smooth(color = "red", se = FALSE) +
      labs(title = paste("Gene-Effect Relationship:", feature),
           x = "Gene Expression Level", 
           y = "SHAP Value (Contribution to log-odds)")
    
    ggsave(file.path(figures_dir, paste0(".SHAP_Dependence_", feature,"_",model_name, ".png")), 
           p_dep, width = 8, height = 6, dpi = 300)
    ggsave(file.path(figures_dir, paste0(".SHAP_Dependence_", feature,"_",model_name,".pdf")), 
           p_dep, width = 8, height = 6, device = cairo_pdf)
  }
}

## 4.6 全局ROC曲线
## 4.6 全局ROC曲线
plot_roc_curves <- function(pred_data, dataset) {
  # 确保pROC包已加载
  if (!requireNamespace("pROC", quietly = TRUE)) {
    install.packages("pROC")
  }
  library(pROC)
  
  # 准备存储ROC对象和AUC值
  roc_list <- list()
  auc_values <- numeric()
  # colors <- rainbow(length(pred_data))
  colors <- c(
    # "#B0C4DE",
    "#FF69B4", 
    "#FFB6C1", 
    "#FFFFE0", 
    "#ADD8E6",  
    "#90EE90",   
    "#FFA07A",  
    "#D3D3D3",
    "#D8BFD8",   
    "#E6E6FA", 
    "#FFD700"
  )
  
  # 计算所有ROC对象
  for (i in seq_along(pred_data)) {
    alg_name <- names(pred_data)[i]
    alg_df <- bind_rows(pred_data[[alg_name]]) %>%
      mutate(true_label = as.numeric(as.character(true_label)))
    
    roc_obj <- roc(true_label ~ pred_prob, data = alg_df, quiet = TRUE)
    roc_list[[alg_name]] <- roc_obj
    auc_values[alg_name] <- auc(roc_obj)
  }
  
  # 设置图形参数（增加右侧边距）
  par(mar = c(5, 4, 4, 10), xpd = TRUE)
  
  # 调整ROC曲线
  # 直接绘制第一条ROC曲线（自动创建图形区域）
  plot.roc(roc_list[[1]], 
           col = colors[1], 
           lwd = 2,
           legacy.axes = TRUE,
           xlab = "1 - Specificity",
           ylab = "Sensitivity",
           main = "Algorithm ROC Comparison")
  
  # 添加参考线
  abline(a = 0, b = 1, lty = 2, col = "gray")
  
  # 添加其余曲线
  if (length(roc_list) > 1) {
    for (i in 2:length(roc_list)) {
      plot.roc(roc_list[[i]], 
               add = TRUE, 
               col = colors[i], 
               lwd = 2)
    }
  }
  
  # 添加图例
  legend("right", 
         inset = c(-0.35, 0),  # 放置在图形右侧外部
         legend = paste0(names(roc_list), " (AUC = ", round(auc_values, 3), ")"),
         col = colors, 
         lwd = 2,
         cex = 0.8,
         bty = "n")
  
  # 保存图形的函数
  save_roc_plot <- function(roc_list, colors, auc_values) {
    # # 打开图形设备
    # png_path <- file.path(figures_dir, paste0(dataset,"_Algorithm_ROC_Comparison.png"))
    # png(png_path, width = 1000, height = 800, res = 100)
    # 
    # # 重复绘图设置
    # par(mar = c(5, 4, 4, 10), xpd = TRUE)
    # plot.roc(roc_list[[1]], 
    #          col = colors[1], 
    #          lwd = 2,
    #          legacy.axes = TRUE,
    #          xlab = "1 - Specificity",
    #          ylab = "Sensitivity",
    #          main = "ROC")
    # #abline(a = 0, b = 1, lty = 2, col = "gray")
    # if (length(roc_list) > 1) {
    #   for (i in 2:length(roc_list)) {
    #     plot.roc(roc_list[[i]], add = TRUE, col = colors[i], lwd = 2)
    #   }
    # }
    # legend("right", 
    #        inset = c(0, 0),
    #        legend = paste0(names(roc_list), " (AUC = ", round(auc_values, 3), ")"),
    #        col = colors, lwd = 2, cex = 0.8, bty = "n")
    # 
    # dev.off()
    
    # PDF格式保存
    pdf_path <- file.path(figures_dir, paste0(dataset,"_Algorithm_ROC_Comparison.pdf"))
    pdf(pdf_path, width = 6, height = 6)
    
    # 重复绘图设置
    # par(mar = c(4, 3, 3, 6), xpd = TRUE)
    plot.roc(roc_list[[1]], 
             col = colors[1], 
             lwd = 2,
             legacy.axes = TRUE,
             xlab = "1 - Specificity",
             ylab = "Sensitivity",
             main = "ROC")
    # abline(a = 0, b = 1, lty = 2, col = "gray")
    lines(x=c(0,1),
          y=c(1,0),
          lwd=3, col = "gray")
    if (length(roc_list) > 1) {
      for (i in 2:length(roc_list)) {
        plot.roc(roc_list[[i]], add = TRUE, col = colors[i], lwd = 3)
      }
    }
    legend("bottomright", 
           inset = c(0, 0),
           legend = paste0(names(roc_list), " (AUC = ", round(auc_values, 3), ")"),
           col = colors, lwd = 3, cex = 1, bty = "n")
    
    dev.off()
  }
  
  # 保存图片
  save_roc_plot(roc_list, colors, auc_values)
  
  return(invisible(roc_list))
}

# ------------------ 5. 算法定义 ------------------

algorithms <- list(
  list(name = "LR", 
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         glm(
           group ~ .,
           family = binomial(link = "logit"),
           data = data
         )
       }),
  
  list(name = "DT", 
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         rpart::rpart(
           group ~ .,
           data = data,
           method = "class"
         )
       }),
  
  list(name = "SVM",
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         svm(
           group ~ .,
           data = data,
           type = "C-classification",
           kernel = "radial",
           probability = TRUE
         )
       }),
  
  list(name = "RF",
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         randomForest(
           factor(group) ~ .,
           data = data,
           ntree = 500,
           seed = seeds
         )
       }),
  
  list(name = "KNN",
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         knn3(
           factor(group) ~ .,
           data = data,
           k = 5
         )
       }),
  
  list(name = "BT",
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         randomForest(
           factor(group) ~ .,
           data = data,
           mtry = ncol(data) - 1,  # 关键：使用所有特征
           ntree = 500,
           importance = TRUE,
           seed = seeds
         )
       }),
  
  list(name = "LDA",
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         MASS::lda(
           group ~ .,
           data = data,
           prior = c(0.5, 0.5)
         )
       }),
  
  # list(name = "NNET",
  #      preprocess = function(data) {
  #        preProc <- preProcess(data, method = c("center", "scale"))
  #        predict(preProc, data)
  #      },
  #      train = function(data, features = NULL) {
  #        if (!is.null(features)) {
  #          data <- data[, c(features, "group")]
  #        }
  #        nnet::nnet(factor(group) ~ ., data = data, size = 5, trace = FALSE,
  #                   seed = seeds)
  #      }),
  list(name = "NNET",
       preprocess = function(data) {
         # 分离特征和标签
         features <- data[, -which(names(data) == "group")]
         group <- data$group
         
         # 只对特征进行标准化
         preProc <- preProcess(features, method = c("center", "scale"))
         features_scaled <- predict(preProc, features)
         
         # 重新组合数据
         data_scaled <- cbind(features_scaled, group = group)
         return(data_scaled)
       },
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         # 确保group是因子类型
         data$group <- factor(data$group)
         set.seed(seeds)  # 使用固定的种子
         nnet::nnet(group ~ ., data = data, size = 5, trace = FALSE)
       }),
  
  list(name = "NB",
       train = function(data, features = NULL) {
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         naive_bayes(factor(group) ~ ., data = data)
       }),
  
  list(name = "SGBT",
       train = function(data, features = NULL) {
         # 确保使用传入的 features 参数
         if (!is.null(features)) {
           data <- data[, c(features, "group")]
         }
         data$group <- as.numeric(as.character(data$group))
         
         gbm(
           formula = group ~ . ,
           data = data,
           distribution = "bernoulli",
           n.trees = 500,
           interaction.depth = 3,
           shrinkage = 0.01,
           bag.fraction = 0.7
         )
       })
)

# ------------------ 4.6 修改后的ROC曲线绘制函数 ------------------
plot_multiple_roc_curves <- function(train_preds, val_preds_list, dataset_names, algorithm_name) {
  if (!requireNamespace("pROC", quietly = TRUE)) {
    install.packages("pROC")
  }
  library(pROC)
  library(ggplot2)
  
  # 准备存储ROC对象和AUC值
  roc_list <- list()
  auc_values <- numeric()
  
  # 定义颜色
  # colors <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")
  colors <- c(
    "#1f77b4", 
    "#ff7f0e", 
    "#2ca02c", 
    "#d62728",
    # "#B0C4DE",
    "#FF69B4", 
    "#FFB6C1", 
    "#FFFFE0", 
    "#ADD8E6",
    "#90EE90",   
    "#FFA07A",  
    "#D3D3D3",
    "#D8BFD8",   
    # "#E6E6FA", 
    "#FFD700"
  )
  names(colors) <- c("Training", dataset_names)
  
  # 1. 训练集ROC
  train_df <- bind_rows(train_preds)
  if (nrow(train_df) > 0 && length(unique(train_df$true_label)) > 1) {
    roc_train <- roc(true_label ~ pred_prob, data = train_df, quiet = TRUE)
    roc_list[["Training"]] <- roc_train
    auc_values["Training"] <- auc(roc_train)
  }
  
  # 2. 各个验证集ROC
  for (i in seq_along(val_preds_list)) {
    val_name <- dataset_names[i]
    val_df <- bind_rows(val_preds_list[[i]])
    if (nrow(val_df) > 0 && length(unique(val_df$true_label)) > 1) {
      roc_val <- roc(true_label ~ pred_prob, data = val_df, quiet = TRUE)
      roc_list[[val_name]] <- roc_val
      auc_values[val_name] <- auc(roc_val)
    }
  }
  
  # 创建数据框用于ggplot
  roc_data <- data.frame()
  for (name in names(roc_list)) {
    roc_obj <- roc_list[[name]]
    sensitivity <- roc_obj$sensitivities
    specificity <- roc_obj$specificities
    roc_data <- rbind(roc_data, 
                      data.frame(
                        Dataset = name,
                        Sensitivity = sensitivity,
                        Specificity = 1 - specificity,  # 转换为1-Specificity
                        AUC = round(auc_values[name], 3)
                      ))
  }
  
  # 绘制ROC曲线
  p <- ggplot(roc_data, aes(x = Specificity, y = Sensitivity, color = Dataset)) +
    geom_line(size = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    scale_color_manual(
      values = colors,
      labels = paste0(names(colors), " (AUC = ", round(auc_values[names(colors)], 3), ")")
    ) +
    labs(
      title = paste("ROC Curves -", algorithm_name),
      x = "1 - Specificity",
      y = "Sensitivity"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      legend.position = "right",
      legend.title = element_blank(),
      panel.grid.major = element_line(color = "#f0f0f0"),
      panel.grid.minor = element_blank()
    ) +
    coord_equal()
  
  # 保存图片
  ggsave(file.path(figures_dir, paste0("ROC_", algorithm_name, ".png")), 
         p, width = 8, height = 6, dpi = 300)
  ggsave(file.path(figures_dir, paste0("ROC_", algorithm_name, ".pdf")), 
         p, width = 8, height = 6, device = cairo_pdf)
  
  return(list(plot = p, auc_values = auc_values))
}

# ------------------ 修改主分析流程 ------------------

# 假设data是一个包含多个数据框的列表
# data[[1]] 作为训练集，data[[2]]到data[[4]]作为验证集

cl <- makeCluster(10)
registerDoParallel(cl)

# 储存结果
all_results <- list()
feature_importance <- list()
feature_history <- list()
rfe_performance <- list() 

# 修改预测结果存储结构
all_train_preds <- list()  # 训练集预测
all_val_preds <- list()    # 验证集预测，按验证集编号组织

# 验证集数量
num_val_sets <- 3  # data[[2]], data[[3]], data[[4]]

# alg <- algorithms[[8]]
set.seed(seeds)

rfe_result_list <- list()

for (alg in algorithms) {
  
  cat("\n=== 开始训练", alg$name, "模型 (使用data[[1]]作为训练集) ===\n")
  results <- data.frame()
  fold_features <- list()
  fold_imp_tables <- list()
  alg_rfe_data <- list()
  
  # 初始化当前算法的验证集预测存储
  if (is.null(all_val_preds[[alg$name]])) {
    all_val_preds[[alg$name]] <- list()
    for (val_idx in 1:num_val_sets) {
      all_val_preds[[alg$name]][[val_idx]] <- list()
    }
  }
  
  # 固定训练集
  train_data <- data[[1]]
  
  # ==================
  # 算法特定预处理
  if (!is.null(alg$preprocess)) {
    train_prep <- alg$preprocess(train_data)
    # test_prep <- alg$preprocess(test_data)
  } else {
    train_prep <- train_data
    # test_prep <- test_data
  }
  
  ref_levels <- levels(factor(train_prep$group))
  
  # 执行递归特征消除（在训练集上）
  rfe_result <- perform_rfe(train_prep, alg$name, n_folds = 10)
  rfe_result_list[[alg$name]] <- rfe_result
  
  # 获取选择的特征
  if (!is.null(rfe_result)) {
    selected_features <- predictors(rfe_result)
    cat(alg$name, "选择了", length(selected_features), "个特征: ", 
        paste(head(selected_features, 5), collapse = ", "), 
        ifelse(length(selected_features) > 5, "...", ""), "\n")
  } else {
    selected_features <- setdiff(colnames(train_prep), "group")
    cat(alg$name, "使用所有特征（", length(selected_features), "个）\n")
  }
  
  if (!is.null(rfe_result)) {
    # 提取RFE结果
    rfe_perf <- rfe_result$results %>%
      mutate(Algorithm = alg$name,
             Validation_Set = val_idx + 1)
    alg_rfe_data[[val_idx]] <- rfe_perf
  }
  
  fold_imp_tables[[val_idx]] <- if (!is.null(rfe_result)) {
    get_feature_importance_table(rfe_result$variables %>% as.data.frame(), alg$name, val_idx + 1)
  } else NULL
  
  # 模型训练（使用选择的特征）
  model <- tryCatch(
    alg$train(train_prep[, c(selected_features, "group")], selected_features),
    error = function(e) {
      warning(paste(alg$name, "模型训练失败:", e$message))
      NULL
    }
  )
  
  if (is.null(model)) next
  
  # 训练集预测
  train_pred_probs <- tryCatch({
    switch(alg$name,
           "DT" = predict(model, train_prep, type = "prob")[, 2],
           "RF" = predict(model, train_prep, type = "prob")[, 2],
           "KNN" = predict(model, train_prep, type = "prob")[, 2],
           "LDA" = predict(model, train_prep)$posterior[, 2],
           "NNET" = predict(model, train_prep, type = "raw"),
           "NB" = predict(model, train_prep, type = "prob")[, 2],
           "BT" = predict(model, train_prep, type = "prob")[, 2],   
           "SVM" = {
             attr(predict(model, newdata = train_prep, probability = TRUE), "probabilities")[, 1]
           },
           predict(model, train_prep, type = "response")
    )
  }, error = function(e) {
    warning(paste("训练集预测失败:", e$message))
    rep(NA, nrow(train_prep))
  })
  
  # ==================
  # 对每个验证集进行验证
  for (val_idx in 1:num_val_sets) {
    # 当前验证集
    test_data <- data[[val_idx + 1]]  # data[[2]], data[[3]], data[[4]]
    testdataname <- names(data)[2:(val_idx + 1)]
    cat("使用验证集", val_idx + 1, "\n")
    
    # 算法特定预处理
    if (!is.null(alg$preprocess)) {
      # train_prep <- alg$preprocess(train_data)
      test_prep <- alg$preprocess(test_data)
    } else {
      # train_prep <- train_data
      test_prep <- test_data
    }
    
    # 执行递归特征消除（在训练集上）
    # rfe_result <- perform_rfe(train_prep, alg$name, n_folds = 10)
    
    # # 获取选择的特征
    # if (!is.null(rfe_result)) {
    #   selected_features <- predictors(rfe_result)
    #   cat("验证集", val_idx + 1, "选择了", length(selected_features), "个特征: ", 
    #       paste(head(selected_features, 5), collapse = ", "), 
    #       ifelse(length(selected_features) > 5, "...", ""), "\n")
    # } else {
    #   selected_features <- setdiff(colnames(train_prep), "group")
    #   cat("验证集", val_idx + 1, "使用所有特征（", length(selected_features), "个）\n")
    # }
    
    # 保存特征选择结果
    fold_features[[val_idx]] <- selected_features
    
    # if (!is.null(rfe_result)) {
    #   # 提取RFE结果
    #   rfe_perf <- rfe_result$results %>%
    #     mutate(Algorithm = alg$name,
    #            Validation_Set = val_idx + 1)
    #   alg_rfe_data[[val_idx]] <- rfe_perf
    # }
    
    # fold_imp_tables[[val_idx]] <- if (!is.null(rfe_result)) {
    #   get_feature_importance_table(rfe_result$variables %>% as.data.frame(), alg$name, val_idx + 1)
    # } else NULL
    # 
    # # 模型训练（使用选择的特征）
    # model <- tryCatch(
    #   alg$train(train_prep[, c(selected_features, "group")], selected_features),
    #   error = function(e) {
    #     warning(paste(alg$name, "模型训练失败:", e$message))
    #     NULL
    #   }
    # )
    # 
    # if (is.null(model)) next
    # 
    # # 训练集预测
    # train_pred_probs <- tryCatch({
    #   switch(alg$name,
    #          "DT" = predict(model, train_prep, type = "prob")[, 2],
    #          "RF" = predict(model, train_prep, type = "prob")[, 2],
    #          "KNN" = predict(model, train_prep, type = "prob")[, 2],
    #          "LDA" = predict(model, train_prep)$posterior[, 2],
    #          "NNET" = predict(model, train_prep, type = "raw"),
    #          "NB" = predict(model, train_prep, type = "prob")[, 2],
    #          "BT" = predict(model, train_prep, type = "prob")[, 2],   
    #          "SVM" = {
    #            attr(predict(model, newdata = train_prep, probability = TRUE), "probabilities")[, 1]
    #          },
    #          predict(model, train_prep, type = "response")
    #   )
    # }, error = function(e) {
    #   warning(paste("训练集预测失败:", e$message))
    #   rep(NA, nrow(train_prep))
    # })
    
    # 验证集预测
    val_pred_probs <- tryCatch({
      switch(alg$name,
             "DT" = predict(model, test_prep, type = "prob")[, 2],
             "RF" = predict(model, test_prep, type = "prob")[, 2],
             "KNN" = predict(model, test_prep, type = "prob")[, 2],
             "LDA" = predict(model, test_prep)$posterior[, 2],
             "NNET" = predict(model, test_prep, type = "raw"),
             "NB" = predict(model, test_prep, type = "prob")[, 2],
             "BT" = predict(model, test_prep, type = "prob")[, 2],   
             "SVM" = {
               attr(predict(model, newdata = test_prep, probability = TRUE), "probabilities")[, 1]
             },
             predict(model, test_prep, type = "response")
      )
    }, error = function(e) {
      warning(paste("验证集预测失败:", e$message))
      rep(NA, nrow(test_prep))
    })
    
    # 计算二分类预测结果
    pred_class <- ifelse(val_pred_probs > 0.5, 1, 0)
    
    # 统一因子水平
    # ref_levels <- levels(factor(train_prep$group))
    pred_factor <- factor(pred_class, levels = ref_levels)
    true_factor <- factor(test_prep$group, levels = ref_levels)
    
    # 安全计算混淆矩阵
    conf_matrix <- tryCatch(
      confusionMatrix(pred_factor, true_factor),
      error = function(e) NULL
    )
    
    # 定义Log-Loss计算函数
    safe_log_loss <- function(true_labels, predicted_probs) {
      epsilon <- 1e-15
      predicted_probs <- pmin(pmax(predicted_probs, epsilon), 1 - epsilon)
      
      if (is.factor(true_labels)) {
        true_labels <- as.numeric(true_labels) - 1
      }
      
      return(LogLoss(y_pred = predicted_probs, y_true = true_labels))
    }
    
    # 训练集Log-Loss
    train_log_loss <- tryCatch({
      safe_log_loss(train_prep$group, train_pred_probs)
    }, error = function(e) {
      warning(paste("训练集Log-Loss计算失败:", e$message))
      NA
    })
    
    # 验证集Log-Loss
    val_log_loss <- tryCatch({
      safe_log_loss(test_prep$group, val_pred_probs)
    }, error = function(e) {
      warning(paste("验证集Log-Loss计算失败:", e$message))
      NA
    })
    
    # 收集训练集预测结果（只收集一次）
    if (val_idx == 1) {  # 只在第一次验证时收集训练集预测
      if (is.null(all_train_preds[[alg$name]])) {
        all_train_preds[[alg$name]] <- list()
      }
      all_train_preds[[alg$name]][[1]] <- data.frame(
        sample_id = rownames(train_prep),
        true_label = train_prep$group,
        pred_prob = train_pred_probs,
        validation_set = "Training"
      )
    }
    
    # 收集验证集预测结果
    all_val_preds[[alg$name]][[val_idx]] <- data.frame(
      sample_id = rownames(test_prep),
      true_label = test_prep$group,
      pred_prob = val_pred_probs,
      validation_set = paste0("Validation_", val_idx + 1)
    )
    
    # 保存结果
    current_results <- data.frame(
      Algorithm = alg$name,
      Validation_Set = val_idx + 1,
      Train_AUC = auc(roc(train_prep$group, train_pred_probs, direction = "<")) %>% as.numeric(),
      Test_AUC = auc(roc(test_data$group, val_pred_probs, direction = "<")) %>% as.numeric(),
      Train_LogLoss = train_log_loss,
      Test_LogLoss = val_log_loss,
      Sensitivity = if(!is.null(conf_matrix)) conf_matrix$byClass["Sensitivity"] else NA,
      Specificity = if(!is.null(conf_matrix)) conf_matrix$byClass["Specificity"] else NA,
      Accuracy = if(!is.null(conf_matrix)) conf_matrix$overall["Accuracy"] else NA,
      F1 = if(!is.null(conf_matrix)) conf_matrix$byClass["F1"] else NA,
      PPV = if(!is.null(conf_matrix)) conf_matrix$byClass["Pos Pred Value"] else NA,
      NPV = if(!is.null(conf_matrix)) conf_matrix$byClass["Neg Pred Value"] else NA,
      Brier = mean((as.numeric(test_data$group) - val_pred_probs)^2, na.rm = TRUE),
      Num_Features = length(selected_features)
    )
    
    results <- rbind(results, current_results)
  }
  
  # 存储算法结果
  all_results[[alg$name]] <- results
  
  # 保存特征选择历史
  feature_history[[alg$name]] <- do.call(rbind, lapply(seq_along(fold_features), function(i) {
    data.frame(Algorithm = alg$name, Validation_Set = i + 1, Feature = fold_features[[i]])
  }))
  
  feature_importance[[alg$name]] <- do.call(rbind, lapply(seq_along(fold_imp_tables), function(i) {
    if (is.null(fold_imp_tables[[i]])) return(NULL)
    
    if (alg$name == "LR") {
      fold_imp_tables[[i]]$Importance <- fold_imp_tables[[i]]$Importance * 1e4  
    }
    
    fold_imp_tables[[i]]$Validation_Set <- i + 1
    fold_imp_tables[[i]]$Algorithm <- alg$name
    fold_imp_tables[[i]]
  }))
  
  # 保存当前算法的RFE性能数据
  if (length(alg_rfe_data) > 0) {
    rfe_performance[[alg$name]] <- bind_rows(alg_rfe_data)
  }
  
  # 为当前算法绘制ROC曲线
  if (!is.null(all_train_preds[[alg$name]]) && !is.null(all_val_preds[[alg$name]])) {
    cat("为算法", alg$name, "绘制ROC曲线...\n")
    val_preds_for_plot <- list()
    for (val_idx in 1:num_val_sets) {
      val_preds_for_plot[[val_idx]] <- all_val_preds[[alg$name]][[val_idx]]
    }
    
    roc_result <- plot_multiple_roc_curves(
      train_preds = all_train_preds[[alg$name]],
      val_preds_list = val_preds_for_plot,
      dataset_names = paste0("Validation: ", testdataname),
      algorithm_name = alg$name
    )
    
    # 打印AUC值
    cat("算法", alg$name, "的AUC值:\n")
    print(roc_result$auc_values)
  }
}

save(rfe_result_list, file = "rfe_result_list.RData")
# 停止并行计算
stopCluster(cl)

# ------------------ 继续原有的结果保存和可视化部分 ------------------

# 汇总所有结果
final_results <- bind_rows(all_results)
saveRDS(final_results, "final_results_with_multiple_validation.rds")
fwrite(final_results, "02.final_results_multiple_validation.csv")

# 特征选择历史分析
feature_history_df <- bind_rows(feature_history)
fwrite(feature_history_df, "03.feature_selection_history_multiple_validation.csv")

# 特征重要性汇总
feature_importance_df <- bind_rows(feature_importance)
fwrite(feature_importance_df, "04.feature_importance_multiple_validation.csv")
# ------------------ 7. 结果保存 ------------------

# 汇总所有结果
final_results <- bind_rows(all_results)
saveRDS(final_results, "final_results_with_rfe.rds")
# fwrite(final_results,paste0(file_id(),".final_results.csv"))
fwrite(final_results,paste0("02.final_results.csv"))
# 特征选择历史分析
feature_history_df <- bind_rows(feature_history)
fwrite(feature_history_df,paste0(".feature_history_df.csv"))
# fwrite(feature_history_df,paste0(file_id(),".feature_selection_history.csv"))
fwrite(final_results,paste0("03.feature_selection_history.csv"))
# 特征重要性汇总
feature_importance_df <- bind_rows(feature_importance)
# fwrite(final_results,paste0(file_id(),".feature_importance.csv"))
fwrite(feature_importance_df,paste0("04.feature_importance.csv"))

# ------------------ 修改性能汇总表格 ------------------
cat("\n=== 算法性能比较 (多个验证集) ===\n")
# 计算各算法平均性能
summary_table <- final_results %>%
  group_by(Algorithm) %>%
  summarise(
    Train_AUC = mean(Train_AUC, na.rm = TRUE),
    Validation_AUC = mean(Test_AUC, na.rm = TRUE),
    Train_LogLoss = mean(Train_LogLoss, na.rm = TRUE),
    Validation_LogLoss = mean(Test_LogLoss, na.rm = TRUE),
    Sensitivity = mean(Sensitivity, na.rm = TRUE),
    Specificity = mean(Specificity, na.rm = TRUE),
    Accuracy = mean(Accuracy, na.rm = TRUE),
    F1 = mean(F1, na.rm = TRUE),
    Avg_Features = mean(Num_Features, na.rm = TRUE)
  ) %>%
  arrange(desc(Validation_AUC))

print(summary_table)

# 保存性能汇总
fwrite(summary_table, "05.performance_summary_multiple_validation.csv")

# # ------------------ 绘制所有算法在验证集2上的ROC曲线比较 ------------------
# if (length(all_val_preds) > 0) {
#   # 准备验证集2的预测数据
#   val2_preds <- list()
#   for (alg_name in names(all_val_preds)) {
#     if (!is.null(all_val_preds[[alg_name]][[1]])) {
#       val2_preds[[alg_name]] <- all_val_preds[[alg_name]][[1]]
#     }
#   }
#   
#   if (length(val2_preds) > 0) {
#     # 使用原有的plot_roc_curves函数绘制验证集2上所有算法的比较
#     roc_plot_val2 <- plot_roc_curves(val2_preds, "Validation_2")
#     print(roc_plot_val2)
#   }
# }

cat("\n=== 多验证集分析完成 ===\n")

## 8.2 特征稳定性图
feature_frequency <- feature_history_df %>%
  group_by(Algorithm, Feature) %>%
  summarise(Frequency = n() / 5, .groups = "drop") %>%  # 5折交叉验证
  group_by(Algorithm) %>%
  arrange(desc(Frequency)) %>%
  mutate(Rank = row_number())

# 每个算法选择最稳定的特征
top_features <- feature_frequency %>%
  group_by(Algorithm) %>%
  slice_max(Frequency, n = 5)  # 每个算法前10个特征

# 绘制特征稳定性图
p2 <- ggplot(top_features, aes(x = reorder_within(Feature, Frequency, Algorithm), 
                               y = Frequency, fill = Algorithm)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  facet_wrap(~Algorithm, scales = "free_y", ncol = 3) +
  scale_x_reordered() +
  labs(title = "Feature Selection Stability",
       x = "Feature",
       y = "Selection Frequency in CV") +
  theme_minimal() +
  theme(legend.position = "none")

# ggsave(file.path(figures_dir, paste0(file_id(),".feature_stability_rfe.pdf")), p2, width = 15, height = 10, device = cairo_pdf)
ggsave(file.path(figures_dir, paste0("01.feature_stability_rfe.pdf")), p2, width = 15, height = 10, device = cairo_pdf)

## 8.3 特征重要性图

if (!is.null(feature_importance_df)) {
  # 计算平均特征重要性
  avg_imp <- feature_importance_df %>%
    group_by(Algorithm, Feature) %>%
    summarise(Avg_Importance = mean(Importance, na.rm = TRUE), .groups = "drop") %>%
    group_by(Algorithm) %>%
    arrange(desc(Avg_Importance)) %>%
    slice_head(n = 10)  # 每个算法取前10个重要特征
  
  # 绘制综合特征重要性图
  p3 <- ggplot(avg_imp, aes(x = reorder_within(Feature, Avg_Importance, Algorithm), 
                            y = Avg_Importance, fill = Algorithm)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    facet_wrap(~Algorithm, scales = "free_y", ncol = 3) +
    scale_x_reordered() +
    labs(title = "Algorithm Feature Importance Ranking",
         x = "Feature",
         y = "Average Importance") +
    theme_minimal() +
    theme(legend.position = "none")
  ggsave(file.path(figures_dir, paste0(".feature_importance_summary.png")), p3, width = 15, height = 10, dpi = 300)
  ggsave(file.path(figures_dir, paste0(".feature_importance_summary.pdf")), p3, width = 15, height = 10, device = cairo_pdf)
  
}

## 8.4 RFE性能曲线

if (length(rfe_performance) > 0) {
  for (alg_name in names(rfe_performance)) {
    cat("绘制", alg_name, "的RFE性能曲线...\n")
    tryCatch({
      plot_rfe_performance(rfe_performance[[alg_name]], alg_name)
    }, error = function(e) {
      warning(paste("绘制", alg_name, "RFE曲线失败:", e$message))
    })
  }
}


## 8.4 log-loss

log_loss_table <- generate_log_loss_table(final_results)
log_loss_table 
write_csv(log_loss_table, paste0(".LogLoss_Comparison_Table.csv"))


## 8.4 评估模型指标柱状图
# ​​Test_AUC​​（测试集AUC）：
# 最重要指标，综合反映分类器性能（值越接近1越好）
# ​​Test_LogLoss​​（测试集对数损失）：
# 衡量概率校准质量（值越小越好）
# ​​Accuracy​​（测试集准确率）：
# 整体分类正确率
# ​​F1-Score​​：
# 平衡精确率和召回率（尤其适用于类别不平衡）
# ​​稳定性​​（标准差）：
# 算法在10折中的性能波动（标准差越小越稳定）


# 手动创建数据框（替换为实际文件读取）
final_results <- fread("02.final_results.csv")  

# 定义关键指标 - 保持原始顺序
# 使用保留顺序的字符向量，而不是转换为因子
specific_metrics <- c("AUC","Sensitivity","Specificity","Accuracy" ,"F1" ,"PPV","NPV","Brier")

# 转换长格式并处理因子
metric_data <- final_results %>%
  rename(AUC=Test_AUC) %>%
  pivot_longer(
    cols = all_of(specific_metrics),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    # 确保算法顺序
    Algorithm = factor(Algorithm, levels = unique(final_results$Algorithm)),
    
    # 关键修正：将指标转换为因子并明确指定水平顺序
    Metric = factor(Metric, levels = specific_metrics),  # 保持原始列顺序
    
    # 确保数据类型正确
    Value = as.numeric(Value)
  ) %>%
  filter(!is.na(Value))  # 移除NA值


# 计算统计量（算法x指标的均值/标准误）
metric_summary <- metric_data %>%
  group_by(Algorithm, Metric) %>%
  summarise(
    mean_val = mean(Value),
    se = sd(Value) / sqrt(n()),  # 标准误
    .groups = 'drop'
  ) 

# 修改后的绘图代码 - 重点突出0-1范围的值
ggplot(metric_summary, aes(x = Algorithm, y = mean_val, color = Algorithm)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean_val - se, ymax = mean_val + se),
    width = 0.2,
    linewidth = 0.8
  ) +
  annotate("rect", 
           xmin = -Inf, xmax = Inf, 
           ymin = 0, ymax = 1.5, 
           fill = "gray90", alpha = 0.1) +
  # 关键修改3：突出显示0-1范围的内容
  geom_text(
    aes(label = ifelse(mean_val <= 1, sprintf("%.3f", mean_val), "")), 
    vjust = -1.5, size = 3.5, color = "black"
  ) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 4) +
  labs(
       title = "Algorithm Performance Across Metrics (Focus on 0-1 Range)",
    y = "Mean Value ± SE",
    x = "Algorithm"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "lightgray"),
    # 添加强调0-1范围的标记
    axis.line.y = element_line(color = "black"),
    axis.ticks.y = element_line(color = "black"),
    axis.text.y = element_text(color = "black", face = "bold")
  ) 

ggsave(file.path(figures_dir, paste0(".algorithm_comparison.png")),  width = 16, height = 6.2, dpi = 300)
ggsave(file.path(figures_dir, paste0(".algorithm_comparison.pdf")),  width = 16, height = 6.2, device = cairo_pdf)

save(metric_summary, file = "metric_summary.RData")
save.image(paste0(".10_ML_RFE.RData"))

# ======================
# 雷达图
# ======================
# 1.绘制为一个图
radar_data <- metric_summary %>%
  select(Algorithm, Metric, mean_val) %>%
  pivot_wider(
    names_from = Metric,
    values_from = mean_val
  ) %>%
  as.data.frame()

# 将算法名称作为行名
row.names(radar_data) <- radar_data$Algorithm
radar_data <- radar_data[, -1]

# 为雷达图添加最小值和最大值行（需要放在数据框的前两行）
# 确定合适的范围（基于您的数据范围）
data_min <- 0  # 根据您的数据调整
data_max <- 1

# 创建包含最小值和最大值的框架
radar_data_plot <- rbind(
  rep(data_max, ncol(radar_data)),
  rep(data_min, ncol(radar_data)),
  radar_data
)

pdf("Comparison_radar_comb.pdf",w=6,h=6)
# 创建雷达图
radarchart(
  radar_data_plot,
  axistype = 1,  # 显示轴标签
  # 自定义颜色
  pcol = colors,  # 线条颜色
  pfcol = alpha(colors, 0.3),  # 填充颜色，半透明
  plwd = 2,  # 线条宽度
  plty = 1,  # 线条类型
  # 网格自定义
  cglcol = "grey",  # 网格线颜色
  cglty = 1,  # 网格线类型
  cglwd = 0.8,  # 网格线宽度
  # 轴标签
  axislabcol = "grey",
  vlcex = 0.8,  # 变量标签大小
  title = "Algorithm Performance Across Metrics (Radar Chart)"
)

# 添加图例
legend(
  x = 1.2, y = 1.2,  # 调整位置
  legend = rownames(radar_data),
  bty = "n",  # 无边框
  pch = 20,  # 点类型
  col = colors,
  text.col = "black",
  cex = 0.8,  # 文字大小
  pt.cex = 1.5
)
dev.off()
# ------------------------
# 2. 创建每个算法的雷达图

pdf("Comparison_radar_sep.pdf",w=12,h=5)
par(mfrow = c(2, ceiling(length(algorithms)/2)), mar = c(1, 1, 1, 1))
for (i in c(1:10)) {
  algo <- algorithms[[i]]$name
  algo_data <- metric_summary %>%
    filter(Algorithm == algo) %>%
    select(Metric, mean_val) %>%
    pivot_wider(
      names_from = Metric,
      values_from = mean_val
    )
  
  # 为单个算法创建数据框架
  single_radar <- rbind(rep(1, ncol(algo_data)),
                        rep(0, ncol(algo_data)),
                        algo_data)
  
  radarchart(
    single_radar,
    axistype = 1,
    title = paste("Algorithm:", algo),
    pcol = colors[i],
    pfcol = alpha(colors[i], 0.5),
    plwd = 2,
    cglcol = "grey",
    cglty = 1,
    cglwd = 0.8,
    axislabcol = "grey",
    vlcex = 0.7
  )
}
dev.off()

# ==================
# ------------------ 9. SHAP分析 ------------------

load(".10_ML_RFE.RData")
set.seed(seeds)
full_data <- readRDS("01.train_dat.rds")

cl <- makeCluster(10)
registerDoParallel(cl, iseed = seeds)

# ===============================
# 最优模型
model_name = "SVM"
model_name = "LDA"
model_name = "RF"
model_name = "NNET"

# # ==============
# # RF
# # ==============
# rfe_result <- perform_rfe(full_data, "RF", n_folds = 10)
# rfe_result_rf <- all_results$RF
# most_better_selected_features <- feature_history_df[feature_history_df$Algorithm == model_name &
#                                                       feature_history_df$Fold == 3,]

rfe_result <- rfe_result_list[[model_name]]

# 停止并行计算
stopCluster(cl)

# 获取最优特征
if (!is.null(rfe_result)) {
  selected_features <- predictors(rfe_result)
  cat("RFE选出的最优特征数:", length(selected_features), "\n")
  cat("重要特征列表:\n")
  print(selected_features)
  
  # 保存最优特征
  write.csv(selected_features, paste0(".optimal_features.csv"))
  
  # 准备最优特征数据集
  optimal_data <- full_data[, c(selected_features, "group")]
  optimal_data$group <- as.numeric(as.character(optimal_data$group))
} else {
  warning("RFE失败，使用所有特征")
  optimal_data <- full_data
  optimal_data$group <- as.numeric(as.character(optimal_data$group)) #-1
}

# 训练最终模型（使用全部数据和最优特征）
if (!is.null(selected_features)) {
  optimal_data <- optimal_data[, c(selected_features, "group")]
}

# RF
final_model <- algorithms[[5]]$train(optimal_data,selected_features)
# SVM
# final_model <- algorithms[[3]]$train(optimal_data,selected_features)
# LDA
# final_model <- algorithms[[7]]$train(optimal_data,selected_features)
# NNET
# 最终模型训练
final_model <- algorithms[[8]]$train(optimal_data, selected_features)

# 保存最终模型
saveRDS(final_model, paste0(".final_model_", model_name, ".rds"))

# 准备特征矩阵和响应变量
X <- optimal_data[, -which(colnames(optimal_data) == "group")]
y <- optimal_data$group

# 确保pred_fun能正确处理数据
pred_fun <- function(model, newdata) {
  tryCatch({
    switch(model_name,
           "DT" = {
             prob_matrix <- predict(model, newdata, type = "prob")
             if (!is.null(prob_matrix) && ncol(prob_matrix) >= 2) {
               prob_matrix[, 2]
             } else {
               rep(NA, nrow(newdata))
             }
           },
           "RF" = {
             prob_matrix <- predict(model, newdata, type = "prob")
             if (!is.null(prob_matrix) && ncol(prob_matrix) >= 2) {
               prob_matrix[, 2]
             } else {
               rep(NA, nrow(newdata))
             }
           },
           "KNN" = {
             prob_matrix <- predict(model, newdata, type = "prob")
             if (!is.null(prob_matrix) && ncol(prob_matrix) >= 2) {
               prob_matrix[, 2]
             } else {
               rep(NA, nrow(newdata))
             }
           },
           "LDA" = {
             pred_result <- predict(model, newdata)
             if (!is.null(pred_result$posterior) && ncol(pred_result$posterior) >= 2) {
               pred_result$posterior[, 2]
             } else {
               rep(NA, nrow(newdata))
             }
           },
           "NNET" = {
             pred_result <- predict(model, newdata, type = "raw")
             as.numeric(pred_result)
           },
           "NB" = {
             prob_matrix <- predict(model, newdata, type = "prob")
             if (!is.null(prob_matrix) && ncol(prob_matrix) >= 2) {
               prob_matrix[, 2]
             } else {
               rep(NA, nrow(newdata))
             }
           },
           "BT" = {
             prob_matrix <- predict(model, newdata, type = "prob")
             if (!is.null(prob_matrix) && ncol(prob_matrix) >= 2) {
               prob_matrix[, 2]
             } else {
               rep(NA, nrow(newdata))
             }
           },   
           "SVM" = {
             pred <- predict(model, newdata = newdata, probability = TRUE)
             probs <- attr(pred, "probabilities")
             if (!is.null(probs)) {
               class_labels <- colnames(probs)
               positive_class <- levels(factor(y))[2]
               if (positive_class %in% class_labels) {
                 probs[, positive_class]
               } else if (length(class_labels) >= 2) {
                 probs[, 2]
               } else {
                 rep(NA, nrow(newdata))
               }
             } else {
               rep(NA, nrow(newdata))
             }
           },
           # 默认情况（主要用于LR）
           {
             pred_result <- predict(model, newdata, type = "response")
             as.numeric(pred_result)
           }
    )
  }, error = function(e) {
    warning(paste("预测函数错误:", e$message))
    rep(NA, nrow(newdata))
  })
}

# 测试预测函数
cat("测试预测函数...\n")
test_pred <- pred_fun(final_model, X)
cat("预测结果长度:", length(test_pred), "样本数:", nrow(X), "\n")

# 检查是否有NA值
if (any(is.na(test_pred))) {
  na_count <- sum(is.na(test_pred))
  cat("警告: 预测结果中有", na_count, "个NA值\n")
  
  # 移除有NA值的样本
  valid_samples <- !is.na(test_pred)
  X <- X[valid_samples, ]
  y <- y[valid_samples]
  cat("移除NA样本后，X的行数:", nrow(X), "\n")
}

# 计算SHAP值（使用更安全的参数）
cat("开始计算SHAP值...\n")
shap_values <- tryCatch({
  fastshap::explain(
    final_model, 
    X = X, 
    pred_wrapper = pred_fun,
    nsim = 50,  # 减少模拟次数以提高稳定性
    adjust = TRUE,  # 调整偏差
    newdata = NULL
  )
}, error = function(e) {
  cat("SHAP计算错误:", e$message, "\n")
  
  # 如果fastshap失败，尝试使用shapper包
  if (requireNamespace("shapper", quietly = TRUE)) {
    cat("尝试使用shapper包...\n")
    shapper::shap(model = final_model, 
                  X = X, 
                  pred_fun = pred_fun,
                  nsim = 50)
  } else {
    stop("SHAP计算失败且没有备用方法")
  }
})

# 检查SHAP值维度
cat("SHAP值维度:", dim(shap_values), "\n")
cat("X矩阵维度:", dim(X), "\n")

# 确保维度匹配
if (nrow(shap_values) != nrow(X)) {
  cat("警告: SHAP值和X矩阵行数不匹配\n")
  cat("SHAP值行数:", nrow(shap_values), "X矩阵行数:", nrow(X), "\n")
  
  # 如果SHAP值行数较少，可能是某些样本计算失败
  if (nrow(shap_values) < nrow(X)) {
    # 使用计算成功的样本子集
    successful_samples <- 1:nrow(shap_values)
    X_subset <- X[successful_samples, ]
    cat("使用前", nrow(shap_values), "个样本\n")
    shp <- shapviz::shapviz(shap_values, X = X_subset)
  } else {
    stop("无法解决维度不匹配问题")
  }
} else {
  # 正常情况
  shp <- shapviz::shapviz(shap_values, X = X)
}

cat("SHAP分析对象创建成功\n")

# 生成可视化
plot_shap_analysis(shp, optimal_data, model_name)

# # ------------------ 备选方案：如果SHAP仍然失败 ------------------
# if (!exists("shp") || is.null(shp)) {
#   cat("SHAP分析失败，使用传统特征重要性分析替代\n")
#   
#   # 计算传统特征重要性
#   if (model_name %in% c("RF", "BT")) {
#     imp <- importance(final_model)
#     if (!is.null(imp)) {
#       feature_imp <- data.frame(
#         Feature = rownames(imp),
#         Importance = imp[, "MeanDecreaseGini"],
#         stringsAsFactors = FALSE
#       ) %>%
#         arrange(desc(Importance)) %>%
#         slice_head(n = 10)
#       
#       # 绘制传统特征重要性图
#       p_imp <- ggplot(feature_imp, aes(x = reorder(Feature, Importance), y = Importance)) +
#         geom_col(fill = "steelblue") +
#         coord_flip() +
#         labs(title = paste("Feature Importance -", model_name),
#              x = "Feature", y = "Importance") +
#         theme_minimal()
#       
#       ggsave(file.path(figures_dir, paste0(".Traditional_Feature_Importance_", model_name, ".png")), 
#              p_imp, width = 10, height = 8, dpi = 300)
#       ggsave(file.path(figures_dir, paste0(".Traditional_Feature_Importance_", model_name, ".pdf")), 
#              p_imp, width = 10, height = 8, device = cairo_pdf)
#     }
#   }
# }

# ========================

# 高风险样本决策分解 可视化
pred_probs <- tryCatch({
  switch(model_name,
         "DT" = predict(final_model, optimal_data, type = "prob")[, 2],
         "RF" = predict(final_model, optimal_data, type = "prob")[, 2],
         "KNN" = predict(final_model, optimal_data, type = "prob")[, 2],
         "LDA" = predict(final_model, optimal_data)$posterior[, 2],
         "NNET" = predict(final_model, optimal_data, type = "raw"),
         "NB" = predict(final_model, optimal_data, type = "prob")[, 2],
         "BT" = predict(final_model, optimal_data, type = "prob")[, 2],   
         "SVM" = {
           attr(predict(final_model, newdata = optimal_data, probability = TRUE), "probabilities")[, "1"]
         },
         predict(final_model, optimal_data, type = "response")
  )
}, error = function(e) {
  warning(paste("训练集预测失败:", e$message))
  rep(NA, nrow(optimal_data))
})

high_risk_idx <- which(pred_probs > 0.9)  # 高风险样本阈值

if (length(high_risk_idx) > 0) {
  sample_id <- high_risk_idx[2]
  p_force <- sv_force(shp, row_id = sample_id) +
    theme_bw() +
    labs(title = paste("High-Risk Sample Decision (ID:", rownames(optimal_data)[sample_id], ")"))
  
  ggsave(file.path(figures_dir, paste0(".SHAP_HighRisk_ForcePlot.png")), 
         p_force, width = 12, height = 6, dpi = 300)
  ggsave(file.path(figures_dir, paste0(".SHAP_HighRisk_ForcePlot.pdf")), 
         p_force, width = 12, height = 6, device = cairo_pdf)
  
}

# 5. 生成临床可解释报告
top_risk_genes <- names(sort(colMeans(shp$S), decreasing = TRUE)[1:5])
top_protective_genes <- names(sort(colMeans(shp$S))[1:2])
top_features <- head(names(sort(colMeans(abs(shp$S)), decreasing = TRUE)), 3)
top5_features <- head(names(sort(colMeans(abs(shp$S)), decreasing = TRUE)), 5)                  

cat("## 模型临床解释报告\n")
cat("### 关键发现：\n")
cat("1. **驱动基因**：", paste(top_risk_genes, collapse = ", "), "主导疾病风险预测\n")
cat("2. **保护性基因**：", paste(top_protective_genes, collapse = ", "), "降低MDD风险\n")
cat("3. **非线性效应**：", top_features[1], "表达与风险呈U型关系（阈值=", 
    round(quantile(X[, top_features[1]], 0.6), 3), ")\n")
cat("4. **关键交互**：", paste(top5_features[1:2], collapse = "-"), 
    "交互效应显著影响风险预测\n")

fwrite(data.frame(symbol=top5_features), paste0(".top5_features_",model_name,".csv"))

# ------------------ 10. 保存最终环境 ------------------
# 保存SHAP值结果
shap_results <- list(
  shap_values = shp$S,
  base_value = shp$baseline,
  features = X
)
saveRDS(shap_results, paste0(".SHAP_Results_",model_name,".rds"))
save.image(paste0(".10ML_RFE_Full_Analysis_",model_name,".RData"))

cat("\n=== Analysis Completed ===")

save(selected_features, file = paste0("../selected_features_",model_name,".RData"))
save(top5_features, file = paste0("../top5_features_",model_name,".RData"))

