rm(list = ls())
foldpath <- paste0("D:/workdir/25_Z002-L007//06featureselect_gene")

if (!dir.exists(foldpath)){
  dir.create(foldpath, recursive = TRUE)
}
setwd(foldpath)

# 加载必要的包
library(Boruta)
library(corrplot)
library(gridExtra)
library(dplyr)
library(tidyverse)
library(xgboost)
library(randomForest)
library(DALEX)
library(stats)
library(e1071)
library(pROC)
library(scatterplot3d)
library(magrittr)
library(ggplot2)
library(glmnet)
library(reshape2)
library(ggsci)
library(tibble)
library(caret)

# ==================================
# 代码用于筛选和分析非基因特征
# 代码全流程自动化，包括数据插补，数据筛选，报告生成等
# 数据输入格式要求行为样本，列为特征
# 其中，第一列为ID，第二列为group
# 因此本代码只适用于诊断筛选
# ==================================
# 创建结果保存目录
create_results_dir <- function() {
  dirs <- c("results", "results/plots", "results/tables", "results/models")
  for (dir in dirs) {
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE)
    }
  }
  cat("结果目录创建完成\n")
}

# 步骤1: 数据预处理和缺失值筛选
preprocess_features <- function(df, missing_threshold = 0.2) {
  # 提取特征列（第3列到最后一列）
  features <- df[, 3:ncol(df)]
  group <- df$group
  
  # 计算每个特征的缺失值比例
  missing_ratio <- colSums(is.na(features)) / nrow(features)
  
  # 筛选缺失值比例低于阈值的特征
  keep_features <- which(missing_ratio < missing_threshold)
  
  # 可视化缺失值分布
  missing_df <- data.frame(
    Feature = colnames(features),
    MissingRatio = missing_ratio,
    Keep = ifelse(missing_ratio < missing_threshold, "Keep", "Remove")
  )
  
  p1 <- ggplot(missing_df, aes(x = reorder(Feature, MissingRatio), y = MissingRatio, fill = Keep)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = missing_threshold, linetype = "dashed", color = "red") +
    coord_flip() +
    labs(title = "Feature Missing",
         x = "Feature", y = "Proportion") +
    theme_minimal() +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) +
    scale_fill_manual(values = c("Keep" = "steelblue", "Remove" = "firebrick"))
  
  # 保存结果
  write.csv(missing_df, "results/tables/missing_value_analysis.csv", row.names = FALSE)
  ggsave("results/plots/missing_value_analysis.pdf", p1, width = 10, height = 8, dpi = 300)
  
  cat("原始特征数量:", ncol(features), "\n")
  cat("缺失值筛选后特征数量:", length(keep_features), "\n")
  cat("移除特征数量:", ncol(features) - length(keep_features), "\n")
  
  # 返回筛选后的数据（保留前两列）
  result_df <- df[, c(1, 2, keep_features + 2)]
  return(result_df)
}

# 步骤2: 低方差筛选
remove_low_variance <- function(df, variance_threshold = 0.01) {
  features <- df[, 3:ncol(df)]
  group <- df$group
  
  # 计算每个特征的方差
  feature_variance <- apply(features, 2, function(x) var(x, na.rm = TRUE))
  
  # 筛选方差高于阈值的特征
  high_var_features <- which(feature_variance > variance_threshold)
  
  # 可视化方差分布
  variance_df <- data.frame(
    Feature = colnames(features),
    Variance = feature_variance,
    Keep = ifelse(feature_variance > variance_threshold, "Keep", "Remove")
  )
  
  p1 <- ggplot(variance_df, aes(x = reorder(Feature, Variance), y = Variance, fill = Keep)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = variance_threshold, linetype = "dashed", color = "red") +
    coord_flip() +
    labs(title = "Features Distribution",
         x = "Features", y = "Variance") +
    theme_minimal() +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) +
    scale_fill_manual(values = c("Keep" = "steelblue", "Remove" = "firebrick"))
  
  p2 <- ggplot(variance_df, aes(x = Variance, fill = Keep)) +
    geom_histogram(bins = 30, alpha = 0.7) +
    geom_vline(xintercept = variance_threshold, linetype = "dashed", color = "red") +
    labs(title = "Characteristic Variance Distribution Histogram",
         x = "Variance", y = "Feature Numb") +
    theme_minimal() +
    scale_fill_manual(values = c("Keep" = "steelblue", "Remove" = "firebrick"))
  
  # 保存结果
  write.csv(variance_df, "results/tables/variance_analysis.csv", row.names = FALSE)
  ggsave("results/plots/variance_analysis.pdf", p1, width = 10, height = 8, dpi = 300)
  ggsave("results/plots/variance_histogram.pdf", p2, width = 10, height = 6, dpi = 300)
  
  cat("低方差筛选后特征数量:", length(high_var_features), "\n")
  cat("移除低方差特征数量:", ncol(features) - length(high_var_features), "\n")
  
  return(df[, c(1, 2, high_var_features + 2)])
}

# 步骤3: 高度相关性筛选
remove_high_correlation <- function(df, cor_threshold = 0.95) {
  features <- df[, 3:ncol(df)]
  group <- df$group
  
  # 计算相关系数矩阵
  cor_matrix <- cor(features, use = "complete.obs")
  
  # 可视化相关系数矩阵
  p1 <- corrplot(cor_matrix, method = "color", type = "upper", 
                 order = "hclust", tl.pos = "n",
                 title = "Correlation Coefficient Matrix of Features", mar = c(0, 0, 1, 0))
  
  # 找出高度相关的特征对
  high_cor_pairs <- which(abs(cor_matrix) > cor_threshold & upper.tri(cor_matrix), arr.ind = TRUE)
  
  if (nrow(high_cor_pairs) > 0) {
    # 计算每个特征的平均相关度
    mean_cor <- colMeans(abs(cor_matrix), na.rm = TRUE)
    
    # 在高度相关的特征对中，保留平均相关度较低的特征
    to_remove <- c()
    for (i in 1:nrow(high_cor_pairs)) {
      feature1 <- high_cor_pairs[i, 1]
      feature2 <- high_cor_pairs[i, 2]
      
      if (mean_cor[feature1] > mean_cor[feature2]) {
        to_remove <- c(to_remove, feature1)
      } else {
        to_remove <- c(to_remove, feature2)
      }
    }
    
    # 去重
    to_remove <- unique(to_remove)
    keep_features <- setdiff(1:ncol(features), to_remove)
    
    # 可视化相关性分析结果
    cor_dist <- data.frame(Correlation = cor_matrix[upper.tri(cor_matrix)])
    
    p2 <- ggplot(cor_dist, aes(x = Correlation)) +
      geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
      geom_vline(xintercept = cor_threshold, linetype = "dashed", color = "red") +
      geom_vline(xintercept = -cor_threshold, linetype = "dashed", color = "red") +
      labs(title = "Correlation Distribution of Features",
           x = "Correlation Coefficient", y = "Frequency") +
      theme_minimal()
    
    # 保存相关性矩阵
    write.csv(cor_matrix, "results/tables/correlation_matrix.csv", row.names = TRUE)
    write.csv(data.frame(RemovedFeatures = colnames(features)[to_remove]), 
              "results/tables/removed_correlated_features.csv", row.names = FALSE)
    
    # 保存图像
    pdf("results/plots/correlation_matrix.pdf", width = 8, height = 7)
    corrplot(cor_matrix, method = "color", type = "upper", 
             order = "hclust", tl.pos = "n",
             title = "Correlation Coefficient Matrix of Features", mar = c(0, 0, 1, 0))
    dev.off()
    
    ggsave("results/plots/correlation_distribution.pdf", p2, width = 10, height = 6)
    
    cat("相关性筛选后特征数量:", length(keep_features), "\n")
    cat("移除高度相关特征数量:", length(to_remove), "\n")
    
    return(df[, c(1, 2, keep_features + 2)])
  } else {
    cat("无高度相关特征，跳过此步骤\n")
    return(df)
  }
}

# 步骤4: 单变量特征重要性筛选（基于随机森林）
univariate_feature_selection <- function(df, top_k = 100) {
  features <- df[, 3:ncol(df)]
  group <- df$group
  
  # 使用随机森林计算特征重要性
  rf_model <- randomForest(x = features, y = group, 
                           ntree = 300, importance = TRUE)
  
  # 获取特征重要性得分
  importance_scores <- importance(rf_model)[, "MeanDecreaseGini"]
  
  # 选择top_k个最重要的特征
  top_features <- order(importance_scores, decreasing = TRUE)[1:min(top_k, length(importance_scores))]
  
  # 可视化特征重要性
  importance_df <- data.frame(
    Feature = colnames(features),
    Importance = importance_scores,
    Rank = rank(-importance_scores),
    Selected = ifelse(seq_along(importance_scores) %in% top_features, "Selected", "Not Selected")
  )
  
  # 按重要性排序
  importance_df <- importance_df[order(-importance_df$Importance), ]
  
  # 绘制前30个最重要特征
  top_30 <- head(importance_df, 30)
  
  p1 <- ggplot(top_30, aes(x = reorder(Feature, Importance), y = Importance, 
                           fill = Selected)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    labs(title = "Top 30 Features(RF)",
         x = "Features", y = "Importance (MeanDecreaseGini)") +
    theme_minimal() +
    scale_fill_manual(values = c("Selected" = "steelblue", "Not Selected" = "lightgray"))
  
  # 绘制重要性分布
  p2 <- ggplot(importance_df, aes(x = Importance, fill = Selected)) +
    geom_histogram(bins = 30, alpha = 0.7) +
    labs(title = "Feature Importance Distribution",
         x = "Importance Score", y = "Feature Numb") +
    theme_minimal() +
    scale_fill_manual(values = c("Selected" = "steelblue", "Not Selected" = "lightgray"))
  
  # 保存结果
  write.csv(importance_df, "results/tables/feature_importance.csv", row.names = FALSE)
  write.csv(importance_df[importance_df$Selected == "Selected", ], 
            "results/tables/selected_features_univariate.csv", row.names = FALSE)
  
  # 保存模型
  saveRDS(rf_model, "results/models/randomforest_model.rds")
  
  # 保存图像
  ggsave("results/plots/feature_importance_top30.pdf", p1, width = 10, height = 7)
  ggsave("results/plots/feature_importance_distribution.pdf", p2, width = 6, height = 5)
  
  cat("单变量筛选后特征数量:", length(top_features), "\n")
  cat("移除特征数量:", ncol(features) - length(top_features), "\n")
  
  return(df[, c(1, 2, top_features + 2)])
}

# # 步骤5: 多变量特征选择（使用LASSO）
# multivariate_feature_selection <- function(df, nfolds = 10) {
#   features <- as.matrix(df[, 3:ncol(df)])
#   group <- df$group
#   
#   # 将group转换为数值型（如果是因子）
#   if (is.factor(group)) {
#     y <- as.numeric(group) - 1
#   } else {
#     y <- group
#   }
#   
#   # 使用交叉验证LASSO
#   res.lasso <- cv.glmnet(features, y, family = "binomial", 
#                          alpha = 1, nfolds = nfolds)
#   # 提取系数并准备数据进行美化
#   coef_df <- as.data.frame(as.matrix(coef(res.lasso$glmnet.fit)))
#   coef_df$coef <- row.names(coef_df)
#   coef_df <- melt(coef_df, id = "coef")
#   coef_df$variable <- as.numeric(gsub("s", "", coef_df$variable))
#   coef_df$lambda <- res.lasso$glmnet.fit$lambda[coef_df$variable + 1]
#   coef_df$norm <- apply(abs(coef(res.lasso$glmnet.fit)[-1,]), 2, sum)[coef_df$variable + 1]
#   coef_df <- coef_df[!coef_df$coef == "(Intercept)",]
#   
#   # 美化Lasso逻辑系数惩罚图
#   
#   p1 <- ggplot(coef_df, aes(log(lambda), value, color = coef)) + 
#     geom_vline(xintercept = log(res.lasso$lambda.min), size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) +
#     geom_vline(xintercept = log(res.lasso$lambda.1se), size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) +
#     geom_line(size = 1) + 
#     xlab("log Lambda") + 
#     ylab('Coefficients') + 
#     theme_bw(base_rect_size = 2) + 
#     scale_color_manual(values = c(pal_npg()(10), pal_d3()(10), pal_jco()(3), pal_lancet()(10), pal_aaas()(10), pal_simpsons()(10), pal_gsea()(10), pal_jama()(10))) + 
#     scale_x_continuous(expand = c(0.1, 0.1)) +  # 调整坐标轴扩展
#     scale_y_continuous(expand = c(0.01, 0.01)) + 
#     theme(panel.grid = element_blank(), 
#           axis.title = element_text(size = 15, color = 'black'), 
#           axis.text = element_text(size = 12, color = 'black'), 
#           legend.title = element_blank(), 
#           legend.text = element_text(size = 12, color = 'black'), 
#           legend.position = 'right') + 
#     annotate('text', x = log(res.lasso$lambda.min)-0.5, y = max(coef_df$value) - 0.1, label = paste('lambda.min =', round(res.lasso$lambda.min, 4)), color = 'black',size = 5) +  # 调整文本位置
#     annotate('text', x = log(res.lasso$lambda.1se)-0, y = max(coef_df$value) - 0.3, label = paste('lambda.1se =', round(res.lasso$lambda.1se, 4)), color = 'black',size = 5) + 
#     guides(col = guide_legend(ncol = 2))
#   
#   pdf("lambda_beautified_PH_1.pdf", w= 8,  h =6)
#   print(p1)
#   dev.off()
#   
#   # 交叉验证Lasso图
#   cv_df <- data.frame(lambda = res.lasso$lambda,
#                       cvm = res.lasso$cvm,
#                       cvsd = res.lasso$cvsd, 
#                       cvup = res.lasso$cvup,
#                       cvlo = res.lasso$cvlo,
#                       nzero = res.lasso$nzero) 
#   cv_df$ll <- log(cv_df$lambda) 
#   cv_df$NZERO <- paste0(cv_df$nzero, ' vars')
#   
#   p2 <- ggplot(cv_df, aes(ll, cvm, color = NZERO)) + 
#     geom_errorbar(aes(x = ll, ymin = cvlo, ymax = cvup), width = 0.05, size = 1) + 
#     geom_vline(xintercept = log(res.lasso$lambda.min), size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) + 
#     geom_vline(xintercept = log(res.lasso$lambda.1se), size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) + 
#     geom_point(size = 2) + 
#     xlab("Log Lambda") +
#     ylab('Partial Likelihood Deviance') + 
#     theme_bw(base_rect_size = 1.5) + 
#     scale_color_manual(values = c(pal_npg()(10), pal_d3()(10), pal_lancet()(10), pal_aaas()(10))) + 
#     scale_x_continuous(expand = c(0.1, 0.1)) +  # 调整坐标轴扩展
#     scale_y_continuous(expand = c(0.02, 0.02)) + 
#     theme(panel.grid = element_blank(), 
#           axis.title = element_text(size = 15, color = 'black'), 
#           axis.text = element_text(size = 12, color = 'black'), 
#           legend.title = element_blank(), 
#           legend.text = element_text(size = 12, color = 'black'), 
#           legend.position = 'bottom') + 
#     annotate('text', x = log(res.lasso$lambda.min), y = max(cv_df$cvm)-0.07, label = paste('lambda.min =', round(res.lasso$lambda.min, 4)), color = 'black') +  # 调整文本位置
#     annotate('text', x = log(res.lasso$lambda.1se)-0.5, y = max(cv_df$cvm)-0.12, label = paste('lambda.1se =', round(res.lasso$lambda.1se, 4)), color = 'black') + 
#     guides(col = guide_legend(nrow = 3))
#   
#   pdf("cvlasso_beautified_PH_1.pdf", w= 6, h = 6)
#   print(p2)
#   dev.off()
#   # ============================
#   # # 获取非零系数的特征
#   lasso_coef <- coef(res.lasso, s = "lambda.min")
#   selected_indices <- which(lasso_coef[-1] != 0)  # 排除截距项
#   selected_features <- colnames(features)[selected_indices]
#   
#   abline(v = log(res.lasso$lambda.min), lty = 2)
#   
#   # 创建特征选择结果数据框
#   coef_df <- data.frame(
#     Feature = colnames(features),
#     Coefficient = as.numeric(lasso_coef[-1]),  # 排除截距
#     Selected = ifelse(colnames(features) %in% selected_features, "Selected", "Not Selected")
#   )
#   
#   # 只显示被选择的特征（系数不为零）
#   selected_coef_df <- coef_df[coef_df$Selected == "Selected", ]
#   selected_coef_df <- selected_coef_df[order(-abs(selected_coef_df$Coefficient)), ]
#   
#   if (nrow(selected_coef_df) > 0) {
#     p3 <- ggplot(selected_coef_df, aes(x = reorder(Feature, Coefficient), y = Coefficient)) +
#       geom_bar(stat = "identity", fill = "steelblue") +
#       coord_flip() +
#       labs(title = "LASSO Features and Coeffience",
#            x = "Features", y = "Coeffience") +
#       theme_minimal()
#   } else {
#     p3 <- ggplot() + 
#       geom_text(aes(x = 0, y = 0, label = "Not Select")) +
#       theme_void()
#   }
#   
#   # 保存结果
#   write.csv(coef_df, "results/tables/lasso_coefficients.csv", row.names = FALSE)
#   write.csv(selected_coef_df, "results/tables/selected_features_lasso.csv", row.names = FALSE)
#   saveRDS(cv_lasso, "results/models/lasso_model.rds")
#   
#   # 保存图像
#   pdf("results/plots/lasso_cv_plot.pdf", width = 10, height = 6, units = "in", res = 300)
#   plot(cv_lasso, main = "LASSO CV Error")
#   dev.off()
#   
#   pdf("results/plots/lasso_path.pdf", width = 10, height = 6, units = "in", res = 300)
#   plot(cv_lasso$glmnet.fit, xvar = "lambda", main = "LASSO Coefficient Path")
#   abline(v = log(cv_lasso$lambda.min), lty = 2)
#   dev.off()
#   
#   if (nrow(selected_coef_df) > 0) {
#     ggsave("results/plots/lasso_selected_features.pdf", p3, width = 10, height = 8, dpi = 300)
#   }
#   
#   cat("LASSO筛选后特征数量:", length(selected_features), "\n")
#   
#   return(df[, c(1, 2, selected_indices + 2)])
# }

# 步骤5: 多变量特征选择（使用LASSO）
multivariate_feature_selection <- function(df, nfolds = 10) {
  features <- as.matrix(df[, 3:ncol(df)])
  group <- df$group
  
  # 将group转换为数值型（如果是因子）
  if (is.factor(group)) {
    y <- as.numeric(group) - 1
  } else {
    y <- group
  }
  
  # 使用交叉验证LASSO
  cv_lasso <- cv.glmnet(features, y, family = "binomial", 
                        alpha = 1, nfolds = nfolds)
  
  # 获取非零系数的特征
  lasso_coef <- coef(cv_lasso, s = "lambda.min")
  selected_indices <- which(lasso_coef[-1] != 0)  # 排除截距项
  selected_features <- colnames(features)[selected_indices]
  
  # 可视化LASSO路径
  p1 <- plot(cv_lasso, main = "LASSO CV Error")
  
  # 绘制系数路径
  p2 <- plot(cv_lasso$glmnet.fit, xvar = "lambda", 
             main = "LASSO Coeffiecience Path")
  abline(v = log(cv_lasso$lambda.min), lty = 2)
  
  # 创建特征选择结果数据框
  coef_df <- data.frame(
    Feature = colnames(features),
    Coefficient = as.numeric(lasso_coef[-1]),  # 排除截距
    Selected = ifelse(colnames(features) %in% selected_features, "Selected", "Not Selected")
  )
  
  # 只显示被选择的特征（系数不为零）
  selected_coef_df <- coef_df[coef_df$Selected == "Selected", ]
  selected_coef_df <- selected_coef_df[order(-abs(selected_coef_df$Coefficient)), ]
  
  if (nrow(selected_coef_df) > 0) {
    p3 <- ggplot(selected_coef_df, aes(x = reorder(Feature, Coefficient), y = Coefficient)) +
      geom_bar(stat = "identity", fill = "steelblue") +
      coord_flip() +
      labs(title = "LASSO Selected Features and Coeffients",
           x = "Features", y = "Coeffients") +
      theme_minimal()
  } else {
    p3 <- ggplot() + 
      geom_text(aes(x = 0, y = 0, label = "Not Selected Features")) +
      theme_void()
  }
  
  # 保存结果
  write.csv(coef_df, "results/tables/lasso_coefficients.csv", row.names = FALSE)
  write.csv(selected_coef_df, "results/tables/selected_features_lasso.csv", row.names = FALSE)
  saveRDS(cv_lasso, "results/models/lasso_model.rds")
  
  # 保存图像
  pdf("results/plots/lasso_cv_plot.pdf", width = 10, height = 6)
  plot(cv_lasso, main = "LASSO CV Error")
  dev.off()
  
  pdf("results/plots/lasso_path.pdf", width = 10, height = 6)
  plot(cv_lasso$glmnet.fit, xvar = "lambda", main = "LASSO Coefficience Path")
  abline(v = log(cv_lasso$lambda.min), lty = 2)
  dev.off()
  
  if (nrow(selected_coef_df) > 0) {
    ggsave("results/plots/lasso_selected_features.pdf", p3, width = 10, height = 8)
  }
  
  cat("LASSO筛选后特征数量:", length(selected_features), "\n")
  
  return(df[, c(1, 2, selected_indices + 2)])
}
# 完整的工作流程
complete_feature_selection <- function(df, top_k_univariate = 300) {
  # 创建结果目录
  create_results_dir()
  
  cat("开始特征筛选流程...\n")
  cat("初始特征数量:", ncol(df) - 2, "\n\n")
  
  Steps <- c("Initial", "MissingValue", "LowVariance", "Correlation", "Univariate", "LASSO")
  # 记录每一步的特征数量
  feature_counts <- data.frame(
    Step = Steps,
    Count = numeric(6)
  )
  feature_counts$Count[1] <- ncol(df) - 2
  
  # 步骤1: 缺失值筛选
  cat("=== 步骤1: 缺失值筛选 ===\n")
  df_clean <- preprocess_features(df)
  feature_counts$Count[2] <- ncol(df_clean) - 2
  
  # 步骤2: 低方差筛选
  cat("\n=== 步骤2: 低方差筛选 ===\n")
  df_var <- remove_low_variance(df_clean)
  feature_counts$Count[3] <- ncol(df_var) - 2
  
  # 步骤3: 相关性筛选
  cat("\n=== 步骤3: 相关性筛选 ===\n")
  df_uncorrelated <- remove_high_correlation(df_var)
  feature_counts$Count[4] <- ncol(df_uncorrelated) - 2
  
  # 步骤4: 单变量特征重要性筛选
  cat("\n=== 步骤4: 单变量特征重要性筛选 ===\n")
  df_univariate <- univariate_feature_selection(df_uncorrelated, top_k = top_k_univariate)
  feature_counts$Count[5] <- ncol(df_univariate) - 2
  
  # 步骤5: 多变量特征选择
  cat("\n=== 步骤5: 多变量特征选择 (LASSO) ===\n")
  df_final <- multivariate_feature_selection(df_univariate)
  feature_counts$Count[6] <- ncol(df_final) - 2
  
  feature_counts$Step <- factor(feature_counts$Step, 
                                levels = Steps)
  
  p_final <- ggplot(feature_counts, aes(x = Step, y = Count, group = 1)) +
    geom_line(color = "steelblue", size = 1) +
    geom_point(color = "steelblue", size = 3) +
    geom_text(aes(label = Count), vjust = -0.5) +
    labs(title = "Feature Numb Select",
         x = "Select Methods", y = "Feature Numb") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave("results/plots/feature_selection_pipeline.pdf", p_final, width = 10, height = 6, dpi = 300)
  
  # 保存最终结果
  write.csv(feature_counts, "results/tables/feature_selection_summary.csv", row.names = FALSE)
  write.csv(df_final, "results/tables/final_selected_features_data.csv", row.names = FALSE)
  
  cat("\n=== 特征筛选完成 ===\n")
  cat("最终选择的特征数量:", ncol(df_final) - 2, "\n")
  cat("结果保存在 'results' 目录中\n")
  
  return(df_final)
}

# =========================
# 载入数据
# =========================

# 设置随机种子保证可重复性
set.seed(999999)

load("D:/mydata/TCGA/GBM/gbm_all_diag.RData")
genedata <- rbind(gbmcount_diag,lggcount_diag)

load("../05sanky/cor_results.RData")
genedata <- genedata[,c("ID","group",unique(sgenes$corgene))]

dat <- genedata
dat$group<- as.factor(dat$group)
colnames(dat) <- make.names(colnames(dat))

# =========================
# 开始分析
# =========================
final_df <- complete_feature_selection(dat, top_k_univariate = 500)

# 生成总结报告
generate_summary_report <- function(original_df, final_df) {
  original_features <- ncol(original_df) - 2
  final_features <- ncol(final_df) - 2
  reduction_ratio <- round((1 - final_features / original_features) * 100, 2)
  
  cat("=== 特征筛选总结报告 ===\n")
  cat("原始特征数量:", original_features, "\n")
  cat("最终特征数量:", final_features, "\n")
  cat("特征减少比例:", reduction_ratio, "%\n")
  cat("最终特征列表:\n")
  print(colnames(final_df)[3:ncol(final_df)])
}

generate_summary_report(dat, final_df)

# ============
save(final_df, file = "final_df.RData")
