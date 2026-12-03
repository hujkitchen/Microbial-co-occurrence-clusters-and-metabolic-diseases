suppressPackageStartupMessages({
  library(dplyr); library(randomForest); library(glmnet)
  library(pROC); library(mclust)
})

dir.create("results/data",    recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
set.seed(123)

# ------------------------------------------------------------
# 1. 构建 meta
# ------------------------------------------------------------
sample_id <- colnames(counts)
stopifnot(length(sample_id) == 19830,
          length(study_info) == 19830,
          length(group_info) == 19830)

meta <- data.frame(
  sample_id = sample_id,
  study     = as.character(study_info),
  group     = tolower(trimws(as.character(group_info))),
  stringsAsFactors = FALSE
)
meta$y <- ifelse(meta$group == "healthy", 0L, 1L)
stopifnot(sum(meta$y == 0) == 14724, sum(meta$y == 1) == 5106)

cat("样本数:", nrow(meta),
    " 研究数:", length(unique(meta$study)),
    " healthy:", sum(meta$y == 0),
    " disease:", sum(meta$y == 1), "\n")

# ------------------------------------------------------------
# 2. 特征矩阵，行序与 meta 对齐
# ------------------------------------------------------------
genus_mat   <- t(genus_rel);  rownames(genus_mat)   <- sample_id
cluster_mat <- cluster_abundance_rel; rownames(cluster_mat) <- sample_id

stopifnot(identical(rownames(genus_mat),   meta$sample_id),
          identical(rownames(cluster_mat), meta$sample_id))

X_genus <- genus_mat
X_clu   <- cluster_mat
y       <- meta$y

# ------------------------------------------------------------
# 3. 特征集
# ------------------------------------------------------------
top50_idx <- order(apply(X_genus, 2, var), decreasing = TRUE)[1:50]
F1 <- X_clu
F2 <- X_genus[, top50_idx, drop = FALSE]
F4 <- cbind(F1, F2)

# ------------------------------------------------------------
# 4. Study-stratified 5-fold CV
# ------------------------------------------------------------
make_stratified_folds <- function(study, k = 5, seed = 42) {
  set.seed(seed)
  folds <- integer(length(study))
  for (s in unique(study)) {
    idx <- which(study == s)
    folds[idx] <- sample(rep(1:k, length.out = length(idx)))
  }
  folds
}
folds <- make_stratified_folds(meta$study, k = 5)
cat("折分布:\n"); print(table(folds))

# 返回 OOF 预测；同时记录 LASSO 每折选中的特征数
oof_pred <- function(X, y, folds, lasso_within = FALSE) {
  pred <- rep(NA_real_, length(y))
  n_sel <- integer(0)
  for (f in sort(unique(folds))) {
    tr <- folds != f; te <- folds == f
    Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]
    ytr <- y[tr]
    if (length(unique(ytr)) < 2) next
    if (lasso_within) {
      cvfit <- cv.glmnet(as.matrix(Xtr), ytr, family = "binomial", alpha = 1)
      sel <- which(as.numeric(coef(cvfit, s = "lambda.min"))[-1] != 0)
      if (length(sel) == 0) sel <- 1
      n_sel <- c(n_sel, length(sel))
      Xtr <- Xtr[, sel, drop = FALSE]; Xte <- Xte[, sel, drop = FALSE]
    }
    rf <- randomForest(x = Xtr, y = factor(ytr), ntree = 500)
    pred[te] <- predict(rf, Xte, type = "prob")[, "1"]
  }
  attr(pred, "n_selected") <- n_sel
  pred
}

# ------------------------------------------------------------
# 5. 主对比：四个特征集 AUC
#    同时报告 pooled-OOF AUC（主口径）与 per-fold mean ± SD
# ------------------------------------------------------------
p_F1 <- oof_pred(F1, y, folds)
p_F2 <- oof_pred(F2, y, folds)
p_F3 <- oof_pred(X_genus, y, folds, lasso_within = TRUE)
p_F4 <- oof_pred(F4, y, folds)

n_sel_F3 <- attr(p_F3, "n_selected")
cat(sprintf("\n[LASSO] 每折选中特征数: mean = %.1f, range = %d-%d\n",
            mean(n_sel_F3), min(n_sel_F3), max(n_sel_F3)))

auc_pooled <- function(y, p) as.numeric(auc(roc(y, p, quiet = TRUE)))
auc_perfold <- function(y, p, folds) {
  vapply(sort(unique(folds)), function(f) {
    idx <- folds == f
    if (length(unique(y[idx])) < 2) return(NA_real_)
    as.numeric(auc(roc(y[idx], p[idx], quiet = TRUE)))
  }, numeric(1))
}

res_auc <- data.frame(
  FeatureSet  = c("Cluster only (10)", "Top-50 variable genera",
                  "LASSO-selected genera", "Cluster + genus"),
  n_features  = c(ncol(F1), ncol(F2),
                  round(mean(n_sel_F3)), ncol(F4)),
  AUC_pooled  = round(c(auc_pooled(y, p_F1), auc_pooled(y, p_F2),
                        auc_pooled(y, p_F3), auc_pooled(y, p_F4)), 4)
)
pf <- sapply(list(p_F1, p_F2, p_F3, p_F4), function(p) {
  m <- mean(auc_perfold(y, p, folds), na.rm = TRUE)
  s <- sd(auc_perfold(y, p, folds), na.rm = TRUE)
  sprintf("%.4f ± %.4f", m, s)
})
res_auc$AUC_perfold <- pf
res_auc$AUC_per_feature <- round(res_auc$AUC_pooled / res_auc$n_features, 4)
cat("\n[主对比] 各特征集 AUC:\n"); print(res_auc)

# ------------------------------------------------------------
# 6. 增量价值：DeLong + STUDY-LEVEL bootstrap
# ------------------------------------------------------------
roc_genus <- roc(y, p_F2, quiet = TRUE)
roc_combo <- roc(y, p_F4, quiet = TRUE)
delta_auc <- as.numeric(auc(roc_combo) - auc(roc_genus))
dl <- roc.test(roc_combo, roc_genus, method = "delong")
cat(sprintf("\n[DeLong] ΔAUC = %.4f, 95%% CI [%.4f, %.4f], p = %.4f\n",
            delta_auc, dl$conf.int[1], dl$conf.int[2], dl$p.value))
cat("  注意: DeLong 假设独立观测; OOF 预测在研究/折内相关, p 值可能偏小。\n")

# --- (a) 样本级 bootstrap（保留用于对比） ---
set.seed(123); B <- 1000
d_boot_sample <- rep(NA_real_, B)
for (b in seq_len(B)) {
  s <- sample(length(y), replace = TRUE)
  if (length(unique(y[s])) < 2) next
  if (length(unique(p_F4[s])) < 2 || length(unique(p_F2[s])) < 2) next
  d_boot_sample[b] <- as.numeric(
    auc(roc(y[s], p_F4[s], quiet = TRUE)) -
    auc(roc(y[s], p_F2[s], quiet = TRUE)))
}
ci_sample <- quantile(d_boot_sample, c(.025, .975), na.rm = TRUE)

# --- (b) 研究级 bootstrap（正确口径） ---
set.seed(123)
studies   <- unique(meta$study)
study_idx <- split(seq_along(y), meta$study)
n_studies <- length(studies)
d_boot_study <- rep(NA_real_, B)

for (b in seq_len(B)) {
  s_studies <- sample(studies, size = n_studies, replace = TRUE)
  idx <- unlist(study_idx[s_studies], use.names = FALSE)
  yb  <- y[idx]
  if (length(unique(yb)) < 2) next
  if (length(unique(p_F4[idx])) < 2 || length(unique(p_F2[idx])) < 2) next
  d_boot_study[b] <- as.numeric(
    auc(roc(yb, p_F4[idx], quiet = TRUE)) -
    auc(roc(yb, p_F2[idx], quiet = TRUE)))
}
ci_study <- quantile(d_boot_study, c(.025, .975), na.rm = TRUE)

cat(sprintf("[Bootstrap] sample-level 95%% CI [%.4f, %.4f] (valid %d/%d)\n",
            ci_sample[1], ci_sample[2],
            sum(!is.na(d_boot_sample)), B))
cat(sprintf("[Bootstrap] study-level  95%% CI [%.4f, %.4f] (valid %d/%d)\n",
            ci_study[1], ci_study[2],
            sum(!is.na(d_boot_study)), B))
cat(sprintf("  CI 宽度比 (study/sample): %.2fx\n",
            diff(ci_study) / diff(ci_sample)))

# ------------------------------------------------------------
# 7. 全局置换检验
#    理由: 多数研究只含单一类别, 研究内打乱不可行。
#    后果: 该置换不控制研究结构, 解释时须与 study-stratified CV 并列。
# ------------------------------------------------------------
set.seed(456); P <- 200; d_perm <- rep(NA_real_, P)
for (p in seq_len(P)) {
  y_perm <- sample(y)
  if (length(unique(y_perm)) < 2) next
  d_perm[p] <- as.numeric(
    auc(roc(y_perm, p_F4, quiet = TRUE)) -
    auc(roc(y_perm, p_F2, quiet = TRUE)))
}
p_perm <- mean(d_perm >= delta_auc, na.rm = TRUE)
cat(sprintf("[Permutation] 全局置换 p = %.4f (P = %d, valid %d)\n",
            p_perm, P, sum(!is.na(d_perm))))

# ------------------------------------------------------------
# 8. 压缩性：cluster 丰度被属特征线性解释的程度
# ------------------------------------------------------------
r2_per_cluster <- sapply(1:ncol(F1), function(c) {
  fit <- lm(F1[, c] ~ ., data = as.data.frame(F2))
  summary(fit)$r.squared
})
cat(sprintf("[Compression] cluster 丰度由 top-50 属解释的平均 R² = %.3f\n",
            mean(r2_per_cluster)))

# ------------------------------------------------------------
# 9. 输出
# ------------------------------------------------------------
write.csv(res_auc, "results/data/request2_feature_set_auc.csv", row.names = FALSE)
write.csv(data.frame(
  comparison       = "cluster+genus vs genus",
  delta_auc        = delta_auc,
  delong_ci_lo     = dl$conf.int[1], delong_ci_hi = dl$conf.int[2],
  delong_p         = dl$p.value,
  boot_sample_lo   = ci_sample[1],  boot_sample_hi = ci_sample[2],
  boot_study_lo    = ci_study[1],   boot_study_hi  = ci_study[2],
  perm_p           = p_perm,
  lasso_n_features_mean = mean(n_sel_F3),
  lasso_n_features_min  = min(n_sel_F3),
  lasso_n_features_max  = max(n_sel_F3)
), "results/data/request2_incremental_value.csv", row.names = FALSE)

pdf("results/figures/request2_incremental_value.pdf", width = 10, height = 8)
par(mfrow = c(2, 2))
plot(roc_genus, col = "grey40", main = "ROC: genus vs cluster+genus")
plot(roc_combo, col = "red", add = TRUE)
legend("bottomright", legend = c("Top-50 genus", "Cluster + genus"),
       col = c("grey40", "red"), lty = 1, bty = "n")
hist(d_boot_study, breaks = 40, col = "steelblue", border = "white",
     main = "Study-level bootstrap ΔAUC", xlab = "ΔAUC")
abline(v = delta_auc, col = "red", lwd = 2)
abline(v = ci_study, col = "red", lty = 2)
hist(d_perm, breaks = 40, col = "grey80", border = "white",
     main = "Null ΔAUC (global permutation)", xlab = "ΔAUC")
abline(v = delta_auc, col = "red", lwd = 2)
barplot(r2_per_cluster, names.arg = paste0("C", 1:10), col = "darkseagreen",
        main = "Cluster abundance explained by genus (R²)",
        ylab = "R²", ylim = c(0, 1))
dev.off()

# ------------------------------------------------------------
# 10. 结论（用 study-level CI 作为主口径）
# ------------------------------------------------------------
cat("\n=== 结论（可直接写入正文）===\n")
cat(sprintf(paste0(
  "在全部 %d 个样本（healthy vs all-disease）的 study-stratified CV 下，\n",
  "cluster-only (10 特征) AUC = %.3f；top-50 属 AUC = %.3f；\n",
  "LASSO 属 AUC = %.3f（每折平均 %.1f 个特征）；cluster + genus AUC = %.3f。\n",
  "加入属特征后的 ΔAUC = %.3f (DeLong p = %.3f; study-level bootstrap\n",
  "95%% CI [%.3f, %.3f]; 全局置换 p = %.3f)。\n",
  "cluster 丰度由 top-50 属线性解释的平均 R² = %.3f。\n",
  "注: DeLong 假设独立观测, 其 p 值可能偏小; study-level bootstrap 为更保守的区间。\n",
  "置换采用全局打乱（研究内打乱不可行），不控制研究结构。\n"),
  length(y), auc_pooled(y, p_F1), auc_pooled(y, p_F2), auc_pooled(y, p_F3),
  mean(n_sel_F3), auc_pooled(y, p_F4),
  delta_auc, dl$p.value, ci_study[1], ci_study[2], p_perm,
  mean(r2_per_cluster)))