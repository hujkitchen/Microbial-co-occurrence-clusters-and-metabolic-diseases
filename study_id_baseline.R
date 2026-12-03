# ------------------------------------------------------------
# 3. 研究身份基线（“只用研究 ID”的模型）
#    对每个测试样本，把"训练折中该研究内疾病的患病率"作为预测分数。
#    由于每个研究只含单一类别，这一分数基本是 0 或 1，
#    所以 AUROC 接近 1.0 —— 这正是“疾病 = 研究”的量化表达。
# ------------------------------------------------------------
study_id_baseline <- function(y, study, folds) {
  pred <- rep(NA_real_, length(y))
  for (f in sort(unique(folds))) {
    tr <- folds != f; te <- folds == f
    prev <- tapply(y[tr], study[tr], mean)
    global_mean <- mean(y[tr])
    # 测试研究若未在训练折出现 → 用训练集全局均值（实践中几乎不会发生）
    pred[te] <- ifelse(is.na(prev[study[te]]), global_mean, prev[study[te]])
  }
  pred
}

p_sid <- study_id_baseline(meta$y, meta$study, folds)
auc_sid <- as.numeric(auc(roc(meta$y, p_sid, quiet = TRUE)))

# 准确率（>=0.5 视为预测 disease）
acc_sid <- mean((p_sid >= 0.5) == (meta$y == 1))

cat(sprintf("\n[研究身份基线] AUROC = %.4f, accuracy = %.4f\n", auc_sid, acc_sid))
cat(sprintf("  vs 特征模型: AUROC = %.4f (Δ = %.4f)\n",
            auc_dis, auc_sid - auc_dis))

# 检验：预测分数的分布只有 0 / 1（每个研究单一类别）
cat(sprintf("  预测分数唯一值数: %d (应为 2，对应 0 和 1)\n",
            length(unique(round(p_sid, 6)))))

# ------------------------------------------------------------
# 4. 公平性对照：留一研究（测试研究在训练中完全未出现）
#    此时研究 ID 对测试样本无信息，模型无法预测。
#    该对照强调：研究 ID 基线之所以成立，是因为
#    训练折和测试折共享同一研究。
# ------------------------------------------------------------
p_loro <- rep(NA_real_, length(meta$y))
for (s in unique(meta$study)) {
  te <- meta$study == s
  p_loro[te] <- mean(meta$y[!te])     # 同一常数
}
cat(sprintf("[留一研究对照] 每个测试样本的预测分数均相同 (=%.3f)，AUROC 不可识别\n",
            unique(p_loro)[1]))
cat("  含义：研究身份只在训练/测试研究重叠时携带信息 —— 这正是全部混杂的来源。\n")

# ------------------------------------------------------------
# 5. 图：研究身份基线 vs 特征模型
# ------------------------------------------------------------
pdf("results/figures/study_id_baseline.pdf", width = 7, height = 5)
par(mar = c(6, 5, 4, 1), las = 1)
barplot(c(auc_dis, auc_sid),
        names.arg = c("Cluster features\n(10 features)", "Study identity\nalone"),
        col = c("darkred", "steelblue"), border = NA,
        ylim = c(0, 1.05), ylab = "Pooled out-of-fold AUC",
        main = "Study identity alone outperforms cluster features")
abline(h = 0.5, col = "grey50", lty = 3)
text(1:2, c(auc_dis, auc_sid) + 0.03,
     sprintf("%.3f", c(auc_dis, auc_sid)), cex = 1.0, font = 2)
dev.off()

# ------------------------------------------------------------
# 6. 输出到 CSV，供正文/表格使用
# ------------------------------------------------------------
write.csv(data.frame(
  metric = c("cluster_features", "study_id_alone", "difference",
             "study_id_accuracy", "study_id_n_unique_scores"),
  value  = c(auc_dis, auc_sid, auc_sid - auc_dis,
             acc_sid, length(unique(round(p_sid, 6))))
), "results/data/study_id_baseline.csv", row.names = FALSE)