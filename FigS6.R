# ============================================================
# Supplementary Figure S6
#   A: study-stratified CV      -> scores 0/1, AUROC 1.000
#   B: constant baseline        -> no variation, AUROC not estimable
# ============================================================

suppressPackageStartupMessages({ library(pROC) })
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# ---- 需要的对象 ----
# meta  (含 meta$y, meta$study)
# p_sid (study-stratified 基线的预测分数，来自 study_id_baseline.R)

# ---- 常数基线（Panel B） ----
p_const <- rep(mean(meta$y), length(meta$y))
cat(sprintf("p_const: 全部样本 = %.4f (唯一值数 = %d)\n",
            unique(p_const), length(unique(p_const))))

# ---- 安全 AUC ----
auc_safe <- function(y, p) {
  if (length(unique(p)) < 2) return(NA_real_)
  tryCatch(as.numeric(auc(roc(y, p, quiet = TRUE))), error = function(e) NA_real_)
}
auc_sid   <- auc_safe(meta$y, p_sid)
auc_const <- auc_safe(meta$y, p_const)

cat(sprintf("AUC study-stratified = %s\n",
            ifelse(is.na(auc_sid), "not estimable", sprintf("%.4f", auc_sid))))
cat(sprintf("AUC constant baseline = %s\n",
            ifelse(is.na(auc_const), "not estimable", sprintf("%.4f", auc_const))))

# ---- 绘图 ----
pdf("results/figures/Supplementary_Figure_S6.pdf", width = 11, height = 5)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 1), las = 1)

plot_scores <- function(p, y, main, note) {
  brks <- c(-0.01, 0.25, 0.75, 1.01)
  lab  <- c("[0, 0.25)", "[0.25, 0.75]", "[0.75, 1]")
  bin  <- cut(p, breaks = brks, labels = lab, include.lowest = TRUE)
  tab  <- table(bin, factor(y, levels = c(0, 1),
                            labels = c("Healthy", "Disease")))
  prop <- prop.table(tab, margin = 2) * 100

  bp <- barplot(t(prop), beside = TRUE, col = c("grey65", "darkred"),
                border = NA, ylim = c(0, 105),
                ylab = "% of samples within class", main = main, cex.main = 0.95)
  legend("top", legend = c("Healthy", "Disease"), fill = c("grey65", "darkred"),
         border = NA, horiz = TRUE, bty = "n", cex = 0.85)
  mtext(note, side = 3, line = 0.1, cex = 0.75, col = "grey30")
  text(bp, as.vector(t(prop)) + 3,
       ifelse(as.vector(t(prop)) > 2, sprintf("%.0f%%", as.vector(t(prop))), ""),
       cex = 0.7)
}

plot_scores(p_sid, meta$y,
            main = "(A) Study-stratified CV",
            note = ifelse(is.na(auc_sid), "AUROC not estimable",
                          sprintf("AUROC = %.3f", auc_sid)))

plot_scores(p_const, meta$y,
            main = "(B) Study-agnostic baseline (constant score)",
            note = "AUROC not estimable (no variation in predictor)")

dev.off()

cat("已输出: results/figures/Supplementary_Figure_S6.pdf\n")