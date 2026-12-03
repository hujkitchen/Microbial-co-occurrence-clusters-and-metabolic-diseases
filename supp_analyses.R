# ============================================================
# Supplementary analyses: positive controls (#2)
#                            within–between decomposition (#3)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(randomForest); library(pROC)
  library(lme4); library(lmerTest)
})

dir.create("results/data",    recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
set.seed(2024)

# ------------------------------------------------------------
# 0. Shared helpers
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

oof_prob_binary <- function(X, y, folds, ntree = 500) {
  pred <- rep(NA_real_, length(y))
  for (f in sort(unique(folds))) {
    tr <- folds != f; te <- folds == f
    if (length(unique(y[tr])) < 2) next
    rf <- randomForest(x = X[tr, , drop = FALSE], y = factor(y[tr]), ntree = ntree)
    pred[te] <- predict(rf, X[te, , drop = FALSE], type = "prob")[, "1"]
  }
  pred
}

oof_prob_multi <- function(X, y, folds, ntree = 500) {
  classes <- sort(unique(y))
  prob <- matrix(0, nrow = length(y), ncol = length(classes),
                 dimnames = list(NULL, classes))
  for (f in sort(unique(folds))) {
    tr <- folds != f; te <- folds == f
    if (length(unique(y[tr])) < 2) next
    rf <- randomForest(x = X[tr, , drop = FALSE], y = factor(y[tr]), ntree = ntree)
    p  <- predict(rf, X[te, , drop = FALSE], type = "prob")
    cols <- intersect(colnames(p), classes)
    prob[te, cols] <- as.matrix(p[, cols, drop = FALSE])
  }
  prob
}

# Hand & Till multiclass AUC
multiclass_auc <- function(y, prob) {
  cls <- colnames(prob); num <- 0; den <- 0
  for (i in seq_len(length(cls) - 1)) for (j in (i + 1):length(cls)) {
    ci <- cls[i]; cj <- cls[j]; idx <- y %in% c(ci, cj)
    if (length(unique(y[idx])) < 2) next
    r <- roc(as.numeric(y[idx] == ci), prob[idx, ci], quiet = TRUE, direction = "<")
    w <- sum(y == ci) * sum(y == cj)
    num <- num + w * as.numeric(auc(r)); den <- den + w
  }
  if (den == 0) NA_real_ else num / den
}

# ============================================================
# #2 POSITIVE CONTROLS
#     Can the same features predict study / platform / geography
#     better than they predict disease?
# ============================================================

X_ctrl <- X_clu                      # same 10 cluster features as the disease model
y_disease <- meta$y

# ---- 2a. Study prediction among the 10 largest studies ----
tab_study <- sort(table(meta$study), decreasing = TRUE)
top_studies <- names(tab_study)[1:10]
cat("\n[2a] 十个最大研究:\n"); print(tab_study[1:10])

res_study <- lapply(top_studies, function(s) {
  y_s <- as.integer(meta$study == s)
  if (sum(y_s) < 20) return(NULL)
  p <- oof_prob_binary(X_ctrl, y_s, folds)
  data.frame(study = s, n = sum(y_s),
             auc = as.numeric(auc(roc(y_s, p, quiet = TRUE))))
}) %>% bind_rows()

cat(sprintf("[2a] one-vs-rest study AUC: mean %.3f (range %.3f-%.3f)\n",
            mean(res_study$auc), min(res_study$auc), max(res_study$auc)))

# ---- 2b. Multiclass study prediction (10 classes) vs chance ----
keep_10 <- meta$study %in% top_studies
y_10 <- factor(meta$study[keep_10], levels = top_studies)
folds_10 <- make_stratified_folds(meta$study[keep_10], k = 5, seed = 42)
prob_10 <- oof_prob_multi(X_ctrl[keep_10, , drop = FALSE], as.character(y_10), folds_10)

pred_10 <- colnames(prob_10)[max.col(prob_10, ties.method = "first")]
acc_10  <- mean(pred_10 == as.character(y_10))
bal_acc <- mean(sapply(top_studies, function(s)
  mean(pred_10[as.character(y_10) == s] == s)))
auc_10  <- multiclass_auc(as.character(y_10), prob_10)

cat(sprintf("[2b] 10-class study prediction: accuracy %.3f (chance %.3f), balanced acc %.3f, multiclass AUC %.3f\n",
            acc_10, 1/10, bal_acc, auc_10))

# ---- 2c. Platform and geography ----
# counts colnames look like "PROJECT_RUN"; sample_meta has project + srr
sm <- sample_meta
sm$key <- paste0(sm$project, "_", sm$srr)
sm <- sm[!duplicated(sm$key), ]

m <- match(colnames(counts), sm$key)
cat(sprintf("[2c] matched %d of %d samples to sample_meta\n",
            sum(!is.na(m)), length(m)))

meta$instrument <- sm$instrument[m]
meta$geo_loc    <- sm$geo_loc_name[m]
meta$region     <- if ("region" %in% names(sm)) sm$region[m] else NA

ctrl_auc <- function(label, min_n = 100) {
  ok <- !is.na(label)
  tab <- sort(table(label[ok]), decreasing = TRUE)
  if (length(tab) < 2) return(NULL)
  target <- names(tab)[1]
  if (tab[1] < min_n) return(NULL)
  y_b <- as.integer(label == target & ok)
  p   <- oof_prob_binary(X_ctrl, y_b, folds)
  data.frame(target = target, n = sum(y_b),
             auc = as.numeric(auc(roc(y_b, p, quiet = TRUE))))
}

res_platform <- ctrl_auc(meta$instrument)
res_geo      <- ctrl_auc(meta$region)

cat(sprintf("[2c] platform (%s, n=%d): AUC %.3f\n",
            res_platform$target, res_platform$n, res_platform$auc))
if (!is.null(res_geo))
  cat(sprintf("[2c] geography (%s, n=%d): AUC %.3f\n",
              res_geo$target, res_geo$n, res_geo$auc))

# ---- 2d. Headline comparison table ----
p_dis <- oof_prob_binary(X_ctrl, y_disease, folds)
auc_dis <- as.numeric(auc(roc(y_disease, p_dis, quiet = TRUE)))

headline <- data.frame(
  Target   = c("Disease (healthy vs all-disease)",
               "Study (mean of top-10 one-vs-rest)",
               "Study (10-class, multiclass AUC)",
               "Platform (largest, one-vs-rest)",
               "Geography (largest, one-vs-rest)"),
  AUC      = round(c(auc_dis, mean(res_study$auc), auc_10,
                     res_platform$auc, if (is.null(res_geo)) NA else res_geo$auc), 4)
)
cat("\n[2d] 阳性对照对比:\n"); print(headline)

write.csv(headline,     "results/data/positive_controls.csv", row.names = FALSE)
write.csv(res_study,    "results/data/positive_controls_study.csv", row.names = FALSE)

# ---- 2e. Figure ----
pdf("results/figures/positive_controls.pdf", width = 7, height = 5)
par(mar = c(9, 5, 3, 1), las = 1)
bp <- barplot(headline$AUC, names.arg = NA, col = c("darkred", rep("steelblue", 4)),
              border = NA, ylim = c(0, 1), ylab = "AUC (pooled out-of-fold)",
              main = "Features predict study structure better than disease")
axis(1, at = bp, labels = FALSE)
text(bp, par("usr")[3] - 0.04, labels = headline$Target, srt = 35,
     adj = 1, xpd = TRUE, cex = 0.8)
text(bp, headline$AUC + 0.03, sprintf("%.3f", headline$AUC), cex = 0.9, font = 2)
abline(h = 0.5, lty = 2, col = "grey40")
dev.off()

# ============================================================
# #3 WITHIN–BETWEEN (MUNDLAK) DECOMPOSITION
#     Formally separates within-study from between-study disease effects
# ============================================================

mundlak <- function(abund, y, study, label = "") {
  df <- data.frame(abund = as.numeric(scale(abund)),
                   y     = as.integer(y),
                   study = study)
  sm  <- ave(df$y, df$study, FUN = mean)
  df$y_between <- sm
  df$y_within  <- df$y - sm

  n_within_studies <- sum(tapply(df$y, df$study, function(v) length(unique(v)) > 1))

  # within variation is zero everywhere -> within effect not identifiable
  if (n_within_studies == 0) {
    fit_b <- lm(abund ~ y_between, data = df)       # between-only fallback
    cb <- summary(fit_b)$coefficients
    return(list(label = label, n_within_studies = 0,
                within = NA_real_, within_lo = NA_real_, within_hi = NA_real_,
                between = cb["y_between", "Estimate"],
                between_lo = cb["y_between", "Estimate"] - 1.96 * cb["y_between", "Std. Error"],
                between_hi = cb["y_between", "Estimate"] + 1.96 * cb["y_between", "Std. Error"],
                note = "within effect not identifiable: no study contains both classes"))
  }

  fit <- lmer(abund ~ y_within + y_between + (1 | study), data = df, REML = TRUE)
  cf  <- summary(fit)$coefficients
  ci  <- suppressMessages(confint(fit, method = "Wald",
                                  parm = c("y_within", "y_between")))
  list(label = label, n_within_studies = n_within_studies,
       within     = cf["y_within",  "Estimate"],
       within_lo  = ci["y_within",  1], within_hi  = ci["y_within",  2],
       between    = cf["y_between", "Estimate"],
       between_lo = ci["y_between", 1], between_hi = ci["y_between", 2],
       note = "")
}

# ---- 3a. All-disease vs healthy, per cluster ----
cat("\n[3a] 研究内/研究间分解 (healthy vs all-disease):\n")
res_mundlak <- lapply(seq_len(ncol(X_clu)), function(c) {
  out <- mundlak(X_clu[, c], y_disease, meta$study,
                 label = colnames(X_clu)[c])
  data.frame(cluster = out$label, n_within_studies = out$n_within_studies,
             within = out$within, within_lo = out$within_lo, within_hi = out$within_hi,
             between = out$between, between_lo = out$between_lo, between_hi = out$between_hi,
             note = out$note)
}) %>% bind_rows()

print(res_mundlak[, c("cluster","n_within_studies","within","within_lo",
                      "within_hi","between")])
write.csv(res_mundlak, "results/data/mundlak_all_disease.csv", row.names = FALSE)

# ---- 3b. Per-disease diagnostics: how many studies have internal controls? ----
disease_levels <- setdiff(unique(meta$group), "healthy")
diag <- lapply(disease_levels, function(d) {
  sub <- meta[meta$group %in% c("healthy", d), ]
  n_ctrl <- sum(sapply(split(sub$group, sub$study),
                       function(v) length(unique(v)) == 2))
  data.frame(disease = d, n_samples = nrow(sub),
             n_studies = length(unique(sub$study)),
             n_studies_with_controls = n_ctrl)
}) %>% bind_rows()
cat("\n[3b] 各疾病的研究内对照情况:\n"); print(diag)
write.csv(diag, "results/data/within_study_controls.csv", row.names = FALSE)

# ---- 3c. Forest plot: within vs between coefficients ----
pdf("results/figures/mundlak_forest.pdf", width = 8, height = 5)
par(mar = c(5, 7, 3, 1), las = 1)
est <- res_mundlak$between; lo <- res_mundlak$between_lo; hi <- res_mundlak$between_hi
w_est <- res_mundlak$within; w_lo <- res_mundlak$within_lo; w_hi <- res_mundlak$within_hi

yr <- seq_len(nrow(res_mundlak))
plot(NA, xlim = range(c(lo, hi, 0), na.rm = TRUE), ylim = c(0.5, nrow(res_mundlak) + 0.5),
     yaxt = "n", xlab = "Standardized coefficient", ylab = "",
     main = "Within- vs between-study disease effect")
abline(v = 0, lty = 2, col = "grey40")
segments(lo, yr + 0.15, hi, yr + 0.15, col = "steelblue", lwd = 2)   # between
points(est, yr + 0.15, pch = 19, col = "steelblue")
segments(w_lo, yr - 0.15, w_hi, yr - 0.15, col = "darkred", lwd = 2) # within
points(w_est, yr - 0.15, pch = 19, col = "darkred")
axis(2, at = yr, labels = res_mundlak$cluster, cex.axis = 0.8)
legend("topright", legend = c("Between-study", "Within-study"),
       col = c("steelblue", "darkred"), pch = 19, lwd = 2, bty = "n", cex = 0.85)
dev.off()

# ---- 3d. Console summary ----
cat("\n=== 结论 ===\n")
n0 <- sum(res_mundlak$n_within_studies == 0)
cat(sprintf("10 个聚类中，%d 个在研究内无疾病变异（within 不可估计）。\n", n0))
cat(sprintf("between-study 系数均值 = %.3f；within 可估计的聚类数 = %d。\n",
            mean(res_mundlak$between, na.rm = TRUE),
            sum(!is.na(res_mundlak$within))))
cat("各疾病含内部对照的研究数见 [3b]；若全为 0，则研究内疾病效应在本数据中不可识别，\n")
cat("这本身即为结论：全部疾病变异均为研究间变异。\n")