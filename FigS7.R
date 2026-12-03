# ============================================================
# Supplementary Figure S7: supporting panels
#   A. Pooled OOF ROC (genus vs cluster + genus)
#   B. Sample-level bootstrap ΔAUC (for comparison with Fig 5C)
#   C. R² per cluster
# ============================================================

pdf("results/figures/Supplementary_Figure_S7.pdf", width = 14, height = 5)
par(mfrow = c(1, 3), mar = c(5, 5, 3.5, 1.5), las = 1)

# ---------- S7A: Pooled OOF ROC ----------
plot(roc_genus, col = "grey40", lwd = 2, legacy.axes = TRUE,
     main = "S7A. ROC (pooled out-of-fold)")
plot(roc_combo, col = "red", lwd = 2, add = TRUE)
legend("bottomright",
       legend = c(sprintf("Top-50 genus (AUC = %.3f)", auc_pooled(y, p_F2)),
                  sprintf("Cluster + genus (AUC = %.3f)", auc_pooled(y, p_F4))),
       col = c("grey40", "red"), lty = 1, lwd = 2,
       bty = "n", cex = 0.9)

# ---------- S7B: Sample-level bootstrap ----------
hist(d_boot_sample, breaks = 40,
     col = "steelblue", border = "white", probability = TRUE,
     xlab = expression(Delta*AUC),
     main = "S7B. Sample-level bootstrap")
abline(v = delta_auc, col = "red", lwd = 2)
abline(v = ci_sample, col = "red", lwd = 2, lty = 2)
legend("topright",
       legend = c(sprintf("observed = %.4f", delta_auc),
                  sprintf("95%% CI [%.4f, %.4f]",
                          ci_sample[1], ci_sample[2])),
       col = "red", lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85)

# ---------- S7C: R² per cluster ----------
barplot(r2_per_cluster, names.arg = paste0("C", 1:10),
        col = "darkseagreen", border = NA,
        ylab = expression(R^2), ylim = c(0, 1),
        main = "S7C. Cluster abundance explained by genus")
abline(h = mean(r2_per_cluster), col = "red", lty = 2, lwd = 1.5)
mtext(sprintf("mean R² = %.3f", mean(r2_per_cluster)),
      side = 3, line = -1.5, adj = 0.95, col = "red", cex = 0.9)

dev.off()