# GSE39582 — Adım 2: Diferansiyel Gen İfadesi (DGE) Analizi
# Önceki adımı çalıştırmış olmalısın: 01_preprocessing.R

library(limma)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

setwd("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
load("output/rdata/01_preprocessed.RData")

# ─── 1. GRUP ETİKETLERİNİ BELİRLE ─────────────────────────────────
# GSE39582: characteristics_ch1.1 → "Non Tumoral" = Normal, "discovery"/"validation" = Tumor

dataset_col <- "characteristics_ch1.1"
dataset_vals <- metadata_filt[[dataset_col]]

group <- ifelse(grepl("Non Tumoral", dataset_vals, ignore.case = TRUE),
                "Normal", "Tumor")
group <- factor(group, levels = c("Normal", "Tumor"))
names(group) <- rownames(metadata_filt)

cat(sprintf("\nGrup dağılımı:\n"))
print(table(group))

# Sınıf dağılımı grafiği
df_group <- as.data.frame(table(group))
p_group <- ggplot(df_group, aes(x = group, y = Freq, fill = group)) +
  geom_bar(stat = "identity", width = 0.5) +
  geom_text(aes(label = Freq), vjust = -0.3, size = 5) +
  scale_fill_manual(values = c("Normal" = "#2C7BB6", "Tumor" = "#D7191C")) +
  theme_classic() +
  labs(title = "Örnek Grubu Dağılımı", x = "", y = "Örnek Sayısı") +
  theme(legend.position = "none")
ggsave("output/plots/02a_group_distribution.png", p_group,
       width = 5, height = 4, dpi = 200)

# ─── 2. LİMMA İLE DGE ─────────────────────────────────────────────
cat("\nlimma DGE analizi yapılıyor...\n")

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

fit  <- lmFit(expr_hvg[, names(group)], design)
cont <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, cont)
fit2 <- eBayes(fit2)

results <- topTable(fit2, adjust = "BH", number = Inf, sort.by = "logFC")
cat(sprintf("Toplam gen sayısı: %d\n", nrow(results)))

# Filtrele
sig   <- results[results$adj.P.Val < 0.05 & abs(results$logFC) > 1, ]
up    <- sig[sig$logFC > 1, ]
down  <- sig[sig$logFC < -1, ]

cat(sprintf("Anlamlı gen: %d (up: %d, down: %d)\n", nrow(sig), nrow(up), nrow(down)))

# Tablo kaydet
write.csv(results, "output/tables/02_dge_all_genes.csv")
write.csv(up,      "output/tables/02_dge_upregulated.csv")
write.csv(down,    "output/tables/02_dge_downregulated.csv")

# ─── 3. VOLCANO PLOT ──────────────────────────────────────────────
cat("Volcano plot oluşturuluyor...\n")

results$status <- "NS"
results$status[results$adj.P.Val < 0.05 & results$logFC >  1] <- "Up"
results$status[results$adj.P.Val < 0.05 & results$logFC < -1] <- "Down"
results$status <- factor(results$status, levels = c("Up", "Down", "NS"))

# Etiketlenecek top-10 gen
label_genes <- c(head(rownames(up), 5), head(rownames(down), 5))
results$label <- ifelse(rownames(results) %in% label_genes, rownames(results), "")

p_volcano <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val),
                                  color = status, label = label)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_text_repel(size = 2.5, max.overlaps = 20, color = "black") +
  scale_color_manual(values = c("Up" = "#D7191C", "Down" = "#2C7BB6", "NS" = "grey60")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  theme_classic() +
  labs(title = "Volcano Plot — Tümör vs. Normal",
       x = "Log2 Fold Change", y = "-log10(adj. p-value)",
       color = "Düzenleme")

ggsave("output/plots/02b_volcano.png", p_volcano,
       width = 8, height = 6, dpi = 200)
cat("  → 02b_volcano.png kaydedildi\n")

# ─── 4. HEATMAP — TOP 50 GEN ───────────────────────────────────────
cat("Heatmap oluşturuluyor...\n")

top50 <- c(head(rownames(up), 25), head(rownames(down), 25))
top50 <- intersect(top50, rownames(expr_hvg))
mat50 <- expr_hvg[top50, names(group)]

# Ölçekle (z-score satır bazında)
mat50_z <- t(scale(t(mat50)))

# Annotation
ann_col <- data.frame(Grup = group)
rownames(ann_col) <- names(group)
ann_colors <- list(Grup = c(Normal = "#2C7BB6", Tumor = "#D7191C"))

png("output/plots/02c_heatmap_top50.png", width = 1400, height = 1000, res = 150)
pheatmap(mat50_z,
         annotation_col  = ann_col,
         annotation_colors = ann_colors,
         show_colnames   = FALSE,
         cluster_cols    = TRUE,
         cluster_rows    = TRUE,
         color           = colorRampPalette(c("#2C7BB6", "white", "#D7191C"))(100),
         main            = "Heatmap — Top-50 Diferansiyel Gen (Z-score)",
         fontsize_row    = 7)
dev.off()
cat("  → 02c_heatmap_top50.png kaydedildi\n")

# ─── 5. TOP-5 GEN — BOX + VIOLIN PLOT ─────────────────────────────
cat("Top-5 gen box/violin plotları oluşturuluyor...\n")

library(reshape2)
# Hem up hem down'dan top-5
top5_up   <- head(rownames(up), 5)
top5_down <- head(rownames(down), 5)
top10_genes <- c(top5_up, top5_down)

plot_gene_boxviolin <- function(gene, group_vec, expr_matrix, outdir) {
  df <- data.frame(
    expr  = as.numeric(expr_matrix[gene, names(group_vec)]),
    group = group_vec
  )

  # Wilcoxon testi
  wt  <- wilcox.test(expr ~ group, data = df)
  pval <- signif(wt$p.value, 3)
  stars <- ifelse(pval < 0.001, "***",
           ifelse(pval < 0.01,  "**",
           ifelse(pval < 0.05,  "*", "ns")))

  ymax <- max(df$expr) + 0.5

  # Box plot
  p_box <- ggplot(df, aes(x = group, y = expr, fill = group)) +
    geom_boxplot(outlier.size = 0.5, width = 0.5) +
    scale_fill_manual(values = c("Normal" = "#2C7BB6", "Tumor" = "#D7191C")) +
    annotate("text", x = 1.5, y = ymax,
             label = paste0("p = ", pval, " ", stars), size = 4) +
    annotate("segment", x = 1, xend = 2, y = ymax - 0.2, yend = ymax - 0.2) +
    theme_classic() +
    labs(title = gene, x = "", y = "Log2 İfade") +
    theme(legend.position = "none")

  ggsave(sprintf("%s/02d_boxplot_%s.png", outdir, gene), p_box,
         width = 4, height = 5, dpi = 200)

  # Violin plot
  p_vio <- ggplot(df, aes(x = group, y = expr, fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.3) +
    scale_fill_manual(values = c("Normal" = "#2C7BB6", "Tumor" = "#D7191C")) +
    theme_classic() +
    labs(title = gene, x = "", y = "Log2 İfade") +
    theme(legend.position = "none")

  ggsave(sprintf("%s/02e_violin_%s.png", outdir, gene), p_vio,
         width = 4, height = 5, dpi = 200)
}

for (g in top10_genes) {
  if (g %in% rownames(expr_hvg)) {
    plot_gene_boxviolin(g, group, expr_hvg, "output/plots")
    cat(sprintf("  → %s grafikleri kaydedildi\n", g))
  }
}

# ─── 6. KAYDET ──────────────────────────────────────────────────────
save(results, up, down, top5_up, top5_down, group,
     file = "output/rdata/02_dge_results.RData")

cat("\n=== ADIM 2 TAMAMLANDI ===\n")
cat("Üretilen dosyalar:\n")
cat("  output/tables/02_dge_all_genes.csv\n")
cat("  output/tables/02_dge_upregulated.csv\n")
cat("  output/tables/02_dge_downregulated.csv\n")
cat("  output/plots/02b_volcano.png\n")
cat("  output/plots/02c_heatmap_top50.png\n")
cat("  output/plots/02d_boxplot_<gen>.png (10 gen)\n")
cat("  output/plots/02e_violin_<gen>.png (10 gen)\n")
cat("\nSONRAKİ ADIM: scripts/03_survival.R\n")
