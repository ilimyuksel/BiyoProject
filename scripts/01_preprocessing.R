# GSE39582 — Adım 1: Veri Ön İşleme ve Normalizasyon
# Çıktılar: output/plots/ ve output/rdata/

library(oligo)
library(hgu133plus2.db)
library(GEOquery)
library(ggplot2)
library(dplyr)
library(reshape2)
library(Biobase)

setwd("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
dir.create("output/plots", recursive = TRUE, showWarnings = FALSE)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/rdata", recursive = TRUE, showWarnings = FALSE)

# ─── 1. CEL DOSYALARINI OKU ─────────────────────────────────────
cat("CEL dosyaları okunuyor...\n")
cel_files <- list.celfiles("GSE39582_RAW/", full.names = TRUE, listGzipped = TRUE)
cat(sprintf("%d CEL dosyası bulundu.\n", length(cel_files)))

raw_data <- read.celfiles(cel_files)
cat("Raw data yüklendi.\n")

# ─── 2. NORMALIZASYON ÖNCESİ GÖRSELLEŞTİRME ─────────────────────
cat("Normalizasyon öncesi görseller oluşturuluyor...\n")

# Box plot — öncesi
raw_mat <- log2(exprs(raw_data))
sample_ids <- colnames(raw_mat)

# Uzun formata çevir (ggplot için)
df_raw <- melt(raw_mat[sample(nrow(raw_mat), 5000), ],
               varnames = c("probe", "sample"),
               value.name = "intensity")

p_box_before <- ggplot(df_raw, aes(x = sample, y = intensity)) +
  geom_boxplot(fill = "#E8897A", outlier.size = 0.2, outlier.alpha = 0.3) +
  theme_classic() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(title = "Normalizasyon Öncesi — Log2 Sinyal Dağılımı",
       x = "Örnekler", y = "Log2 İntensity")

ggsave("output/plots/01a_boxplot_before_norm.png", p_box_before,
       width = 14, height = 5, dpi = 200)
cat("  → 01a_boxplot_before_norm.png kaydedildi\n")

# Density plot — öncesi
p_dens_before <- ggplot(df_raw, aes(x = intensity, group = sample)) +
  geom_density(alpha = 0.3, color = "#E8897A", linewidth = 0.3) +
  theme_classic() +
  labs(title = "Normalizasyon Öncesi — Yoğunluk Dağılımı",
       x = "Log2 İntensity", y = "Yoğunluk")

ggsave("output/plots/01b_density_before_norm.png", p_dens_before,
       width = 8, height = 5, dpi = 200)
cat("  → 01b_density_before_norm.png kaydedildi\n")

# ─── 3. RMA NORMALİZASYONU ─────────────────────────────────────
cat("RMA normalizasyonu yapılıyor...\n")
norm_data <- rma(raw_data)
expr_mat  <- exprs(norm_data)
cat(sprintf("Normalizasyon tamamlandı: %d probe × %d örnek\n",
            nrow(expr_mat), ncol(expr_mat)))

# ─── 4. NORMALİZASYON SONRASI GÖRSELLEŞTİRME ─────────────────────
df_norm <- melt(expr_mat[sample(nrow(expr_mat), 5000), ],
                varnames = c("probe", "sample"),
                value.name = "intensity")

p_box_after <- ggplot(df_norm, aes(x = sample, y = intensity)) +
  geom_boxplot(fill = "#6BAED6", outlier.size = 0.2, outlier.alpha = 0.3) +
  theme_classic() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(title = "Normalizasyon Sonrası — RMA",
       x = "Örnekler", y = "Log2 İntensity")

ggsave("output/plots/01c_boxplot_after_norm.png", p_box_after,
       width = 14, height = 5, dpi = 200)
cat("  → 01c_boxplot_after_norm.png kaydedildi\n")

p_dens_after <- ggplot(df_norm, aes(x = intensity, group = sample)) +
  geom_density(alpha = 0.3, color = "#6BAED6", linewidth = 0.3) +
  theme_classic() +
  labs(title = "Normalizasyon Sonrası — Yoğunluk Dağılımı (RMA)",
       x = "Log2 İntensity", y = "Yoğunluk")

ggsave("output/plots/01d_density_after_norm.png", p_dens_after,
       width = 8, height = 5, dpi = 200)
cat("  → 01d_density_after_norm.png kaydedildi\n")

# ─── 5. ANOTASYON: PROBE ID → GEN SEMBOLÜ ─────────────────────────
cat("Gen sembolü anotasyonu yapılıyor...\n")

probe_ids   <- rownames(expr_mat)
gene_symbols <- mapIds(hgu133plus2.db,
                       keys    = probe_ids,
                       column  = "SYMBOL",
                       keytype = "PROBEID",
                       multiVals = "first")

# NA ve duplikat olmayan genleri seç
keep        <- !is.na(gene_symbols)
expr_ann    <- expr_mat[keep, ]
rownames(expr_ann) <- gene_symbols[keep]

# Duplikat gen sembolü varsa median al
expr_ann <- as.data.frame(expr_ann)
expr_ann$gene <- rownames(expr_ann)
expr_ann <- expr_ann %>%
  group_by(gene) %>%
  summarise(across(everything(), median), .groups = "drop")

gene_names  <- expr_ann$gene
expr_ann    <- as.matrix(expr_ann[, -1])
rownames(expr_ann) <- gene_names

cat(sprintf("Anotasyon tamamlandı: %d benzersiz gen\n", nrow(expr_ann)))

# ─── 6. METADATA İNDİR ─────────────────────────────────────────────
cat("Metadata indiriliyor (GEO'dan)...\n")
options(timeout = 600)  # 10 dakika timeout
gse_dir  <- "output/rdata"
gse      <- getGEO("GSE39582", GSEMatrix = TRUE, AnnotGPL = FALSE,
                   destdir = gse_dir)
metadata <- pData(gse[[1]])

# Örnek isimlerini eşleştir
# CEL dosya isimleri GSM... ile başlıyor
cel_sample_names <- gsub(".*/(GSM[0-9]+)_.*", "\\1", cel_files)
colnames(expr_ann) <- cel_sample_names

# Metadata'yı filtrele ve sırala
common_samples <- intersect(cel_sample_names, rownames(metadata))
metadata_filt  <- metadata[common_samples, ]
expr_filt      <- expr_ann[, common_samples]

cat(sprintf("Eşleşen örnek sayısı: %d\n", length(common_samples)))

# Grup bilgisini belirle (tümör/normal)
# GSE39582'de "characteristics_ch1" sütunlarına bak
cat("Metadata sütunları:\n")
print(colnames(metadata_filt))

# Tümör/Normal etiketini bul (karakteristik sütunlarını tara)
char_cols <- grep("characteristics", colnames(metadata_filt), value = TRUE)
for (col in char_cols) {
  cat(sprintf("\n[%s] örnek değerler:\n", col))
  print(head(unique(metadata_filt[[col]]), 10))
}

# ─── 7. HVG — TOP 3000 GEN ─────────────────────────────────────────
cat("\nTop-3000 HVG seçiliyor...\n")
gene_vars  <- apply(expr_filt, 1, var)
top3000    <- names(sort(gene_vars, decreasing = TRUE))[1:3000]
expr_hvg   <- expr_filt[top3000, ]

cat(sprintf("HVG seçimi tamamlandı: %d gen × %d örnek\n",
            nrow(expr_hvg), ncol(expr_hvg)))

# Varyans dağılım grafiği
df_var <- data.frame(
  rank     = seq_along(gene_vars),
  variance = sort(gene_vars, decreasing = TRUE)
)
p_var <- ggplot(df_var, aes(x = rank, y = variance)) +
  geom_line(color = "#2C7BB6") +
  geom_vline(xintercept = 3000, color = "red", linetype = "dashed") +
  annotate("text", x = 3200, y = max(df_var$variance) * 0.9,
           label = "Top-3000\nkesimi", color = "red", hjust = 0, size = 3) +
  scale_x_log10() +
  theme_classic() +
  labs(title = "Gen Varyans Dağılımı — HVG Seçimi",
       x = "Gen Sıralaması (log10)", y = "Varyans")

ggsave("output/plots/01e_hvg_variance.png", p_var,
       width = 8, height = 5, dpi = 200)
cat("  → 01e_hvg_variance.png kaydedildi\n")

# ─── 8. PCA ──────────────────────────────────────────────────────────
cat("PCA yapılıyor...\n")
pca_res <- prcomp(t(expr_hvg), scale. = TRUE)
pca_df  <- data.frame(
  PC1    = pca_res$x[, 1],
  PC2    = pca_res$x[, 2],
  sample = rownames(pca_res$x)
)

# Varyans açıklama yüzdeleri
var_exp <- round(summary(pca_res)$importance[2, 1:2] * 100, 1)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2)) +
  geom_point(size = 1.5, alpha = 0.7, color = "#2C7BB6") +
  theme_classic() +
  labs(title = "PCA — Top-3000 HVG",
       x = sprintf("PC1 (%s%%)", var_exp[1]),
       y = sprintf("PC2 (%s%%)", var_exp[2]))

ggsave("output/plots/01f_pca.png", p_pca,
       width = 7, height = 6, dpi = 200)
cat("  → 01f_pca.png kaydedildi\n")

# ─── 9. KAYDET ──────────────────────────────────────────────────────
cat("RData kaydediliyor...\n")
save(expr_ann, expr_filt, expr_hvg, metadata_filt, gene_vars,
     file = "output/rdata/01_preprocessed.RData")

cat("\n=== ADIM 1 TAMAMLANDI ===\n")
cat("Üretilen dosyalar:\n")
cat("  output/rdata/01_preprocessed.RData\n")
cat("  output/plots/01a_boxplot_before_norm.png\n")
cat("  output/plots/01b_density_before_norm.png\n")
cat("  output/plots/01c_boxplot_after_norm.png\n")
cat("  output/plots/01d_density_after_norm.png\n")
cat("  output/plots/01e_hvg_variance.png\n")
cat("  output/plots/01f_pca.png\n")
cat("\nSONRAKİ ADIM: scripts/02_dge.R\n")
