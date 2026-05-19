# GSE39582 — R'dan Python'a Veri Aktarımı
setwd("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
load("output/rdata/01_preprocessed.RData")
load("output/rdata/02_dge_results.RData")
load("output/rdata/04_wgcna_results.RData")

cat("Veriler yüklendi, CSV'ye aktarılıyor...\n")

# ── 1. GEN İFADESİ MATRİSİ (satır=örnek, sütun=gen) ──────────────
expr_t <- t(expr_hvg)  # 585 × 3000
write.csv(as.data.frame(expr_t), "output/tables/ml_expression_matrix.csv")
cat(sprintf("  → ml_expression_matrix.csv (%d örnek × %d gen)\n",
            nrow(expr_t), ncol(expr_t)))

# ── 2. GRUP ETİKETLERİ ────────────────────────────────────────────
label_df <- data.frame(
  sample = names(group),
  label  = as.character(group),  # "Tumor" / "Normal"
  label_num = as.integer(group) - 1  # 0=Normal, 1=Tumor
)
write.csv(label_df, "output/tables/ml_labels.csv", row.names = FALSE)
cat(sprintf("  → ml_labels.csv (Normal: %d, Tumor: %d)\n",
            sum(group == "Normal"), sum(group == "Tumor")))

# ── 3. SETUP-1 GEN LİSTESİ (biyolojik) ──────────────────────────
top_up   <- head(rownames(up),   100)
top_down <- head(rownames(down), 100)
hub_list <- hub_genes_df$gene

setup1_genes <- unique(c(top_up, top_down, hub_list))
setup1_genes <- setup1_genes[setup1_genes %in% colnames(expr_t)]

write.csv(data.frame(gene = setup1_genes),
          "output/tables/ml_setup1_genes.csv", row.names = FALSE)
cat(sprintf("  → ml_setup1_genes.csv (%d gen)\n", length(setup1_genes)))

# ── 4. ÖZET ──────────────────────────────────────────────────────
cat("\nPython için hazır dosyalar:\n")
cat("  output/tables/ml_expression_matrix.csv\n")
cat("  output/tables/ml_labels.csv\n")
cat("  output/tables/ml_setup1_genes.csv\n")
cat("Tamamlandı.\n")
