# GSE39582 — Adım 5: GO Enrichment Analizi
# Önceki adımı çalıştırmış olmalısın: 04_wgcna.R

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)

setwd("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
load("output/rdata/04_wgcna_results.RData")

cat(sprintf("Seçilen modül: %s (%d gen)\n", best_module, length(module_genes)))

# ─── 1. GEN ID DÖNÜŞÜMÜ: SEMBOL → ENTREZ ───────────────────────────
cat("Gen ID dönüşümü yapılıyor...\n")

gene_df <- bitr(module_genes,
                fromType = "SYMBOL",
                toType   = "ENTREZID",
                OrgDb    = org.Hs.eg.db)

cat(sprintf("Dönüştürülen gen: %d / %d\n", nrow(gene_df), length(module_genes)))

# ─── 2. GO ENRICHMENT — BIOLOGICAL PROCESS ─────────────────────────
cat("GO Biological Process enrichment analizi yapılıyor...\n")

ego <- enrichGO(
  gene          = gene_df$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE  # ENTREZID → Sembol göster
)

cat(sprintf("Anlamlı GO terimi sayısı: %d\n", nrow(as.data.frame(ego))))

if (nrow(as.data.frame(ego)) == 0) {
  cat("UYARI: Hiç anlamlı GO terimi bulunamadı. p-value eşiğini gevşetiyor...\n")
  ego <- enrichGO(
    gene          = gene_df$ENTREZID,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.1,
    qvalueCutoff  = 0.5,
    readable      = TRUE
  )
}

# Tablo kaydet
ego_df <- as.data.frame(ego)
write.csv(ego_df, sprintf("output/tables/05_go_enrichment_%s.csv", best_module),
          row.names=FALSE)
cat("  → GO enrichment tablosu kaydedildi\n")

# ─── 3. BAR PLOT ────────────────────────────────────────────────────
cat("Bar plot oluşturuluyor...\n")

p_bar <- barplot(ego, showCategory=15, font.size=9) +
  labs(title = sprintf("GO Enrichment — Modül: %s\n(Biological Process)", best_module),
       x = "Gen Oranı", y = "GO Terimi") +
  theme(plot.title = element_text(size=11, hjust=0.5))

ggsave(sprintf("output/plots/05a_go_barplot_%s.png", best_module),
       p_bar, width=10, height=7, dpi=200)
cat(sprintf("  → 05a_go_barplot_%s.png kaydedildi\n", best_module))

# ─── 4. DOT PLOT ────────────────────────────────────────────────────
cat("Dot plot oluşturuluyor...\n")

p_dot <- dotplot(ego, showCategory=15, font.size=9) +
  labs(title = sprintf("GO Enrichment Dot Plot — Modül: %s", best_module)) +
  theme(plot.title = element_text(size=11, hjust=0.5))

ggsave(sprintf("output/plots/05b_go_dotplot_%s.png", best_module),
       p_dot, width=10, height=7, dpi=200)
cat(sprintf("  → 05b_go_dotplot_%s.png kaydedildi\n", best_module))

# ─── 5. NETWORK PLOT (Bonus) ────────────────────────────────────────
tryCatch({
  ego2 <- pairwise_termsim(ego)
  p_emap <- emapplot(ego2, showCategory=20, node_label="category") +
    labs(title="GO Term Network")
  ggsave(sprintf("output/plots/05c_go_network_%s.png", best_module),
         p_emap, width=10, height=8, dpi=200)
  cat(sprintf("  → 05c_go_network_%s.png kaydedildi\n", best_module))
}, error=function(e) cat("Network plot atlandı:", conditionMessage(e), "\n"))

# ─── 6. YORUM İÇİN TOP-5 TERİM YAZDIR ──────────────────────────────
cat("\n=== RAPORA YAZILACAK — TOP-5 GO TERİMİ ===\n")
top5_go <- head(ego_df[, c("Description", "GeneRatio", "p.adjust", "geneID")], 5)
print(top5_go)
cat("\nBu terimleri raporda 1 paragrafla yorumla:\n")
cat("Hangi biyolojik süreçler aktif? Kolorektal kanserle nasıl ilişkili?\n")

# ─── 7. KAYDET ──────────────────────────────────────────────────────
save(ego, ego_df, file="output/rdata/05_go_results.RData")

cat("\n=== ADIM 5 TAMAMLANDI ===\n")
cat("Üretilen dosyalar:\n")
cat(sprintf("  output/tables/05_go_enrichment_%s.csv\n", best_module))
cat(sprintf("  output/plots/05a_go_barplot_%s.png\n", best_module))
cat(sprintf("  output/plots/05b_go_dotplot_%s.png\n", best_module))
cat("\nTüm R analizleri tamamlandı!\n")
cat("Sonraki adım: scripts/06_ml_classification.py (Python)\n")
