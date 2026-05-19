# GSE39582 — Adım 4: WGCNA Analizi
# Önceki adımları çalıştırmış olmalısın.
# UYARI: Bu script uzun sürer (~30-60 dk). Gece çalıştır.

library(WGCNA)
library(ggplot2)
library(dplyr)

setwd("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
load("output/rdata/01_preprocessed.RData")
load("output/rdata/02_dge_results.RData")

options(stringsAsFactors = FALSE)
enableWGCNAThreads()  # Çok çekirdek kullan

# ─── 1. VERİYİ HAZIRLA ─────────────────────────────────────────────
cat("Veri hazırlanıyor...\n")

# Transpoz: satır=örnek, sütun=gen
datExpr0 <- t(expr_hvg)

# Outlier gen ve örnekleri tespit et
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) {
  datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
}

# Örnek clustering (outlier örnekleri gör)
sampleTree <- hclust(dist(datExpr0), method = "average")
png("output/plots/04a_sample_clustering.png", width=1200, height=600, res=120)
plot(sampleTree, main="Örnek Clustering — Outlier Tespiti",
     xlab="", sub="", cex=0.3)
dev.off()
cat("  → 04a_sample_clustering.png kaydedildi\n")

# Gerekirse outlier örnekleri çıkar (ağaçtan görsel olarak belirle)
# cut_height <- 150  # Gerekirse bu satırı aç ve değeri ayarla
# keepSamples <- cutreeStatic(sampleTree, cutHeight=cut_height, minSize=10) == 1
# datExpr0 <- datExpr0[keepSamples, ]

datExpr <- datExpr0
cat(sprintf("WGCNA için kullanılan: %d örnek × %d gen\n",
            nrow(datExpr), ncol(datExpr)))

# ─── 2. SOFT-THRESHOLD POWER SEÇİMİ ────────────────────────────────
cat("Soft-threshold power analizi yapılıyor...\n")
powers <- c(1:20)
sft    <- pickSoftThreshold(datExpr, powerVector=powers, verbose=5,
                             networkType="unsigned")

# Seçim grafiği
png("output/plots/04b_softthreshold.png", width=1000, height=500, res=120)
par(mfrow=c(1,2))

plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     xlab="Soft Threshold (power)", ylab="Scale Free Topology Model Fit (R²)",
     type="n", main="Scale-free Topoloji Uyumu")
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     labels=powers, cex=0.9, col="red")
abline(h=0.80, col="red", lty=2)

plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)", ylab="Ortalama Bağlantı",
     type="n", main="Ortalama Bağlantı")
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=0.9, col="red")
dev.off()
cat("  → 04b_softthreshold.png kaydedildi\n")

# R² > 0.8 olan en küçük power değerini otomatik seç
r2_vals    <- -sign(sft$fitIndices[,3]) * sft$fitIndices[,2]
softPower  <- sft$fitIndices[which(r2_vals > 0.8)[1], 1]
if (is.na(softPower)) softPower <- 6  # Varsayılan
cat(sprintf("Seçilen soft-threshold power: %d\n", softPower))

# ─── 3. ADJACENCY VE TOM MATRİSİ ────────────────────────────────────
cat("Adjacency ve TOM matrisi hesaplanıyor (uzun sürebilir)...\n")

adjacency <- adjacency(datExpr, power=softPower, type="unsigned")
TOM       <- TOMsimilarity(adjacency)
dissTOM   <- 1 - TOM

# ─── 4. GEN CLUSTERING VE MODÜL TESPİTİ ────────────────────────────
cat("Gen clustering ve modüller oluşturuluyor...\n")

geneTree    <- hclust(as.dist(dissTOM), method="average")
minModSize  <- 30  # minimum modül büyüklüğü

dynamicMods <- cutreeDynamic(dendro=geneTree, distM=dissTOM,
                              deepSplit=2, pamRespectsDendro=FALSE,
                              minClusterSize=minModSize)
dynamicColors <- labels2colors(dynamicMods)

cat(sprintf("Tespit edilen modül sayısı: %d\n", length(unique(dynamicColors)) - 1))
print(table(dynamicColors))

# Modül birleştirme (çok benzer modülleri birleştir)
MEList  <- moduleEigengenes(datExpr, colors=dynamicColors)
MEs     <- MEList$eigengenes
MEDiss  <- 1 - cor(MEs)
METree  <- hclust(as.dist(MEDiss), method="average")

# Benzerlik eşiği = 0.25 (korelasyon > 0.75 ise birleştir)
merge   <- mergeCloseModules(datExpr, dynamicColors, cutHeight=0.25, verbose=3)
moduleColors <- merge$colors
MEs          <- merge$newMEs

cat(sprintf("Birleştirme sonrası modül sayısı: %d\n",
            length(unique(moduleColors)) - 1))

# Dendrogram + modül renk bandı
png("output/plots/04c_gene_dendrogram.png", width=1400, height=700, res=120)
plotDendroAndColors(geneTree,
                    cbind(dynamicColors, moduleColors),
                    c("Dinamik Ağaç Kesimi", "Birleştirilmiş Modüller"),
                    dendroLabels=FALSE, hang=0.03,
                    addGuide=TRUE, guideHang=0.05,
                    main="Gen Dendrogram ve Modül Renkleri")
dev.off()
cat("  → 04c_gene_dendrogram.png kaydedildi\n")

# ─── 5. MODÜL-TRAIT İLİŞKİSİ ────────────────────────────────────────
cat("Modül-trait ilişkisi hesaplanıyor...\n")

load("output/rdata/02_dge_results.RData")  # group değişkeni için

# Trait matrisi (sayısal olmalı)
trait_df <- data.frame(
  TumorStatus = as.numeric(group[rownames(datExpr)] == "Tumor")
)
rownames(trait_df) <- rownames(datExpr)

# Survival bilgisi varsa ekle
if (file.exists("output/rdata/03_survival_results.RData")) {
  load("output/rdata/03_survival_results.RData")
  common_s <- intersect(rownames(datExpr), rownames(meta_surv))
  if (length(common_s) > 10) {
    trait_df[common_s, "SurvivalTime"] <- surv_time[match(common_s, rownames(meta_surv))]
    trait_df[common_s, "SurvivalEvent"] <- surv_event[match(common_s, rownames(meta_surv))]
  }
}

# Modül-trait korelasyon
nSamples   <- nrow(datExpr)
moduleTraitCor  <- cor(MEs, trait_df[rownames(datExpr), , drop=FALSE], use="p")
moduleTraitPval <- corPvalueStudent(moduleTraitCor, nSamples)

# Heatmap
png("output/plots/04d_module_trait_heatmap.png", width=900, height=700, res=120)
textMatrix <- paste0(signif(moduleTraitCor, 2), "\n(",
                     signif(moduleTraitPval, 1), ")")
dim(textMatrix) <- dim(moduleTraitCor)
par(mar=c(6, 8.5, 3, 3))
labeledHeatmap(Matrix     = moduleTraitCor,
               xLabels    = colnames(trait_df),
               yLabels    = names(MEs),
               ySymbols   = names(MEs),
               colorLabels= FALSE,
               colors     = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text   = 0.8,
               zlim       = c(-1, 1),
               main       = "Modül-Trait İlişkisi")
dev.off()
cat("  → 04d_module_trait_heatmap.png kaydedildi\n")

# ─── 6. HUB GEN SEÇİMİ ──────────────────────────────────────────────
cat("Hub genler seçiliyor...\n")

# En ilginç modülü belirle (TumorStatus ile en yüksek korelasyon)
best_module_idx <- which.max(abs(moduleTraitCor[, "TumorStatus"]))
best_module     <- gsub("ME", "", rownames(moduleTraitCor)[best_module_idx])
cat(sprintf("En ilginç modül: %s (cor=%.2f)\n", best_module,
            moduleTraitCor[best_module_idx, "TumorStatus"]))

# Module Membership (MM) ve Gene Significance (GS)
module_genes_idx <- moduleColors == best_module
module_genes     <- colnames(datExpr)[module_genes_idx]

MM <- as.data.frame(cor(datExpr[, module_genes_idx], MEs, use="p"))
GS <- as.data.frame(cor(datExpr[, module_genes_idx],
                         trait_df[rownames(datExpr), "TumorStatus", drop=FALSE],
                         use="p"))

hub_df <- data.frame(
  gene = module_genes,
  MM   = MM[[paste0("ME", best_module)]],
  GS   = GS[[1]]
)

# MM > 0.7 ve |GS| > 0.3 filtresi ile hub genler
hub_genes_df <- hub_df %>%
  filter(abs(MM) > 0.7, abs(GS) > 0.3) %>%
  arrange(desc(abs(MM)))

cat(sprintf("Modül '%s' için hub gen sayısı: %d\n", best_module, nrow(hub_genes_df)))
print(head(hub_genes_df, 10))

write.csv(hub_genes_df, sprintf("output/tables/04_hub_genes_%s.csv", best_module),
          row.names=FALSE)

# MM vs GS scatter plot
p_mmgs <- ggplot(hub_df, aes(x=abs(MM), y=abs(GS))) +
  geom_point(alpha=0.5, color="grey60") +
  geom_point(data=hub_genes_df, aes(x=abs(MM), y=abs(GS)),
             color="#D7191C", size=2) +
  ggrepel::geom_text_repel(data=head(hub_genes_df, 10),
                            aes(x=abs(MM), y=abs(GS), label=gene),
                            size=2.5, max.overlaps=15) +
  geom_vline(xintercept=0.7, linetype="dashed") +
  geom_hline(yintercept=0.3, linetype="dashed") +
  theme_classic() +
  labs(title=sprintf("Hub Gen Seçimi — Modül: %s", best_module),
       x="Module Membership |MM|", y="Gene Significance |GS|")

ggsave(sprintf("output/plots/04e_hubgenes_%s.png", best_module),
       p_mmgs, width=7, height=6, dpi=200)
cat(sprintf("  → 04e_hubgenes_%s.png kaydedildi\n", best_module))

# ─── 7. CYTOSCAPE İÇİN EDGE LİSTESİ ─────────────────────────────────
cat("Cytoscape için edge listesi oluşturuluyor...\n")

# Seçilen modülün TOM alt matrisi
mod_TOM   <- TOM[module_genes_idx, module_genes_idx]
dimnames(mod_TOM) <- list(module_genes, module_genes)

# Yüksek TOM değerine sahip kenarları seç (ağı seyrekleştir)
# Top-500 kenar veya TOM > 0.1 (hangisi daha az kenar veriyorsa)
edge_list_all <- which(mod_TOM > 0, arr.ind=TRUE)
edge_df <- data.frame(
  fromNode = module_genes[edge_list_all[, 1]],
  toNode   = module_genes[edge_list_all[, 2]],
  weight   = mod_TOM[edge_list_all]
) %>%
  filter(fromNode != toNode) %>%        # Öz döngü yok
  filter(fromNode < toNode) %>%         # Tekrar yok
  arrange(desc(weight))

# TOM > 0.1 filtresi
edge_df_filt <- edge_df %>% filter(weight > 0.1)
if (nrow(edge_df_filt) > 1000) {
  edge_df_filt <- head(edge_df_filt, 1000)  # Max 1000 kenar
}

cat(sprintf("Cytoscape edge sayısı: %d\n", nrow(edge_df_filt)))
write.csv(edge_df_filt,
          sprintf("output/tables/04_cytoscape_edges_%s.csv", best_module),
          row.names=FALSE)

# Node listesi
node_df <- data.frame(
  nodeName     = module_genes,
  isHub        = module_genes %in% hub_genes_df$gene,
  connectivity = colSums(mod_TOM)
)
write.csv(node_df,
          sprintf("output/tables/04_cytoscape_nodes_%s.csv", best_module),
          row.names=FALSE)

cat(sprintf("  → Cytoscape dosyaları kaydedildi (modül: %s)\n", best_module))
cat("  Cytoscape'te File > Import > Network from File ile edge CSV'yi aç.\n")
cat("  Node listesini de import et ve 'connectivity' ile node büyüklüğünü ayarla.\n")

# ─── 8. KAYDET ──────────────────────────────────────────────────────
save(datExpr, moduleColors, MEs, best_module, hub_genes_df, module_genes,
     TOM, softPower, file="output/rdata/04_wgcna_results.RData")

cat("\n=== ADIM 4 TAMAMLANDI ===\n")
cat("Üretilen dosyalar:\n")
cat("  output/plots/04a_sample_clustering.png\n")
cat("  output/plots/04b_softthreshold.png\n")
cat("  output/plots/04c_gene_dendrogram.png\n")
cat("  output/plots/04d_module_trait_heatmap.png\n")
cat(sprintf("  output/plots/04e_hubgenes_%s.png\n", best_module))
cat(sprintf("  output/tables/04_hub_genes_%s.csv\n", best_module))
cat(sprintf("  output/tables/04_cytoscape_edges_%s.csv\n", best_module))
cat(sprintf("  output/tables/04_cytoscape_nodes_%s.csv\n", best_module))
cat("\nSONRAKİ ADIM: scripts/05_go_enrichment.R\n")
