# GSE39582 Projesi — Paket Kurulumu (kaynak derleme, gnu17 ile)

options(repos = c(CRAN = "https://cloud.r-project.org"))

# CRAN paketleri
cran_pkgs <- c(
  "ggplot2", "dplyr", "tidyr", "readr", "stringr",
  "pheatmap", "RColorBrewer", "ggrepel",
  "survival", "survminer",
  "WGCNA", "flashClust",
  "reshape2", "gridExtra", "cowplot",
  "matrixStats", "dynamicTreeCut", "fastcluster",
  "BiocManager"
)

cat("CRAN paketleri kuruluyor...\n")
install.packages(cran_pkgs, type = "source")

# Bioconductor paketleri
cat("Bioconductor paketleri kuruluyor...\n")
BiocManager::install(c(
  "oligo",
  "hgu133plus2.db",
  "limma",
  "GEOquery",
  "Biobase",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot",
  "AnnotationDbi"
), ask = FALSE, type = "source")

# Kontrol
cat("\n--- Kurulum Kontrolü ---\n")
for (pkg in c("oligo","limma","GEOquery","WGCNA","clusterProfiler",
              "survival","survminer","ggplot2","hgu133plus2.db")) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  cat(sprintf("  %s %s\n", ifelse(ok, "[OK]", "[EKSIK]"), pkg))
}
cat("Tüm paketler kuruldu.\n")
