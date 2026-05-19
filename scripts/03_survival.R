# GSE39582 — Adım 3: Survival Analizi + Cox Regresyon
# Önceki adımı çalıştırmış olmalısın: 02_dge.R

library(survival)
library(survminer)
library(ggplot2)
library(dplyr)

setwd("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
load("output/rdata/01_preprocessed.RData")
load("output/rdata/02_dge_results.RData")

# ─── 1. SURVIVAL BİLGİSİNİ METADATA'DAN ÇEK ────────────────────────
# GSE39582 sütun isimleri (01_preprocessing.R çıktısından kesinleşti):
# characteristics_ch1.14 → os.delay (months)
# characteristics_ch1.13 → os.event (0/1)
time_col  <- "characteristics_ch1.14"
event_col <- "characteristics_ch1.13"

surv_time_raw  <- metadata_filt[[time_col]]
surv_event_raw <- metadata_filt[[event_col]]

# "os.delay (months): 131" formatından sayıyı çıkar
surv_time  <- suppressWarnings(as.numeric(gsub(".*:\\s*", "", surv_time_raw)))
surv_event <- suppressWarnings(as.numeric(gsub(".*:\\s*", "", surv_event_raw)))

cat(sprintf("Zaman sütunu: %s\nOlay sütunu: %s\n", time_col, event_col))

# Survival bilgisi olan örnekleri tut
valid <- !is.na(surv_time) & !is.na(surv_event)
cat(sprintf("\nSurvival bilgisi olan örnek: %d / %d\n", sum(valid), length(valid)))

meta_surv <- metadata_filt[valid, ]
surv_time  <- surv_time[valid]
surv_event <- surv_event[valid]
expr_surv  <- expr_hvg[, rownames(meta_surv)]

# ─── 2. KAPLAN-MEIER — HER GEN İÇİN ────────────────────────────────
# DGE'den top-5 aday: hem up hem down'dan
km_genes <- c(head(top5_up, 3), head(top5_down, 2))
# Yalnızca up veya yalnızca down ise karşı gruptan ekle (ödev şartı)
if (all(km_genes %in% top5_up)) {
  km_genes <- c(km_genes[1:4], top5_down[1])
}
km_genes <- intersect(km_genes, rownames(expr_surv))
cat(sprintf("\nKM analizi için seçilen genler: %s\n", paste(km_genes, collapse=", ")))

km_plots <- list()
for (gene in km_genes) {
  expr_vec <- as.numeric(expr_surv[gene, ])
  grp      <- ifelse(expr_vec > median(expr_vec), "Yüksek", "Düşük")
  grp      <- factor(grp, levels = c("Düşük", "Yüksek"))

  df_km   <- data.frame(time=surv_time, event=surv_event, group=grp)
  surv_obj <- Surv(df_km$time, df_km$event)
  fit      <- survfit(surv_obj ~ group, data=df_km)

  p_km <- ggsurvplot(
    fit, data = df_km,
    pval        = TRUE,
    pval.size   = 4,
    risk.table  = TRUE,
    conf.int    = TRUE,
    palette     = c("#2C7BB6", "#D7191C"),
    legend.labs = c("Düşük İfade", "Yüksek İfade"),
    title       = sprintf("Kaplan-Meier — %s", gene),
    xlab        = "Süre (Ay)",
    ylab        = "Genel Sağkalım Olasılığı",
    ggtheme     = theme_classic()
  )

  fname <- sprintf("output/plots/03a_km_%s.png", gene)
  png(fname, width=800, height=700, res=120)
  print(p_km)
  dev.off()
  cat(sprintf("  → %s kaydedildi\n", fname))
  km_plots[[gene]] <- p_km
}

# ─── 3. COX REGRESYON MODELİ ────────────────────────────────────────
cat("\nCox regresyon modeli kuruluyor...\n")

# Klinik değişkenleri metadata'dan çek
# GSE39582'de mevcut olan tipik değişkenler:
# GSE39582 klinik sütunlar (kesinleşmiş):
age_col   <- "characteristics_ch1.3"   # age.at.diagnosis (year): 69
sex_col   <- "characteristics_ch1.2"   # Sex: Male / Female
stage_col <- "characteristics_ch1.4"   # tnm.stage: 2
msi_col   <- "characteristics_ch1.15"  # mmr.status: pMMR / dMMR

cat(sprintf("Klinik sütunlar:\n  Yaş: %s\n  Cinsiyet: %s\n  Evre: %s\n  MMR: %s\n",
            age_col, sex_col, stage_col, msi_col))

# En anlamlı KM geni ile Cox kur
best_gene <- km_genes[1]
gene_expr_vec <- as.numeric(expr_surv[best_gene, ])
gene_group    <- ifelse(gene_expr_vec > median(gene_expr_vec), "High", "Low")

cox_df <- data.frame(
  time       = surv_time,
  event      = surv_event,
  gene_group = factor(gene_group, levels = c("Low", "High")),
  age        = suppressWarnings(as.numeric(gsub(".*:\\s*", "", meta_surv[[age_col]]))),
  sex        = as.factor(gsub(".*:\\s*", "", meta_surv[[sex_col]])),
  stage      = as.factor(gsub(".*:\\s*", "", meta_surv[[stage_col]])),
  mmr        = as.factor(gsub(".*:\\s*", "", meta_surv[[msi_col]]))
)

# Eksik değerleri temizle
cox_df <- cox_df[complete.cases(cox_df), ]
cat(sprintf("Cox modeli için kullanılan örnek: %d\n", nrow(cox_df)))

cox_model <- coxph(Surv(time, event) ~ gene_group + age + sex + stage + mmr,
                   data = cox_df)

cat("\nCox Model Özeti:\n")
print(summary(cox_model))

# Forest plot
p_forest <- ggforest(cox_model, data = cox_df,
                     main = sprintf("Cox Regresyon — Forest Plot\n(Gen: %s)", best_gene))

ggsave("output/plots/03b_cox_forestplot.png", p_forest,
       width = 9, height = 6, dpi = 200)
cat("  → 03b_cox_forestplot.png kaydedildi\n")

# ─── 4. KAYDET ──────────────────────────────────────────────────────
save(km_genes, cox_model, cox_df, surv_time, surv_event, meta_surv, expr_surv,
     file = "output/rdata/03_survival_results.RData")

cat("\n=== ADIM 3 TAMAMLANDI ===\n")
cat("Üretilen dosyalar:\n")
cat(sprintf("  output/plots/03a_km_<gen>.png (%d grafik)\n", length(km_genes)))
cat("  output/plots/03b_cox_forestplot.png\n")
cat("\nSONRAKİ ADIM: scripts/04_wgcna.R\n")
