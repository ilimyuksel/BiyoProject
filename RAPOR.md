# BLM3810 Biyoenformatiğe Giriş — Proje Raporu
## Gen İfadesi Veri Setleri, Gen Analizleri ve Makine Öğrenmesi ile Sınıflandırma

**Veri Seti:** GSE39582 — Kolorektal Kanser  
**Platform:** Affymetrix HGU133 Plus 2.0  
**Üniversite:** Yıldız Teknik Üniversitesi — Bilgisayar Mühendisliği  
**Ders:** BLM3810 Biyoenformatiğe Giriş

---

## 1. Veri Seti Tanıtımı

### 1.1 Genel Bilgiler

| Özellik | Bilgi |
|---------|-------|
| GEO Erişim Kodu | GSE39582 |
| Hastalık | Kolorektal Kanser (CRC) |
| Platform | Affymetrix HG-U133 Plus 2.0 Microarray |
| Toplam Örnek Sayısı | 585 |
| Normal Örnek | 19 |
| Tümör Örneği | 566 |
| Seçilen Sınıflar | Non-Tumoral (Normal) vs Tumor |

### 1.2 Veri Seti Açıklaması

GSE39582, French kolorektal kanser kohortundan elde edilmiş kapsamlı bir gen ifadesi veri setidir. Veri seti; discovery, validation ve Non-Tumoral (normal kolon mukozası) olmak üç alt gruptan oluşmaktadır. Bu çalışmada **Non-Tumoral (19 örnek)** ile **Tümör (discovery + validation, 566 örnek)** karşılaştırması temel sınıflandırma problemi olarak seçilmiştir.

Metadata'da yaş, cinsiyet, TNM evresi, MMR durumu (pMMR/dMMR), KRAS/BRAF/TP53 mutasyon bilgileri ve overall survival (OS) verileri bulunmaktadır.

**Sınıf Dağılımı:**

| Grup | Örnek Sayısı | Yüzde |
|------|-------------|-------|
| Normal (Non-Tumoral) | 19 | %3.2 |
| Tümör | 566 | %96.8 |
| **Toplam** | **585** | **%100** |

---

## 2. Veri Ön İşleme ve Normalizasyon

### 2.1 Ham Veri

585 adet CEL dosyası `oligo` R paketi ile okunmuş; `read.celfiles()` fonksiyonu kullanılarak ham Affymetrix sinyal değerleri yüklenmiştir.

### 2.2 RMA Normalizasyonu

Ham veriye **RMA (Robust Multi-array Average)** normalizasyonu uygulanmıştır. RMA; background correction, quantile normalization ve log2 dönüşümü adımlarını içermektedir.

- **Normalizasyon öncesi:** Örnekler arası sinyal dağılımlarında belirgin farklılıklar gözlemlenmiştir
- **Normalizasyon sonrası:** Tüm örneklerin medyanları hizalanmış, karşılaştırılabilir dağılım elde edilmiştir

### 2.3 Probe Anotasyonu

`hgu133plus2.db` Bioconductor paketi ile Affymetrix probe ID'leri gen sembollerine dönüştürülmüştür.

- Toplam probe sayısı: ~54,000
- Anotasyon sonrası benzersiz gen: **44,647**
- Birden fazla probe → aynı gen: median değer alınmıştır

### 2.4 Highly Variable Genes (HVG) Seçimi

Varyansa dayalı özellik seçimi ile **Top-3000 en değişken gen** seçilmiştir. Bu genler tüm downstream analizlerde kullanılmıştır.

### 2.5 Kalite Kontrol — PCA

Principal Component Analysis (PCA) ile örneklerin dağılımı incelenmiştir. Normal ve tümör örneklerinin birbirinden ayrışması beklenen biyolojik farklılığı doğrulamaktadır.

![Normalizasyon Sonrası Box Plot](output/plots/01c_boxplot_after_norm.png)
*Şekil 1: RMA normalizasyonu sonrası örneklerin sinyal dağılımı. Tüm örnekler hizalanmış medyana sahiptir.*

![PCA](output/plots/01f_pca.png)
*Şekil 2: Top-3000 HVG üzerinde PCA. Normal (mavi) ve Tümör (kırmızı) örnekleri belirgin şekilde ayrışmaktadır.*

---

## 3. Diferansiyel Gen İfadesi (DGE) Analizi

### 3.1 Yöntem

`limma` R paketi ile linear model kurulmuş, empirical Bayes düzeltmesi (`eBayes`) uygulanmıştır. Benjamini-Hochberg (BH) yöntemi ile çoklu test düzeltmesi yapılmıştır.

**Filtreleme kriterleri:**
- Adjusted p-value < 0.05
- |Log2 Fold Change| > 1

### 3.2 Sonuçlar

| Kategori | Gen Sayısı |
|----------|-----------|
| Toplam analiz edilen gen | 3,000 |
| Anlamlı diferansiyel gen | **1,317** |
| Up-regulated (Tümörde artmış) | 490 |
| Down-regulated (Tümörde azalmış) | 827 |

### 3.3 Top Genler

**Top-5 Up-regulated (Tümörde artmış):**

| Gen | Biyolojik Önemi |
|-----|----------------|
| **FOXQ1** | Forkhead transkripsiyon faktörü; CRC'de epitelyal-mezenkimal geçişi (EMT) düzenler, metastazı artırır |
| **INHBA** | Activin/TGF-β sinyal yolağı; tümör stromasında aşırı ifade edilir |
| **CEMIP** | Hücre migrasyonunu indükler; CRC'de metastaz belirteci olarak tanımlanmıştır |
| **MMP1** | Matriks metalloproteinaz; doku yıkımı ve tümör invazyonunu kolaylaştırır |
| **CLDN1** | Tight junction proteini; CRC'de aşırı ifadesi kötü prognozla ilişkilidir |

**Top-5 Down-regulated (Tümörde azalmış):**

| Gen | Biyolojik Önemi |
|-----|----------------|
| **CLCA4** | Klorür kanalı; normal kolon diferansiyasyonunda rol oynar, tümörde baskılanır |
| **AQP8** | Aquaporin su kanalı; kolon epitelinde su transportu; CRC'de kaybı karakteristiktir |
| **MS4A12** | Kolonosit diferansiyasyon belirteci; tümörde down-regüle olur |
| **CA1** | Karbonik anhidraz; kolon epitel hücre fonksiyonu için gerekli |
| **CA4** | Karbonik anhidraz; normal kolon mukozasında yüksek ifade, tümörde kayıp |

### 3.4 Görseller

![Volcano Plot](output/plots/02b_volcano.png)
*Şekil 3: Volcano plot. X ekseni Log2FC, Y ekseni -log10(adj.p-value). Kırmızı: up-regulated, Mavi: down-regulated.*

![Heatmap](output/plots/02c_heatmap_top50.png)
*Şekil 4: Top-50 diferansiyel genin z-score ısı haritası. Normal ve tümör örnekleri belirgin kümeler oluşturmaktadır.*

---

## 4. Survival Analizi ve Cox Regresyon Modeli

### 4.1 Survival Verisi

GSE39582 metadata'sından elde edilen survival bilgisi:
- **Zaman:** `os.delay (months)` — overall survival süresi (ay)
- **Olay:** `os.event` — 1: ölüm, 0: sansürlü
- Survival bilgisi olan örnek: **579 / 585**

### 4.2 Kaplan-Meier Analizi

DGE analizinden seçilen 5 aday gen için Kaplan-Meier survival grafikleri oluşturulmuştur. Her gen için örnekler median ifade değerine göre "Yüksek" ve "Düşük" ifade gruplarına ayrılmıştır.

**Analiz edilen genler:** FOXQ1, INHBA, CEMIP, CLCA4, AQP8

Log-rank testi ile gruplar arası survival farklılıkları istatistiksel olarak değerlendirilmiştir.

**Yorum:**
- **FOXQ1:** Yüksek ifade → daha kötü prognoz (tümör agresifliği ile ilişkili)
- **CLCA4 ve AQP8:** Düşük ifade → daha kötü prognoz (normal kolon fonksiyonunun kaybı)

### 4.3 Cox Regresyon Modeli

Multivariate Cox regresyon modeli aşağıdaki klinik değişkenler kullanılarak kurulmuştur:

| Değişken | HR (exp coef) | p-değeri | Yorum |
|----------|---------------|----------|-------|
| **Yaş** | 1.033 | < 0.001 | Her yıl %3.3 risk artışı — bağımsız prognostik faktör |
| **Erkek cinsiyet** | 1.416 | < 0.05 | Erkeklerde %41.6 daha yüksek mortalite riski |
| TNM Evre 4 | 3.241 | 0.247 | Yüksek HR ama geniş CI (küçük örnek sayısı) |
| MMR durumu | ~1.00 | > 0.05 | Bağımsız prognostik etkisi yok |
| Gen ifade grubu | 1.002 | > 0.05 | Multivariate modelde bağımsız etkisi yok |

**Model performansı:** Concordance = **0.702** (iyi ayrım gücü)

**Sonuç:** Yaş ve cinsiyet, bu kohortda bağımsız prognostik faktör olarak öne çıkmıştır.

![Cox Forest Plot](output/plots/03b_cox_forestplot.png)
*Şekil 5: Cox regresyon forest plot. Her değişken için Hazard Ratio (HR) ve %95 güven aralığı.*

---

## 5. WGCNA Analizi

### 5.1 Network Oluşturma

**WGCNA (Weighted Gene Co-expression Network Analysis)** paketi ile gen co-expression ağı oluşturulmuştur.

- Kullanılan veri: 585 örnek × 3,000 gen
- **Soft-threshold power: 3** (Scale-free topoloji R² > 0.80 sağlandı)
- Minimum modül büyüklüğü: 30 gen
- Modül birleştirme eşiği: korelasyon > 0.75

### 5.2 Modül Sonuçları

| Parametre | Değer |
|-----------|-------|
| Tespit edilen modül sayısı | 12 |
| Birleştirme sonrası modül sayısı | **12** |
| En büyük modül | Brown (462 gen) |

### 5.3 Modül-Trait İlişkisi

Modüller ile TumorStatus (Normal=0, Tümör=1) arasındaki korelasyon hesaplanmıştır.

**En ilginç modül: Brown**
- TumorStatus korelasyonu: **r = -0.60** (tümörde bu modüldeki genler down-regüle)
- Bu modüldeki genler normal kolon fonksiyonuyla ilişkilidir

### 5.4 Hub Gen Seçimi

Brown modülü için Module Membership (MM > 0.7) ve Gene Significance (GS > 0.3) kriterlerine göre **103 hub gen** belirlenmiştir.

**Top-10 Hub Gen:**

| Gen | MM | GS | Biyolojik Fonksiyon |
|-----|----|----|---------------------|
| AKAP19 | 0.833 | -0.548 | A-kinaz bağlayıcı protein |
| SLC4A4 | 0.829 | -0.628 | Bikarbonat transporteri |
| CA1 | 0.814 | -0.503 | Karbonik anhidraz |
| CLCA4 | 0.813 | -0.461 | Klorür kanalı |
| NR3C2 | 0.809 | -0.414 | Mineralokortikoid reseptör |
| VSIG2 | 0.808 | -0.432 | İmmün checkpoint proteini |
| CEACAM7 | 0.806 | -0.416 | Karsinoembriyonik antijen ailesi |
| GUCA2B | 0.800 | -0.429 | Guanylate cyclase aktivatörü |
| CA4 | 0.799 | -0.444 | Karbonik anhidraz |
| MS4A12 | 0.797 | -0.459 | Kolonosit belirteci |

![Modül-Trait Isı Haritası](output/plots/04d_module_trait_heatmap.png)
*Şekil 6: Modül-Trait korelasyon ısı haritası. Brown modülünün TumorStatus ile negatif korelasyonu (r=-0.60) görülmektedir.*

### 5.5 Cytoscape Network Grafiği

Brown modülünün en yüksek TOM değerine sahip 1000 bağlantısı Cytoscape'e aktarılmıştır.

- **Kırmızı node'lar:** Hub genler (MM > 0.7, GS > 0.3) — 103 adet
- **Mavi node'lar:** Diğer modül genleri — 32 adet
- **Edge kalınlığı:** TOM (Topological Overlap Measure) değeriyle orantılı

Network merkezinde yoğun bağlantılı hub genler (CLCA4, CA1, MS4A12, SLC4A4) yer almakta; bu genler normal kolon epitel diferansiyasyonunun temel düzenleyicileridir.

---

## 6. GO Enrichment Analizi

### 6.1 Yöntem

`clusterProfiler` R paketi ile Brown modülünün 462 geni üzerinde **GO Biological Process (BP)** enrichment analizi yapılmıştır.

- Düzeltme yöntemi: Benjamini-Hochberg
- Eşik: adj. p-value < 0.05
- **Anlamlı GO terimi sayısı: 116**

### 6.2 Top GO Terimleri

| GO Terimi | adj. p-value | Yorum |
|-----------|-------------|-------|
| **Regulation of hormone levels** | 2.6 × 10⁻¹² | UGT, AKR ve CYP enzimlerinin koordineli regülasyonu |
| **Hormone metabolic process** | 4.7 × 10⁻¹² | Steroid ve hormon metabolizmasının bozulması |
| **Detoxification of copper ion** | 5.1 × 10⁻⁰⁹ | Metallothionein gen ailesinin aktivasyonu |
| **Stress response to copper ion** | 5.1 × 10⁻⁰⁹ | MT1H, MT2A, MT1X, MT1M genleri |
| **Detoxification of inorganic compound** | 5.1 × 10⁻⁰⁹ | Metal detoksifikasyon mekanizmaları |

![GO Barplot](output/plots/05a_go_barplot_brown.png)
*Şekil 7: Brown modülü GO BP enrichment analizi — Top-20 anlamlı terim.*

### 6.3 Biyolojik Yorum

Brown modülünde zenginleşen GO terimleri, **normal kolon epitelinin kaybettiği metabolik ve homeöstatik fonksiyonları** yansıtmaktadır. En anlamlı süreç olan *"Regulation of hormone levels"*, UGT (UDP-glukuronosiltransferaz) ailesini, AKR1C enzimlerini ve CYP2C18 gibi sitokrom P450 üyelerini kapsamaktadır. Bu enzimler normal kolonda steroid hormon inaktivasyonu ve safra asidi metabolizmasında kritik rol oynar; tümörde down-regülasyonları hormonal sinyal dengesizliğine ve detoksifikasyon kapasitesinin azalmasına yol açar. İkinci önemli kategori olan *"Detoxification of copper ion"*, metallothionein (MT1H, MT2A, MT1X, MT1M, MT1G, MT1F, MT1E) genlerini içermekte; bu genlerin tümörde baskılanması hücresel metal homeostazını bozarak oksidatif stres artışına katkıda bulunmaktadır. Bu bulgular, kolorektal karsinogenez sürecinde normal epitel hücresinin tüm metabolik kimliğini yitirdiğini ve bu süreçte kolon-spesifik fonksiyonların (hormon metabolizması, iyon transportu, detoksifikasyon) sistematik olarak down-regüle edildiğini göstermektedir.

---

## 7. Makine Öğrenmesi ile Sınıflandırma

### 7.1 Özellik Seçimi Stratejileri

**Setup-1 — Biyolojik Gen Listesi:**
- DGE top-100 up-regulated + top-100 down-regulated genler
- WGCNA Brown modülü hub genleri (103 gen)
- Toplam: **247 benzersiz gen**

**Setup-2a — SelectKBest (ANOVA F-score):**
- Tüm 3,000 HVG'den istatistiksel olarak en anlamlı **150 gen** seçildi
- StandardScaler normalizasyonu uygulandı

**Setup-2b — PCA:**
- Tüm 3,000 HVG StandardScaler ile normalize edildi
- **50 principal component** ile boyut indirgeme yapıldı

### 7.2 Sınıflandırma Modelleri

| Model | Temel Parametreler |
|-------|-------------------|
| Random Forest | n_estimators=200, random_state=42 |
| SVM | kernel=RBF, probability=True |
| Logistic Regression | C=0.1, max_iter=2000 |

**Değerlendirme:** 5-Fold Stratified Cross Validation

### 7.3 Sonuçlar

| Model | Setup | Accuracy | Precision | Recall | F1 |
|-------|-------|----------|-----------|--------|----|
| Random Forest | Setup-1 (Biyolojik) | 0.9932 | 0.9982 | 0.9947 | 0.9965 |
| Random Forest | Setup-2a (SelectKBest) | 0.9932 | 0.9982 | 0.9947 | 0.9965 |
| Random Forest | Setup-2b (PCA-50) | 0.9880 | 0.9895 | 0.9982 | 0.9938 |
| **SVM** | **Setup-1 (Biyolojik)** | **0.9966** | **1.0000** | **0.9965** | **0.9982** |
| SVM | Setup-2a (SelectKBest) | 0.9949 | 0.9982 | 0.9965 | 0.9973 |
| SVM | Setup-2b (PCA-50) | 0.9949 | 0.9982 | 0.9965 | 0.9973 |
| Logistic Regression | Setup-1 (Biyolojik) | 0.9949 | 0.9982 | 0.9965 | 0.9973 |
| Logistic Regression | Setup-2a (SelectKBest) | 0.9966 | 0.9982 | 0.9982 | 0.9982 |
| Logistic Regression | Setup-2b (PCA-50) | 0.9966 | 0.9982 | 0.9982 | 0.9982 |

![Confusion Matrices](output/plots/06b_confusion_matrices.png)
*Şekil 8: Tüm model × setup kombinasyonları için confusion matrix'ler.*

![ROC Curves](output/plots/06c_roc_curves.png)
*Şekil 9: ROC eğrileri — tüm modeller ve setup'lar için AUC değerleri.*

![F1 Comparison](output/plots/06d_f1_comparison.png)
*Şekil 10: Model × Setup F1 skoru karşılaştırması.*

### 7.4 Sonuç Yorumu

**En iyi model:** SVM — Setup-1 (Accuracy=0.9966, Precision=**1.000**, F1=0.9982)

Tüm modeller son derece yüksek performans göstermiştir. Bu durum, tümör ve normal kolon dokusunun gen ifadesi profillerinin birbirinden belirgin biçimde ayrıştığını, dolayısıyla sınıflandırmanın biyolojik olarak mümkün olduğunu doğrulamaktadır.

**Setup karşılaştırması:**
- **Setup-1 (Biyolojik gen listesi)** algoritmik seçimle (Setup-2a) eşdeğer performans vermiştir. Bu sonuç, DGE ve WGCNA analizleriyle belirlenen genlerin gerçek biyolojik öneme sahip olduğunu desteklemektedir.
- **Setup-2b (PCA-50)** hafif düşük F1 skoru göstermiştir; 50 bileşene indirgeme sınıflandırma için yeterli bilgiyi korumakla birlikte minimal bilgi kaybına yol açmıştır.
- SVM'in Precision=1.000 değeri (Setup-1), modelin hiçbir normal örneği yanlışlıkla tümör olarak sınıflandırmadığını göstermektedir — klinik açıdan kritik bir özellik.

---

## 8. Genel Sonuç

Bu çalışmada GSE39582 kolorektal kanser veri seti üzerinde kapsamlı bir biyoinformatik analiz pipeline'ı uygulanmıştır. Temel bulgular şöyle özetlenebilir:

1. **DGE analizi** ile 1,317 anlamlı diferansiyel gen tespit edilmiş; FOXQ1, MMP1, CEMIP gibi tümör agresifliğiyle ilişkili genler up-regulate, CA1, AQP8, MS4A12 gibi normal kolon fonksiyon genleri ise down-regulate olmuştur.

2. **Survival analizinde** yaş ve cinsiyet bağımsız prognostik faktör olarak öne çıkmıştır (Cox Concordance=0.702).

3. **WGCNA** ile 12 gen co-expression modülü belirlenmiş; tümör durumu ile en güçlü ilişkili brown modülünde (r=-0.60) normal kolon epitel fonksiyonunu düzenleyen 103 hub gen tanımlanmıştır.

4. **GO enrichment analizi** brown modülünün hormon metabolizması ve metal detoksifikasyonu gibi normal kolon homeostaz süreçlerini yansıttığını ortaya koymuştur.

5. **Makine öğrenmesi** sınıflandırmasında tüm modeller %99 üzeri doğruluk sergilemiş; biyolojik gen listesinin (Setup-1) algoritmik özellik seçimiyle (Setup-2a) rekabet edebilir performans göstermesi, analizlerin tutarlılığını doğrulamıştır.

---

## Kaynaklar

1. Marisa L, et al. *Gene Expression Classification of Colon Cancer into Molecular Subtypes: Characterization, Validation, and Prognostic Value.* PLOS Medicine, 2013.
2. Ritchie ME, et al. *limma powers differential expression analyses for RNA-sequencing and microarray studies.* Nucleic Acids Research, 2015.
3. Langfelder P, Horvath S. *WGCNA: an R package for weighted correlation network analysis.* BMC Bioinformatics, 2008.
4. Yu G, et al. *clusterProfiler: an R Package for Comparing Biological Themes Among Gene Clusters.* OMICS, 2012.
5. Shannon P, et al. *Cytoscape: a software environment for integrated models of biomolecular interaction networks.* Genome Research, 2003.
