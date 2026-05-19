"""
GSE39582 — Makine Öğrenmesi ile Sınıflandırma
Tümör (1) vs Normal (0)

Setup-1: Biyolojik gen listesi (DGE up/down + WGCNA hub genler)
Setup-2: Algoritmik özellik seçimi (SelectKBest, PCA, LASSO)

Modeller: Random Forest, SVM, Logistic Regression
Değerlendirme: 5-Fold CV, Accuracy/Precision/Recall/F1, Confusion Matrix, ROC
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore")

from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import (accuracy_score, precision_score, recall_score,
                             f1_score, confusion_matrix, roc_curve, auc,
                             ConfusionMatrixDisplay)
import os

os.chdir("/Users/ilimyukselozsoy/Desktop/BiyoİnfoÖdev")
os.makedirs("output/plots", exist_ok=True)
os.makedirs("output/tables", exist_ok=True)

# ── 1. VERİ YÜKLE ────────────────────────────────────────────────
print("Veriler yükleniyor...")
expr   = pd.read_csv("output/tables/ml_expression_matrix.csv", index_col=0)
labels = pd.read_csv("output/tables/ml_labels.csv")
setup1_genes = pd.read_csv("output/tables/ml_setup1_genes.csv")["gene"].tolist()

# Eşleştir
common = labels["sample"].values
expr   = expr.loc[common]
y      = labels.set_index("sample").loc[common, "label_num"].values

print(f"  Matris: {expr.shape[0]} örnek × {expr.shape[1]} gen")
print(f"  Normal: {(y==0).sum()}, Tumor: {(y==1).sum()}")

X_full = expr.values

# Setup-1: biyolojik gen listesi
avail_genes = [g for g in setup1_genes if g in expr.columns]
X_setup1    = expr[avail_genes].values
print(f"  Setup-1 gen sayısı: {len(avail_genes)}")

# ── 2. MODELLER ──────────────────────────────────────────────────
models = {
    "Random Forest":       RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=-1),
    "SVM":                 SVC(kernel="rbf", probability=True, random_state=42),
    "Logistic Regression": LogisticRegression(max_iter=2000, random_state=42, C=0.1)
}

# Setup-2: iki farklı pipeline
def make_setup2a(model):
    return Pipeline([
        ("scaler",   StandardScaler()),
        ("selector", SelectKBest(f_classif, k=150)),
        ("clf",      model)
    ])

def make_setup2b(model):
    return Pipeline([
        ("scaler", StandardScaler()),
        ("pca",    PCA(n_components=50, random_state=42)),
        ("clf",    model)
    ])

cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

# ── 3. DEĞERLENDİRME FONKSİYONU ─────────────────────────────────
def evaluate(name, model, X, y, cv):
    y_pred = cross_val_predict(model, X, y, cv=cv, n_jobs=-1)
    y_prob = cross_val_predict(model, X, y, cv=cv, method="predict_proba", n_jobs=-1)[:, 1]
    return {
        "Model":     name,
        "Accuracy":  round(accuracy_score(y, y_pred), 4),
        "Precision": round(precision_score(y, y_pred, zero_division=0), 4),
        "Recall":    round(recall_score(y, y_pred, zero_division=0), 4),
        "F1":        round(f1_score(y, y_pred, zero_division=0), 4),
        "y_pred":    y_pred,
        "y_prob":    y_prob
    }

# ── 4. TÜM SETUP × MODEL KOMBİNASYONLARI ─────────────────────────
results = []
all_preds = {}

setups = {
    "Setup-1 (Biyolojik)":    X_setup1,
    "Setup-2a (SelectKBest)": None,   # pipeline içinde tüm X kullanılacak
    "Setup-2b (PCA-50)":      None
}

print("\nModeller çalıştırılıyor (5-Fold CV)...\n")

for model_name, base_model in models.items():
    print(f"  [{model_name}]")
    for setup_name in setups:
        print(f"    → {setup_name} ...", end=" ", flush=True)

        if setup_name == "Setup-1 (Biyolojik)":
            clf = base_model.__class__(**base_model.get_params())
            X_use = X_setup1
        elif setup_name == "Setup-2a (SelectKBest)":
            clf = make_setup2a(base_model.__class__(**base_model.get_params()))
            X_use = X_full
        else:  # Setup-2b PCA
            clf = make_setup2b(base_model.__class__(**base_model.get_params()))
            X_use = X_full

        res = evaluate(f"{model_name} | {setup_name}", clf, X_use, y, cv)
        results.append({
            "Model":     model_name,
            "Setup":     setup_name,
            "Accuracy":  res["Accuracy"],
            "Precision": res["Precision"],
            "Recall":    res["Recall"],
            "F1":        res["F1"]
        })
        all_preds[f"{model_name}|{setup_name}"] = res
        print(f"Acc={res['Accuracy']:.3f}  F1={res['F1']:.3f}")

# ── 5. METRİK TABLOSU ─────────────────────────────────────────────
df_results = pd.DataFrame(results)
df_results.to_csv("output/tables/06_ml_metrics.csv", index=False)
print("\n=== Karşılaştırmalı Metrik Tablosu ===")
print(df_results.to_string(index=False))

# Tablo grafiği
fig, ax = plt.subplots(figsize=(14, 5))
ax.axis("off")
tbl = ax.table(cellText=df_results.values,
               colLabels=df_results.columns,
               cellLoc="center", loc="center")
tbl.auto_set_font_size(False)
tbl.set_fontsize(9)
tbl.scale(1, 1.6)
for (row, col), cell in tbl.get_celld().items():
    if row == 0:
        cell.set_facecolor("#2C7BB6")
        cell.set_text_props(color="white", fontweight="bold")
    elif row % 2 == 0:
        cell.set_facecolor("#f0f4f8")
plt.title("Makine Öğrenmesi Sonuçları — GSE39582", fontsize=12,
          fontweight="bold", pad=10)
plt.tight_layout()
plt.savefig("output/plots/06a_metrics_table.png", dpi=200, bbox_inches="tight")
plt.close()
print("  → 06a_metrics_table.png kaydedildi")

# ── 6. CONFUSION MATRIX ────────────────────────────────────────────
print("\nConfusion matrix grafikleri oluşturuluyor...")
fig, axes = plt.subplots(3, 3, figsize=(14, 12))
axes = axes.flatten()
labels_str = ["Normal", "Tumor"]
idx = 0
for model_name in models:
    for setup_name in setups:
        key  = f"{model_name}|{setup_name}"
        pred = all_preds[key]["y_pred"]
        cm   = confusion_matrix(y, pred)
        disp = ConfusionMatrixDisplay(confusion_matrix=cm,
                                       display_labels=labels_str)
        disp.plot(ax=axes[idx], colorbar=False, cmap="Blues")
        axes[idx].set_title(f"{model_name}\n{setup_name}", fontsize=8)
        idx += 1

plt.suptitle("Confusion Matrix — Tüm Model ve Setup Kombinasyonları",
             fontsize=11, fontweight="bold")
plt.tight_layout()
plt.savefig("output/plots/06b_confusion_matrices.png", dpi=200, bbox_inches="tight")
plt.close()
print("  → 06b_confusion_matrices.png kaydedildi")

# ── 7. ROC CURVE ──────────────────────────────────────────────────
print("ROC curve grafikleri oluşturuluyor...")
colors = {"Random Forest": "#D7191C", "SVM": "#2C7BB6",
          "Logistic Regression": "#1A9641"}
ls_map = {"Setup-1 (Biyolojik)": "-",
          "Setup-2a (SelectKBest)": "--",
          "Setup-2b (PCA-50)": ":"}

fig, ax = plt.subplots(figsize=(9, 7))
for model_name in models:
    for setup_name in setups:
        key  = f"{model_name}|{setup_name}"
        prob = all_preds[key]["y_prob"]
        fpr, tpr, _ = roc_curve(y, prob)
        roc_auc = auc(fpr, tpr)
        short_setup = setup_name.split(" ")[0] + setup_name.split(" ")[1]
        ax.plot(fpr, tpr,
                color=colors[model_name],
                linestyle=ls_map[setup_name],
                linewidth=1.8,
                label=f"{model_name} {setup_name.split('(')[1].rstrip(')')} (AUC={roc_auc:.3f})")

ax.plot([0, 1], [0, 1], "k--", linewidth=1)
ax.set_xlabel("False Positive Rate", fontsize=12)
ax.set_ylabel("True Positive Rate", fontsize=12)
ax.set_title("ROC Curve — Tümör vs Normal\nGSE39582", fontsize=13, fontweight="bold")
ax.legend(fontsize=7.5, loc="lower right")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/plots/06c_roc_curves.png", dpi=200, bbox_inches="tight")
plt.close()
print("  → 06c_roc_curves.png kaydedildi")

# ── 8. F1 KARŞILAŞTIRMA BARPLOT ───────────────────────────────────
fig, ax = plt.subplots(figsize=(10, 5))
x      = np.arange(len(models))
width  = 0.25
setup_list = list(setups.keys())
bar_colors = ["#2C7BB6", "#FD8D3C", "#74C476"]

for i, setup_name in enumerate(setup_list):
    f1_vals = [df_results[(df_results.Model == m) &
                          (df_results.Setup == setup_name)]["F1"].values[0]
               for m in models]
    bars = ax.bar(x + i * width, f1_vals, width, label=setup_name,
                  color=bar_colors[i], alpha=0.85, edgecolor="white")
    for bar in bars:
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.005,
                f"{bar.get_height():.3f}", ha="center", va="bottom", fontsize=8)

ax.set_xticks(x + width)
ax.set_xticklabels(list(models.keys()), fontsize=10)
ax.set_ylabel("F1 Score", fontsize=11)
ax.set_ylim(0, 1.05)
ax.set_title("F1 Score Karşılaştırması — Model × Setup", fontsize=12, fontweight="bold")
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig("output/plots/06d_f1_comparison.png", dpi=200, bbox_inches="tight")
plt.close()
print("  → 06d_f1_comparison.png kaydedildi")

print("\n=== ADIM 6 TAMAMLANDI ===")
print("Üretilen dosyalar:")
print("  output/tables/06_ml_metrics.csv")
print("  output/plots/06a_metrics_table.png")
print("  output/plots/06b_confusion_matrices.png")
print("  output/plots/06c_roc_curves.png")
print("  output/plots/06d_f1_comparison.png")
print("\nTüm analizler tamamlandı! Rapor yazılabilir.")
