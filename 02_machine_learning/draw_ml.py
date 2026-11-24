# -*- coding: utf-8 -*-
"""多数票路线成图：三算法韦恩图 + 11基因签名 ROC 曲线"""
import csv, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Circle

font_manager.fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf") if hasattr(font_manager, "addfont") else None
plt.rcParams["font.family"] = ["Noto Sans CJK SC", "Noto Serif CJK JP", "sans-serif"]
plt.rcParams["axes.unicode_minus"] = False

BASE = "/root/workspace/.tmp/geo/"
res = json.load(open(BASE + "ml_selection_result.json"))
lasso, svm, rf = set(res["lasso"]), set(res["svm_rfe"]), set(res["rf"])
majority = sorted((lasso & svm) | (lasso & rf) | (svm & rf))
core = sorted(lasso & svm & rf)
print("majority:", majority, "| core:", core)

# ---------- 图1：韦恩图（手绘三圆） ----------
fig, ax = plt.subplots(figsize=(8, 7))
R = 1.0
centers = {"LASSO": (0.62, 1.55), "SVM-RFE": (1.38, 1.55), "随机森林": (1.0, 0.85)}
colors = {"LASSO": "#4C72B0", "SVM-RFE": "#DD8452", "随机森林": "#55A868"}
for name, (cx, cy) in centers.items():
    ax.add_patch(Circle((cx, cy), R, facecolor=colors[name], alpha=0.28, edgecolor=colors[name], lw=2))
    ax.text(cx, cy + R + 0.12, f"{name}\n({len({'LASSO': lasso, 'SVM-RFE': svm, '随机森林': rf}[name])}个)",
            ha="center", va="bottom", fontsize=13, fontweight="bold")

# 区域标签：仅 LASSO / 仅 SVM / 仅 RF
only = {"LASSO": lasso - svm - rf, "SVM-RFE": svm - lasso - rf, "随机森林": rf - lasso - svm}
pos = {"LASSO": (0.32, 1.62), "SVM-RFE": (1.68, 1.62), "随机森林": (1.0, 0.42)}
for k in only:
    ax.text(*pos[k], "\n".join(sorted(only[k])) if only[k] else "—",
            ha="center", va="center", fontsize=8.5, color="#333333")
# 两两交集
pair = {("LASSO", "SVM-RFE"): (lasso & svm) - rf, ("LASSO", "随机森林"): (lasso & rf) - svm,
        ("SVM-RFE", "随机森林"): (svm & rf) - lasso}
ppos = {("LASSO", "SVM-RFE"): (1.0, 1.72), ("LASSO", "随机森林"): (0.62, 1.02), ("SVM-RFE", "随机森林"): (1.38, 1.02)}
for k, genes in pair.items():
    if genes:
        ax.text(*ppos[k], "\n".join(sorted(genes)), ha="center", va="center", fontsize=8.5, color="#8B0000")
# 三法交集
ax.text(1.0, 1.32, "\n".join(core), ha="center", va="center", fontsize=11,
        fontweight="bold", color="#8B0000")
ax.text(1.0, -0.42, f"三法全票：{core[0]}\n多数票共识基因集（≥2/3）：{len(majority)} 个基因",
        ha="center", fontsize=11.5, fontweight="bold", color="#222222")
ax.set_xlim(-0.6, 2.6); ax.set_ylim(-0.7, 2.95)
ax.axis("off")
plt.tight_layout()
plt.savefig(BASE + "venn_ml.png", dpi=200, bbox_inches="tight")
plt.close()
print("venn_ml.png saved")

# ---------- 图2：ROC 曲线（10 折交叉验证 out-of-fold） ----------
rows = list(csv.reader(open(BASE + "train_GSE19188_58.csv")))
genes = rows[0][1:]
X = np.array([[float(v) for v in r[1:]] for r in rows[1:]])
y = np.array([1 if r[0] == "TUMOR" else 0 for r in rows[1:]])
idx = [genes.index(g) for g in majority]
Xs = X[:, idx]

from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_curve, auc

cv = StratifiedKFold(n_splits=10, shuffle=True, random_state=42)
prob = cross_val_predict(make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000)),
                         Xs, y, cv=cv, method="predict_proba")[:, 1]
fpr, tpr, _ = roc_curve(y, prob)
auc11 = auc(fpr, tpr)

# 单基因 ADRB2 对照
i2 = genes.index("ADRB2")
prob2 = cross_val_predict(make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000)),
                          X[:, [i2]], y, cv=cv, method="predict_proba")[:, 1]
fpr2, tpr2, _ = roc_curve(y, prob2)
auc2 = auc(fpr2, tpr2)

fig, ax = plt.subplots(figsize=(6.4, 6))
ax.plot(fpr, tpr, lw=2.4, color="#C0392B", label=f"11基因共识签名 (AUC={auc11:.3f})")
ax.plot(fpr2, tpr2, lw=2, color="#4C72B0", ls="--", label=f"ADRB2 单基因 (AUC={auc2:.3f})")
ax.plot([0, 1], [0, 1], lw=1, color="#999999", ls=":", label="随机猜测 (AUC=0.5)")
ax.set_xlabel("假阳性率 (1 - 特异度)", fontsize=12)
ax.set_ylabel("真阳性率 (灵敏度)", fontsize=12)
ax.set_title("训练集 GSE19188：肿瘤 vs 正常\n（10 折交叉验证）", fontsize=13)
ax.legend(loc="lower right", fontsize=11)
ax.set_xlim(-0.01, 1.01); ax.set_ylim(-0.01, 1.01)
plt.tight_layout()
plt.savefig(BASE + "roc_signature.png", dpi=200, bbox_inches="tight")
plt.close()
print(f"roc_signature.png saved | AUC 11基因={auc11:.3f}, ADRB2={auc2:.3f}")

json.dump({"majority": majority, "core": core, "auc11": auc11, "auc_adrb2": auc2},
          open(BASE + "ml_majority_final.json", "w"), indent=1)
