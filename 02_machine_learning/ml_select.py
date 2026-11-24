# -*- coding: utf-8 -*-
"""机器学习筛选：LASSO + SVM-RFE + 随机森林，取交集，10折交叉验证 AUC"""
import csv, json
import numpy as np
from sklearn.linear_model import LogisticRegressionCV
from sklearn.svm import SVC
from sklearn.feature_selection import RFECV
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

BASE = "/root/workspace/.tmp/geo/"
rows = list(csv.reader(open(BASE + "train_GSE19188_58.csv")))
genes = rows[0][1:]
X = np.array([[float(v) for v in r[1:]] for r in rows[1:]])
y = np.array([1 if r[0] == "TUMOR" else 0 for r in rows[1:]])
print("X:", X.shape, "| TUMOR:", y.sum(), "NORMAL:", (1 - y).sum())

cv10 = StratifiedKFold(n_splits=10, shuffle=True, random_state=42)

# ---------- 1) LASSO ----------
print("\n[1/3] LASSO ...")
lasso = LogisticRegressionCV(
    Cs=30, penalty="l1", solver="liblinear", cv=cv10,
    scoring="accuracy", max_iter=5000, random_state=42)
lasso.fit(X, y)
c = np.abs(lasso.coef_).sum(axis=0)
lasso_genes = [g for g, v in zip(genes, c) if v > 0]
print(f"  C={lasso.C_[0]:.4f} -> {len(lasso_genes)} genes:", lasso_genes)

# ---------- 2) SVM-RFE ----------
print("\n[2/3] SVM-RFE ...")
svm_rfe = RFECV(
    estimator=SVC(kernel="linear", C=1.0), step=1,
    cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=42),
    scoring="accuracy", min_features_to_select=2, n_jobs=-1)
svm_rfe.fit(X, y)
n_opt = svm_rfe.n_features_
svm_genes = [g for g, k in zip(genes, svm_rfe.support_) if k]
print(f"  optimal features={n_opt} ->", svm_genes)
print("  CV accuracy by n_features:", [f"{n}:{a:.3f}" for n, a in
      zip(svm_rfe.cv_results_["n_features"][:12][::-1],
          svm_rfe.cv_results_["mean_test_score"][:12][::-1])])

# ---------- 3) 随机森林 ----------
print("\n[3/3] Random Forest ...")
rf = RandomForestClassifier(n_estimators=500, random_state=42, n_jobs=-1)
rf.fit(X, y)
imp = rf.feature_importances_
thr = imp.mean()
rf_genes = [g for g, v in zip(genes, imp) if v > thr]
print(f"  importance>mean({thr:.4f}) -> {len(rf_genes)} genes:", rf_genes)
top10 = sorted(zip(genes, imp), key=lambda t: -t[1])[:10]
print("  top10 importance:", [(g, round(v, 4)) for g, v in top10])

# ---------- 交集 ----------
inter = sorted(set(lasso_genes) & set(svm_genes) & set(rf_genes))
print("\n=== 三法交集:", len(inter), "个 ===")
print(inter)

# ---------- 交集基因的交叉验证 AUC ----------
if len(inter) >= 2:
    idx = [genes.index(g) for g in inter]
    Xs = X[:, idx]
    auc = cross_val_score(
        make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000)),
        Xs, y, cv=cv10, scoring="roc_auc")
    print(f"\n交集基因 10 折交叉验证 AUC = {auc.mean():.3f} ± {auc.std():.3f}")

with open(BASE + "ml_selection_result.json", "w") as f:
    json.dump({"lasso": lasso_genes, "svm_rfe": svm_genes, "rf": rf_genes,
               "rf_importance": dict(top10), "intersection": inter}, f, indent=1)
print("saved ml_selection_result.json")
