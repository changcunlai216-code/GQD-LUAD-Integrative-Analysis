# -*- coding: utf-8 -*-
"""最终版：标准化 NuSVR 反卷积 442 样本 -> 比例表 + 11基因x22免疫细胞 Spearman 热图"""
import gzip, json, time
import numpy as np

BASE = "/root/workspace/.tmp/geo/"
SIGNATURE = ["ADRB2","AKR1B10","ALOX5AP","CA2","CAT","CAV1",
             "CDKN2A","MMP3","NCF1","OLR1","TOP2A"]

def log(*a): print(*a, flush=True)

# 样本名
samples = None
with gzip.open(BASE + "GSE72094_matrix.txt.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            continue
        p = line.rstrip("\n").split("\t")
        if p[0].strip('"') == "ID_REF":
            samples = [s.strip().strip('"') for s in p[1:]]
            break
log("samples:", len(samples))

Sm = np.load(BASE + "Sm_72094.npy")   # 483 LM22基因 x 442样本（中位数标准化后）
Ss = np.load(BASE + "Ss_22.npy")      # 483 x 22
cells = json.load(open(BASE + "cells22.json"))

# 特征列标准化（等价拟合，权重可还原）
mu, sd = Ss.mean(axis=0), Ss.std(axis=0); sd[sd == 0] = 1.0
X = (Ss - mu) / sd

from sklearn.svm import NuSVR
t0 = time.time()
F = []
for j in range(Sm.shape[1]):
    r = NuSVR(C=1.0, nu=0.5, kernel="linear", tol=1e-3).fit(X, Sm[:, j])
    w = np.maximum(r.coef_.ravel() / sd, 0)
    F.append(w / w.sum() if w.sum() > 0 else np.zeros(len(cells)))
    if (j + 1) % 100 == 0:
        log("deconvolved", j + 1)
F = np.array(F)
log("deconv total %.1fs | mean fraction sum %.3f" % (time.time() - t0, F.sum(axis=1).mean()))

with open(BASE + "GSE72094_cibersort_fractions.csv", "w") as f:
    f.write("sample\t" + "\t".join(cells) + "\n")
    for j, s in enumerate(samples):
        f.write(s + "\t" + "\t".join(f"{x:.5f}" for x in F[j]) + "\n")
log("fractions -> GSE72094_cibersort_fractions.csv")

# 主要细胞组成 sanity check
mean_f = F.mean(axis=0)
order = np.argsort(-mean_f)
log("top cells:", [(cells[i], round(mean_f[i], 3)) for i in order[:6]])

# 11 基因表达（从中位数标准化前的混合矩阵取）
genes = json.load(open(BASE + "mix_72094_genes.json"))
Mraw = np.load(BASE + "mix_72094_lm22.npy")
gi = {g: i for i, g in enumerate(genes)}

from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
font_manager.fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams["font.family"] = "Noto Sans CJK SC"
plt.rcParams["axes.unicode_minus"] = False

C = np.zeros((len(SIGNATURE), len(cells)))
P = np.zeros_like(C)
missing = []
for i, g in enumerate(SIGNATURE):
    if g not in gi:
        missing.append(g); continue
    for j in range(len(cells)):
        rho, pv = spearmanr(Mraw[gi[g]], F[:, j])
        C[i, j], P[i, j] = rho, pv
log("missing signature genes:", missing)

np.save(BASE + "corr_72094_rho.npy", C)
np.save(BASE + "corr_72094_p.npy", P)

fig, ax = plt.subplots(figsize=(13, 7))
im = ax.imshow(C, cmap="RdBu_r", vmin=-0.6, vmax=0.6, aspect="auto")
ax.set_xticks(range(len(cells)))
ax.set_xticklabels(cells, rotation=45, ha="right", fontsize=9)
ax.set_yticks(range(len(SIGNATURE)))
ax.set_yticklabels(SIGNATURE, fontsize=10)
for i in range(len(SIGNATURE)):
    for j in range(len(cells)):
        star = ""
        if P[i, j] < 0.001: star = "***"
        elif P[i, j] < 0.01: star = "**"
        elif P[i, j] < 0.05: star = "*"
        ax.text(j, i, f"{C[i,j]:.2f}".rstrip("0").rstrip(".") + star,
                ha="center", va="center", fontsize=7,
                color="white" if abs(C[i, j]) > 0.35 else "black")
ax.set_title("GSE72094（442例肺腺癌）：11基因签名表达 × 22种免疫细胞浸润比例\nSpearman相关（*p<0.05 **p<0.01 ***p<0.001）", fontsize=12)
fig.colorbar(im, ax=ax, shrink=0.8, label="Spearman ρ")
plt.tight_layout()
plt.savefig(BASE + "immune_corr_heatmap.png", dpi=160)
log("heatmap -> immune_corr_heatmap.png")

flat = sorted(((SIGNATURE[i], cells[j], C[i, j], P[i, j])
               for i in range(len(SIGNATURE)) for j in range(len(cells))
               if P[i, j] < 0.01), key=lambda x: -abs(x[2]))
log("significant (p<0.01):", len(flat))
for g, c, r, p in flat[:30]:
    log(f"  {g:9s} x {c:26s} rho={r:+.3f} p={p:.2e}")
log("DONE")
