# -*- coding: utf-8 -*-
"""免疫细胞比例对比：GSE19188 上跑 CIBERSORT(NuSVR) -> 肿瘤 vs 正常 22 类细胞箱线图"""
import numpy as np, pandas as pd, gzip, json
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager, pyplot as plt
from scipy.stats import mannwhitneyu

font_manager.fontManager.addfont('/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf')
plt.rcParams['font.family'] = 'Noto Sans CJK SC'
plt.rcParams['axes.unicode_minus'] = False

BASE = '/root/workspace/.tmp/geo/'
cells = json.load(open(BASE + 'cells22.json'))
Ss = np.load(BASE + 'Ss_22.npy')          # 483 x 22
lm22_genes = json.load(open(BASE + 'mix_72094_genes.json'))  # 483 基因名

probe2gene = {}
with gzip.open(BASE + 'GPL570.annot.gz', 'rt', encoding='latin-1') as f:
    for line in f:
        if line.startswith('^') or line.startswith('!'): continue
        parts = line.rstrip('\n').split('\t')
        if len(parts) >= 3 and parts[2].strip():
            probe2gene[parts[0]] = parts[2].strip()

expr = np.load(BASE + 'GSE19188_expr.npy')   # 54675 x 156
probes = [l.strip() for l in open(BASE + 'GSE19188_probes.txt')]
labels = np.array(json.load(open(BASE + 'GSE19188_labels.json'))['labels'])

p2i = {p: i for i, p in enumerate(probes)}
rows, keep_g = [], []
for g in lm22_genes:
    idx = [p2i[p] for p in probes if probe2gene.get(p) == g]
    if idx:
        rows.append(expr[idx, :].mean(axis=0)); keep_g.append(g)
print(f'LM22 genes found in GSE19188: {len(keep_g)}/{len(lm22_genes)}', flush=True)
Sm = np.array(rows)  # n_found x 156
# 中位数标准化：每样本 LM22 基因和 -> 除以中位数
sums = Sm.sum(axis=0); med = np.median(sums)
Sm = Sm / (sums / med)

# 对齐 Ss 的基因行（Ss 行顺序即 lm22_genes，缺失行置 0）
mask = [g in set(keep_g) for g in lm22_genes]
Ss_full = np.zeros((len(lm22_genes), Ss.shape[1]))
ki = 0
for i, ok in enumerate(mask):
    if ok:
        Ss_full[i] = Ss[ki]; ki += 1
Ss_use = Ss_full[mask]
Sm_use = Sm

mu, sd = Ss_use.mean(axis=0), Ss_use.std(axis=0); sd[sd == 0] = 1.0
X = (Ss_use - mu) / sd

from sklearn.svm import NuSVR
F = []
for j in range(Sm_use.shape[1]):
    r = NuSVR(C=1.0, nu=0.5, kernel='linear', tol=1e-3).fit(X, Sm_use[:, j])
    w = np.maximum(r.coef_.ravel() / sd, 0)
    F.append(w / w.sum() if w.sum() > 0 else np.zeros(len(cells)))
F = np.array(F)
print('deconv done, mean sum %.3f' % F.sum(axis=1).mean(), flush=True)
pd.DataFrame(F, index=labels, columns=cells).to_csv(BASE + 'GSE19188_cibersort_fractions.csv')

t_mask = labels == 'TUMOR'; n_mask = labels == 'NORMAL'
res = []
for j, c in enumerate(cells):
    u, p = mannwhitneyu(F[t_mask, j], F[n_mask, j], alternative='two-sided')
    res.append((c, F[t_mask, j].mean(), F[n_mask, j].mean(), p))
res.sort(key=lambda x: x[3])

fig, ax = plt.subplots(figsize=(16, 7))
pos = np.arange(len(res))
for i, (c, mt, mn, p) in enumerate(res):
    bp = ax.boxplot([F[n_mask, i]], positions=[i - 0.19], widths=0.34,
                    patch_artist=True, medianprops=dict(color='black'))
    bp['boxes'][0].set_facecolor('#7fb3d5')
    bp2 = ax.boxplot([F[t_mask, i]], positions=[i + 0.19], widths=0.34,
                     patch_artist=True, medianprops=dict(color='black'))
    bp2['boxes'][0].set_facecolor('#e59866')
    star = '***' if p < 1e-3 else ('**' if p < 1e-2 else ('*' if p < 0.05 else 'ns'))
    ymax = max(F[:, i].max(), 1e-4)
    ax.text(i, ymax * 1.12 + F[:, i].max() * 0.05, star, ha='center', fontsize=9)
ax.set_xticks(pos)
ax.set_xticklabels([r[0] for r in res], rotation=45, ha='right', fontsize=9)
ax.set_ylabel('免疫细胞浸润比例', fontsize=11)
ax.set_title('GSE19188 免疫细胞浸润比例：肿瘤（橙）vs 正常（蓝）\nCIBERSORT(NuSVR) 反卷积，Mann-Whitney 检验（*p<0.05 **p<0.01 ***p<0.001），按显著性排序', fontsize=12)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc='#7fb3d5', label='正常 (n=65)'), Patch(fc='#e59866', label='肿瘤 (n=91)')],
          fontsize=10, loc='upper right', frameon=False)
plt.tight_layout()
plt.savefig(BASE + 'immune_fraction_boxplot.png', dpi=160)
print('saved immune_fraction_boxplot.png')
for c, mt, mn, p in res[:8]:
    print(f'  {c:32s} tumor={mt:.3f} normal={mn:.3f} p={p:.2e}')
print('DONE', flush=True)
