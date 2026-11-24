# -*- coding: utf-8 -*-
"""差异基因热图：GSE19188 top15 上调 + top15 下调，样本聚类"""
import numpy as np, pandas as pd, gzip, json
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager, pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list

font_manager.fontManager.addfont('/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf')
plt.rcParams['font.family'] = 'Noto Sans CJK SC'
plt.rcParams['axes.unicode_minus'] = False

BASE = '/root/workspace/.tmp/geo/'
SIG = ['ADRB2','AKR1B10','ALOX5AP','CA2','CAT','CAV1','CDKN2A','MMP3','NCF1','OLR1','TOP2A']

# probe -> gene
probe2gene = {}
with gzip.open(BASE + 'GPL570.annot.gz', 'rt', encoding='latin-1') as f:
    for line in f:
        if line.startswith('^') or line.startswith('!'): continue
        parts = line.rstrip('\n').split('\t')
        if len(parts) >= 3 and parts[2].strip():
            probe2gene[parts[0]] = parts[2].strip()

expr = np.load(BASE + 'GSE19188_expr.npy')
probes = [l.strip() for l in open(BASE + 'GSE19188_probes.txt')]
labels = np.array(json.load(open(BASE + 'GSE19188_labels.json'))['labels'])
t_idx = np.where(labels == 'TUMOR')[0]; n_idx = np.where(labels == 'NORMAL')[0]
order = np.concatenate([t_idx, n_idx])

deg = pd.read_csv(BASE + 'GSE19188_DEG.tsv', sep='\t')
up = deg[deg['log2FC'] >= 1].nsmallest(15, 'padj')['gene'].tolist()
dn = deg[deg['log2FC'] <= -1].nsmallest(15, 'padj')['gene'].tolist()
genes = dn + up  # 下调在上，下调在下

# 每基因取探针均值
gpos = {}
for i, p in enumerate(probes):
    g = probe2gene.get(p)
    if g: gpos.setdefault(g, []).append(i)
M = np.vstack([expr[gpos[g], :].mean(axis=0) for g in genes if g in gpos])
used = [g for g in genes if g in gpos]
# z-score 按基因
Z = (M - M.mean(axis=1, keepdims=True)) / (M.std(axis=1, keepdims=True) + 1e-9)
Z = Z[:, order]

# 样本按层次聚类排序（肿瘤、正常各自内部）
from scipy.spatial.distance import pdist
t_leaves = leaves_list(linkage(Z[:, :len(t_idx)].T, method='average'))
n_leaves = leaves_list(linkage(Z[:, len(t_idx):].T, method='average'))
col_order = np.concatenate([t_leaves, len(t_idx) + n_leaves])
Zp = Z[:, col_order]

fig, ax = plt.subplots(figsize=(16, 9))
im = ax.imshow(Zp, cmap='RdBu_r', vmin=-2.5, vmax=2.5, aspect='auto')
ax.set_xticks([]); 
ax.set_yticks(range(len(used)))
ax.set_yticklabels([f'{g} *' if g in SIG else g for g in used], fontsize=8)
ax.axhline(len(dn) - 0.5, color='black', lw=1.2)
ax.text(Zp.shape[1] + 1, len(dn) / 2, '下调', fontsize=11, va='center')
ax.text(Zp.shape[1] + 1, len(dn) + len(up) / 2, '上调', fontsize=11, va='center')
ax.axvline(len(t_idx) - 0.5, color='black', lw=1.2)
ax.text(len(t_idx) / 2, -1.8, f'肿瘤（{len(t_idx)}例）', fontsize=11, ha='center')
ax.text(len(t_idx) + len(n_idx) / 2, -1.8, f'正常（{len(n_idx)}例）', fontsize=11, ha='center')
ax.set_title('GSE19188 差异基因表达热图（按 padj 取上调/下调各前 15，*为签名基因；行=基因 z 分数，列=样本，肿瘤/正常各自聚类排序）', fontsize=11)
fig.colorbar(im, ax=ax, shrink=0.6, label='z 分数')
plt.tight_layout()
plt.savefig(BASE + 'deg_heatmap.png', dpi=160)
print('saved deg_heatmap.png')
