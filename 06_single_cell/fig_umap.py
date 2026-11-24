# -*- coding: utf-8 -*-
"""单细胞降维聚类图：UMAP 着色（细胞类型/患者/组织）"""
import os, gc, warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
sc.settings.verbosity = 1
OUT = '/root/workspace/.tmp/geo/singlecell_out'
BASE = '/root/workspace/.tmp/geo'

FILES = {
 'GSM3304007': ('P1','Tumor'), 'GSM3304008': ('P1','Normal'),
 'GSM3304009': ('P2','Tumor'), 'GSM3304010': ('P2','Normal'),
 'GSM3304011': ('P3','Tumor'), 'GSM3304012': ('P3','Normal'),
 'GSM33040013': ('P4','Tumor'), 'GSM3304013': ('P4','Tumor'),
 'GSM3304014': ('P4','Normal'),
}
del FILES['GSM33040013']
MARKERS = {
 'Epithelial': ['KRT7','KRT8','KRT18','KRT19','MUC1','SCGB1A1'],
 'AT2 cell': ['SFTPC','SFTPA1','ABCA3'],
 'AT1 cell': ['AGER','HOPX'],
 'T cell CD8': ['CD8A','GZMB'],
 'T cell CD4': ['CD4','IL7R'],
 'NK cell': ['NKG7','GNLY'],
 'B cell': ['CD79A','CD79B','MS4A14'],
 'Plasma cell': ['JCHAIN','XBP1'],
 'Macrophage': ['CD68','CD14','LST1','FCGR3A','C1QA','C1QB','S100A8','S100A9'],
 'Dendritic': ['FCER1A','CD1C'],
 'Fibroblast': ['FN1','TAGLN'],
 'Endothelial': ['PECAM1','VWF'],
}

print('loading...', flush=True)
all_genes = None
blocks, obs_rows = [], []
for gsm,(p,t) in FILES.items():
    df = pd.read_csv(f'{BASE}/{gsm}_{p}_{t}_processed_data.txt.gz', sep='\t', index_col=0)
    if all_genes is None:
        all_genes = df.index.astype(str)
    else:
        all_genes = all_genes.union(df.index.astype(str))
    blocks.append(df)
    obs_rows.append(pd.DataFrame({'patient':p,'tissue':t}, index=[f'{gsm}_{c}' for c in df.columns]))
    del df; gc.collect()

all_genes = list(all_genes)
gpos = {g:i for i,g in enumerate(all_genes)}
mats = []
for df in blocks:
    M = np.zeros((df.shape[1], len(all_genes)), dtype=np.float32)
    idx = [gpos[g] for g in df.index.astype(str)]
    M[:, idx] = df.values.T.astype(np.float32)
    mats.append(sp.csr_matrix(M))
    del df, M; gc.collect()
X = sp.vstack(mats).tocsr()
del mats, blocks; gc.collect()

adata = sc.AnnData(X)
adata.var_names = all_genes
adata.obs = pd.concat(obs_rows)
del X; gc.collect()
print('combined:', adata.shape, flush=True)

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
print('after QC:', adata.shape, flush=True)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=False)
hvg = adata[:, adata.var['highly_variable']].copy()
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, svd_solver='arpack')
sc.pp.neighbors(hvg, n_neighbors=15, n_pcs=30)
sc.tl.leiden(hvg, resolution=1.0, key_added='cluster', flavor='igraph', n_iterations=2, directed=False)
adata.obs['cluster'] = hvg.obs['cluster'].values
print('clusters:', adata.obs['cluster'].nunique(), flush=True)

print('computing UMAP...', flush=True)
sc.tl.umap(hvg)
coords = np.asarray(hvg.obsm['X_umap'])
np.save(f'{OUT}/umap_coords.npy', coords)
del hvg; gc.collect()

# 注释（与 sc_locate.py 完全一致）
def col_means(mat, cols_idx):
    return np.asarray(mat[:, cols_idx].mean(axis=1)).ravel()
varlist = list(adata.var_names)
vpos = {g:i for i,g in enumerate(varlist)}
mean_df = pd.DataFrame(index=adata.obs_names)
for ct, gs in MARKERS.items():
    valid = [vpos[g] for g in gs if g in vpos]
    if valid:
        mean_df[ct] = col_means(adata.X, valid)
valid_cts = [ct for ct in MARKERS if ct in mean_df.columns]
mean_df['__cl'] = adata.obs['cluster'].astype(str).values
grp = mean_df.groupby('__cl')[valid_cts].mean()
assign = grp.idxmax(axis=1)
adata.obs['cell_type'] = adata.obs['cluster'].astype(str).map(assign).astype('category')
print(adata.obs['cell_type'].value_counts().to_string(), flush=True)

pd.DataFrame({'cell_type': adata.obs['cell_type'].astype(str).values,
              'patient': adata.obs['patient'].values,
              'tissue': adata.obs['tissue'].values,
              'cluster': adata.obs['cluster'].astype(str).values,
              'umap1': coords[:,0], 'umap2': coords[:,1]}
             ).to_csv(f'{OUT}/umap_cells.csv', index=False)

order = adata.obs['cell_type'].value_counts().index.tolist()
cmap = plt.get_cmap('tab20')
colors = {ct: cmap(i % 20) for i, ct in enumerate(order)}

fig, axes = plt.subplots(1, 3, figsize=(21, 6))
for ax, (col, title) in zip(axes, [('cell_type','Cell types'), ('patient','Patient'), ('tissue','Tissue')]):
    if col == 'cell_type':
        vals = adata.obs['cell_type'].astype(str).values
        for ct in order:
            m = vals == ct
            ax.scatter(coords[m,0], coords[m,1], s=3, color=colors[ct], label=ct, rasterized=True)
        ax.legend(markerscale=3, fontsize=8, loc='best', frameon=False)
    elif col == 'patient':
        for i, p in enumerate(['P1','P2','P3','P4']):
            m = adata.obs['patient'].values == p
            ax.scatter(coords[m,0], coords[m,1], s=3, color=cmap(i), label=p, rasterized=True)
        ax.legend(markerscale=3, fontsize=9, loc='best', frameon=False)
    else:
        for i, t in enumerate(['Tumor','Normal']):
            m = adata.obs['tissue'].values == t
            ax.scatter(coords[m,0], coords[m,1], s=3, color=['#e07b54','#6da6d8'][i], label=t, rasterized=True)
        ax.legend(markerscale=3, fontsize=9, loc='best', frameon=False)
    ax.set_title(title, fontsize=13)
    ax.set_xlabel('UMAP-1'); ax.set_ylabel('UMAP-2')
fig.suptitle(f'GSE117570 单细胞降维聚类（{adata.n_obs} 细胞，Leiden {adata.obs["cluster"].nunique()} 簇 → {len(order)} 类细胞）', fontsize=14)
plt.tight_layout(rect=[0,0,1,0.95])
plt.savefig(f'{OUT}/umap_overview.png', dpi=160)
print('saved umap_overview.png', flush=True)
print('DONE', flush=True)
