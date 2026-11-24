# -*- coding: utf-8 -*-
"""GSE117570 单细胞定位（省内存版）：11 基因签名在肺腺癌细胞类型中的表达定位"""
import os, gc, json, warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib
matplotlib.use('Agg')

warnings.filterwarnings('ignore')
sc.settings.verbosity = 1
OUT = '/root/workspace/.tmp/geo/singlecell_out'
os.makedirs(OUT, exist_ok=True)

FILES = {
 'GSM3304007': ('P1','Tumor'), 'GSM3304008': ('P1','Normal'),
 'GSM3304009': ('P2','Tumor'), 'GSM3304010': ('P2','Normal'),
 'GSM3304011': ('P3','Tumor'), 'GSM3304012': ('P3','Normal'),
 'GSM3304013': ('P4','Tumor'), 'GSM3304014': ('P4','Normal'),
}
BASE = '/root/workspace/.tmp/geo'
SIG = ['ADRB2','AKR1B10','ALOX5AP','CA2','CAT','CAV1','CDKN2A','MMP3','NCF1','OLR1','TOP2A']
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

# 1) 稀疏加载合并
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
obs = pd.concat(obs_rows)
print('combined sparse:', X.shape, 'nnz:', X.nnz, flush=True)

adata = sc.AnnData(X)
adata.var_names = all_genes
adata.obs = obs
del X; gc.collect()

# 2) QC + 归一化（保留稀疏）
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
print('after QC:', adata.shape, flush=True)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# 3) HVG 子集做聚类
sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=False)
hvg = adata[:, adata.var['highly_variable']].copy()
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, svd_solver='arpack')
sc.pp.neighbors(hvg, n_neighbors=15, n_pcs=30)
sc.tl.leiden(hvg, resolution=1.0, key_added='cluster', flavor='igraph', n_iterations=2, directed=False)
adata.obs['cluster'] = hvg.obs['cluster'].values
del hvg; gc.collect()
print('clusters:', adata.obs['cluster'].nunique(), flush=True)

# 4) 标记基因注释（在 log 归一化矩阵上取均值）
def col_means(mat, cols_idx):
    return np.asarray(mat[:, cols_idx].mean(axis=1)).ravel()

varlist = list(adata.var_names)
vpos = {g:i for i,g in enumerate(varlist)}
mean_df = pd.DataFrame(index=adata.obs_names)
for ct, gs in MARKERS.items():
    valid = [vpos[g] for g in gs if g in vpos]
    if valid:
        mean_df[ct] = col_means(adata.X, valid)
print('marker columns computed:', list(mean_df.columns), flush=True)
valid_cts = [ct for ct in MARKERS if ct in mean_df.columns]
mean_df['__cl'] = adata.obs['cluster'].astype(str).values
grp = mean_df.groupby('__cl')[valid_cts].mean()
print('cluster x celltype score head:\n', grp.head(), flush=True)
assign = grp.idxmax(axis=1)
adata.obs['cell_type'] = adata.obs['cluster'].astype(str).map(assign).astype('category')
print(adata.obs['cell_type'].value_counts().to_string(), flush=True)

# 5) 11 基因定位
sig_valid = [g for g in SIG if g in vpos]
missing = [g for g in SIG if g not in vpos]
print('signature genes found:', len(sig_valid), 'missing:', missing, flush=True)
sub_idx = [vpos[g] for g in sig_valid]
expr = pd.DataFrame(adata.X[:, sub_idx].todense() if sp.issparse(adata.X) else adata.X[:, sub_idx],
                    index=adata.obs_names, columns=sig_valid)
expr['cell_type'] = adata.obs['cell_type'].astype(str).values
expr['tissue'] = adata.obs['tissue'].values
ct_mean = expr.groupby('cell_type')[sig_valid].mean()
ct_mean.to_csv(f'{OUT}/signature_expr_by_celltype.csv')

epi = expr[expr['cell_type']=='Epithelial']
epi.groupby('tissue')[sig_valid].mean().to_csv(f'{OUT}/signature_expr_epithelial_tumor_vs_normal.csv')

# 6) 图
sc.settings.figdir = OUT
sc.pl.dotplot(adata, var_names=sig_valid, groupby='cell_type', save='_11gene_dotplot.png')
sc.pl.heatmap(adata, var_names=sig_valid, groupby='cell_type', save='_11gene_heatmap.png', show=False)
sc.tl.dendrogram(adata, groupby='cell_type')
sc.pl.dotplot(adata, var_names=sig_valid, groupby='cell_type', save='_11gene_dotplot_dendro.png', dendrogram=True)
try:
    sc.tl.umap(adata)
    sc.pl.umap(adata, color=['cell_type'], save='_celltypes.png')
except Exception as e:
    print('umap skip:', e, flush=True)

adata.obs[['patient','tissue','cluster','cell_type']].to_csv(f'{OUT}/cell_annotations.csv')
summary = {
 'total_cells': int(adata.n_obs), 'total_genes': int(adata.n_vars),
 'n_clusters': int(adata.obs['cluster'].nunique()),
 'cell_type_counts': adata.obs['cell_type'].value_counts().to_dict(),
 'signature_genes_found': sig_valid, 'signature_genes_missing': missing,
 'top_celltype_per_gene': {g: ct_mean[g].idxmax() for g in sig_valid},
}
json.dump(summary, open(f'{OUT}/summary.json','w'), ensure_ascii=False, indent=1)
print('DONE', flush=True)
