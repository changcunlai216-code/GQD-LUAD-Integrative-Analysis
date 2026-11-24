# -*- coding: utf-8 -*-
"""火山图：GSE19188 与 GSE30219 肿瘤 vs 正常差异基因"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager, pyplot as plt
font_manager.fontManager.addfont('/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf')
plt.rcParams['font.family'] = 'Noto Sans CJK SC'
plt.rcParams['axes.unicode_minus'] = False

BASE = '/root/workspace/.tmp/geo/'
SIG = ['ADRB2','AKR1B10','ALOX5AP','CA2','CAT','CAV1','CDKN2A','MMP3','NCF1','OLR1','TOP2A']

fig, axes = plt.subplots(1, 2, figsize=(16, 7))
for ax, name, title in zip(axes, ['GSE19188_DEG.tsv','GSE30219_DEG.tsv'],
                           ['GSE19188（91 肿瘤 / 65 正常）','GSE30219（293 肿瘤 / 14 正常）']):
    df = pd.read_csv(BASE + name, sep='\t')
    df['nlp'] = -np.log10(df['p'].clip(lower=1e-300))
    up = df[(df['padj'] < 0.05) & (df['log2FC'] >= 1)]
    dn = df[(df['padj'] < 0.05) & (df['log2FC'] <= -1)]
    ns = df[~df['gene'].isin(set(up['gene']) | set(dn['gene']))]
    ax.scatter(ns['log2FC'], ns['nlp'], s=2, color='#c9c9c9', alpha=0.4, rasterized=True)
    ax.scatter(up['log2FC'], up['nlp'], s=3, color='#d95f02', alpha=0.6, label=f'上调 {len(up)}', rasterized=True)
    ax.scatter(dn['log2FC'], dn['nlp'], s=3, color='#1b6ca8', alpha=0.6, label=f'下调 {len(dn)}', rasterized=True)
    # 标注 11 个签名基因
    sig = df[df['gene'].isin(SIG)]
    ax.scatter(sig['log2FC'], sig['nlp'], s=22, facecolor='none', edgecolor='black', linewidth=0.9, zorder=5)
    for _, r in sig.iterrows():
        ax.annotate(r['gene'], (r['log2FC'], r['nlp']), fontsize=7.5,
                    xytext=(3, 3), textcoords='offset points')
    # 标注 padj 最小的前 5 个
    top = df.nsmallest(5, 'padj')
    for _, r in top.iterrows():
        ax.annotate(r['gene'], (r['log2FC'], r['nlp']), fontsize=7.5, color='#7d3c98',
                    xytext=(3, -8), textcoords='offset points')
    ax.axhline(-np.log10(0.05), color='grey', lw=0.8, ls='--')
    ax.axvline(1, color='grey', lw=0.8, ls='--'); ax.axvline(-1, color='grey', lw=0.8, ls='--')
    ax.set_xlabel('log2（倍数变化）', fontsize=11)
    ax.set_ylabel('-log10（P 值）', fontsize=11)
    ax.set_title(title, fontsize=12)
    ax.legend(fontsize=9, loc='upper left', frameon=False)
fig.suptitle('肺腺癌肿瘤 vs 正常差异表达火山图（黑圈为 11 个签名基因，紫字为 padj 最小前 5）', fontsize=13)
plt.tight_layout(rect=[0,0,1,0.94])
plt.savefig(BASE + 'volcano_DEG.png', dpi=160)
print('saved volcano_DEG.png')
