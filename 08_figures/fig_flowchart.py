# -*- coding: utf-8 -*-
"""技术路线流程图"""
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

font_manager.fontManager.addfont('/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf')
plt.rcParams['font.family'] = 'Noto Sans CJK SC'
plt.rcParams['axes.unicode_minus'] = False

fig, ax = plt.subplots(figsize=(13, 15))
ax.set_xlim(0, 10); ax.set_ylim(0, 15.2); ax.axis('off')

C_DRUG = '#2e7d32'; C_DIS = '#1565c0'; C_MID = '#6a4fa3'; C_OUT = '#c62828'; C_OPT = '#8d6e63'

def box(x, y, w, h, text, fc, fs=10.5, tc='white'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.12',
                                fc=fc, ec='none'))
    ax.text(x + w/2, y + h/2, text, ha='center', va='center', fontsize=fs, color=tc)

def arrow(x1, y1, x2, y2, color='#555555'):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                                 mutation_scale=16, color=color, lw=1.6))

# 顶部：两条来源
box(0.4, 13.6, 4.2, 1.2, '葛根芩连汤\n（葛根·黄芩·黄连·甘草）', C_DRUG)
box(5.4, 13.6, 4.2, 1.2, '公共数据库\nGEO：GSE19188 / GSE30219 / GSE72094\nTCGA-LUAD / GSE117570', C_DIS, fs=9.5)

box(0.4, 11.9, 4.2, 1.1, 'TCMSP 筛选活性成分\n（OB≥30%，DL≥0.18）→ 药物靶点', '#4caf7d', fs=9.5)
box(5.4, 11.9, 4.2, 1.1, '差异表达分析（肿瘤 vs 正常）\n→ 疾病相关靶点', '#5c8fd6', fs=9.5)
arrow(2.5, 13.6, 2.5, 13.05); arrow(7.5, 13.6, 7.5, 13.05)

box(2.2, 10.3, 5.6, 1.0, '交集靶点（54 个核心靶点）', C_MID, fs=11.5)
arrow(2.5, 11.9, 4.4, 11.35); arrow(7.5, 11.9, 5.6, 11.35)

# 中部：网络与富集
box(0.6, 8.7, 4.0, 1.0, 'PPI 蛋白互作网络（STRING）\n枢纽：IL6 / IL1B / CDK1', '#7e57c2', fs=9.5)
box(5.4, 8.7, 4.0, 1.0, 'GO / KEGG 富集分析\n炎症·免疫·细胞周期通路', '#7e57c2', fs=9.5)
arrow(4.4, 10.3, 2.6, 9.75); arrow(5.6, 10.3, 7.4, 9.75)

box(2.2, 7.1, 5.6, 1.0, '机器学习筛选\nLASSO + SVM-RFE + 随机森林 → 11 基因签名', C_MID, fs=10.5)
arrow(2.6, 8.7, 4.4, 8.15); arrow(7.4, 8.7, 5.6, 8.15)

# 下部：四路验证
box(0.3, 4.6, 2.15, 1.5, '免疫浸润\nCIBERSORT\n22 类免疫细胞', '#ef8a3c', fs=9)
box(2.75, 4.6, 2.15, 1.5, '生存验证\nTCGA-LUAD\nKM 曲线 + ROC', '#ef8a3c', fs=9)
box(5.2, 4.6, 2.15, 1.5, '单细胞定位\nGSE117570\n11,481 细胞', '#ef8a3c', fs=9)
box(7.65, 4.6, 2.15, 1.5, '分子对接\nAutoDock Vina\n99 对结合能', '#ef8a3c', fs=9)
for x in [1.375, 3.825, 6.275, 8.725]:
    arrow(5.0, 7.1, x, 6.2)

box(3.4, 2.9, 3.2, 0.9, '分子动力学（MD）模拟\nEGFR-葛根素体系（可选加项）', C_OPT, fs=9)
arrow(8.725, 4.6, 6.0, 3.85)

box(2.6, 1.2, 4.8, 1.0, '葛根芩连汤调控肺癌免疫微环境\n机制阐释与论文成稿', C_OUT, fs=11)
arrow(1.375, 4.6, 4.2, 2.25); arrow(3.825, 4.6, 4.7, 2.25)
arrow(6.275, 4.6, 5.3, 2.25); arrow(5.0, 2.9, 5.0, 2.25)

ax.set_title('技术路线流程图', fontsize=15, pad=18)
plt.tight_layout()
plt.savefig('/root/workspace/.tmp/geo/workflow_flowchart.png', dpi=160, bbox_inches='tight')
print('saved workflow_flowchart.png')
