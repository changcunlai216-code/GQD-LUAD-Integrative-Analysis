import csv
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D

fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams["font.family"] = "Noto Sans CJK SC"

rows = list(csv.DictReader(open("/root/workspace/.tmp/geo/string_enrichment.tsv"), delimiter="\t"))
GENES = 58
BG = 20000  # 人类基因背景近似值，用于富集倍数

def top(cat, n):
    sub = sorted([r for r in rows if r["category"] == cat], key=lambda x: float(x["fdr"]))[:n]
    out = []
    for r in sub:
        ng, nbg, fdr = int(r["number_of_genes"]), int(r["number_of_genes_in_background"]), float(r["fdr"])
        fe = (ng / GENES) / (nbg / BG)  # 富集倍数
        out.append((r["description"], ng, fdr, fe))
    return out

kegg = top("KEGG", 10)
bp = top("Process", 8)

fig, axes = plt.subplots(1, 2, figsize=(16, 7.2), dpi=150)
fig.subplots_adjust(widspace := 0.32) if False else fig.subplots_adjust(wspace=0.42, left=0.14, right=0.97)
panels = [(axes[0], kegg, "KEGG 通路 Top 10"), (axes[1], bp, "GO 生物过程 Top 8")]

for ax, data, title in panels:
    data = data[::-1]  # 最强的画在最上面
    names = ["\n".join(textwrap.wrap(d[0], 24)) for d in data]
    counts = np.array([d[1] for d in data])
    fdrs = np.array([d[2] for d in data])
    fe = np.array([d[3] for d in data])
    sc = ax.scatter(fe, range(len(names)), s=counts * 28, c=-np.log10(fdrs),
                    cmap="YlOrRd", edgecolor="#333333", linewidth=0.6, alpha=0.9, zorder=3)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=9)
    ax.set_ylim(-0.9, len(names) - 0.15)  # 顶部留白防裁切
    ax.set_xlabel("富集倍数 (Fold Enrichment)", fontsize=11)
    ax.set_title(title, fontsize=13, fontweight="bold")
    ax.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    for i, (f, c) in enumerate(zip(fdrs, counts)):
        # 标注放在气泡正下方，留足半径距离避免贴边
        r_pt = (c * 28 / np.pi) ** 0.5
        ax.annotate(f"n={c}", (fe[i], i), textcoords="offset points",
                    xytext=(0, -r_pt - 5),
                    ha="center", va="top", fontsize=8, color="#444444")

cbar = fig.colorbar(sc, ax=axes, shrink=0.8, pad=0.02)
cbar.set_label("-log10(FDR)", fontsize=11)

# 气泡大小图例
sizes = [3, 8, 15, 24]
legend_elems = [Line2D([0], [0], marker="o", linestyle="",
                       markersize=2 * (s * 28 / np.pi) ** 0.5,
                       markerfacecolor="#f4a582", markeredgecolor="#333333", label=f"{s} 个基因")
                for s in sizes]
axes[0].legend(handles=legend_elems, title="气泡大小 = 基因数", loc="lower left",
               fontsize=9, title_fontsize=9, framealpha=0.9, borderpad=0.8)

fig.suptitle("58个核心靶点的GO与KEGG富集气泡图（STRING, FDR<0.05）", fontsize=15, fontweight="bold", y=1.00)
plt.savefig("/root/workspace/projects/2282626/data/enrichment_bubble.png", bbox_inches="tight", facecolor="white")
print("saved")
