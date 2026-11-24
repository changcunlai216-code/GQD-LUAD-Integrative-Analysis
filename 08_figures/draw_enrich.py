import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager

fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams["font.family"] = "Noto Sans CJK SC"

rows = list(csv.DictReader(open("/root/workspace/.tmp/geo/string_enrichment.tsv"), delimiter="\t"))

def top(cat, n):
    sub = sorted([r for r in rows if r["category"]==cat], key=lambda x: float(x["fdr"]))[:n]
    return [(r["description"], int(r["number_of_genes"]), float(r["fdr"])) for r in sub]

kegg = top("KEGG", 10)
bp = top("Process", 8)

fig, axes = plt.subplots(1, 2, figsize=(14, 6.5), dpi=150)
for ax, data, title, color in [
    (axes[0], kegg, "KEGG 通路 Top 10", "#4C72B0"),
    (axes[1], bp, "GO 生物过程 Top 8", "#DD8452"),
]:
    names = [d[0][:38] for d in data][::-1]
    fdrs = [d[2] for d in data][::-1]
    counts = [d[1] for d in data][::-1]
    import numpy as np
    bars = ax.barh(range(len(names)), [-np.log10(f) for f in fdrs], color=color, alpha=0.85)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=10)
    ax.set_xlabel("-log10(FDR)", fontsize=11)
    ax.set_title(title, fontsize=13, fontweight="bold")
    for i, (f, c) in enumerate(zip(fdrs, counts)):
        ax.text(-np.log10(f) + 0.15, i, f"n={c}", va="center", fontsize=9, color="#555555")

fig.suptitle("58个核心靶点的GO与KEGG富集分析（STRING, FDR<0.05）", fontsize=15, fontweight="bold", y=1.00)
plt.tight_layout()
plt.savefig("/root/workspace/.tmp/geo/enrichment_bar.png", bbox_inches="tight", facecolor="white")
print("saved")
