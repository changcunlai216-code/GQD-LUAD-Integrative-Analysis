import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, fontManager
import matplotlib.patches as mpatches

fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams["font.family"] = "Noto Sans CJK SC"

fig, ax = plt.subplots(figsize=(8, 6), dpi=150)
ax.set_xlim(0, 10)
ax.set_ylim(0, 7)
ax.axis("off")

# two circles
c1 = plt.Circle((3.6, 3.5), 2.3, facecolor="#4C72B0", alpha=0.45, edgecolor="#2F5A8F", linewidth=2)
c2 = plt.Circle((6.4, 3.5), 2.3, facecolor="#DD8452", alpha=0.45, edgecolor="#B05F33", linewidth=2)
ax.add_patch(c1)
ax.add_patch(c2)

# labels
ax.text(2.2, 4.6, "葛根芩连汤\n药物靶点", ha="center", va="center", fontsize=15, fontweight="bold", color="#1F3B5C")
ax.text(2.2, 3.35, "262 个", ha="center", va="center", fontsize=17, fontweight="bold", color="#1F3B5C")
ax.text(7.8, 4.6, "肺癌差异基因\n（两数据集共同）", ha="center", va="center", fontsize=15, fontweight="bold", color="#8A4516")
ax.text(7.8, 3.35, "2027 个", ha="center", va="center", fontsize=17, fontweight="bold", color="#8A4516")
ax.text(5.0, 4.35, "交集", ha="center", va="center", fontsize=13, color="#333333")
ax.text(5.0, 3.35, "58 个", ha="center", va="center", fontsize=19, fontweight="bold", color="#7A1F1F")

# caption
ax.text(5.0, 0.7, "药物靶点 = TCMSP 四味药归一去重（OB≥30%, DL≥0.18）\n"
                  "疾病差异基因 = GSE19188 ∩ GSE30219 严格 DEG（|log2FC|>1, padj<0.05）\n"
                  "核心交集 58 个：两数据集方向完全一致",
        ha="center", va="center", fontsize=10.5, color="#444444",
        bbox=dict(boxstyle="round,pad=0.6", facecolor="#F7F4EE", edgecolor="#CCCCCC"))
ax.text(5.0, 6.4, "葛根芩连汤靶点 × 肺癌差异基因 韦恩图", ha="center", va="center",
        fontsize=16, fontweight="bold", color="#222222")

plt.tight_layout()
plt.savefig("/root/workspace/.tmp/geo/venn_targets.png", bbox_inches="tight", facecolor="white")
print("saved")
