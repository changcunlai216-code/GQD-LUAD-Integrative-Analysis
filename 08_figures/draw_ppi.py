import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
import networkx as nx

fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams["font.family"] = "Noto Sans CJK SC"

G = nx.Graph()
edges = []
with open("/root/workspace/.tmp/geo/string_ppi_edges.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        G.add_edge(row["preferredName_A"], row["preferredName_B"], weight=float(row["score"]))
        edges.append((row["preferredName_A"], row["preferredName_B"]))

deg = dict(G.degree())
pos = nx.spring_layout(G, seed=42, k=0.55)

fig, ax = plt.subplots(figsize=(11, 8.5), dpi=150)
# edge widths by nothing special; draw all edges
nx.draw_networkx_edges(G, pos, alpha=0.35, edge_color="#888888", width=1.2, ax=ax)

# node color by module: inflammation vs cell cycle vs other
inflam = {"IL6","IL1B","CCL2","CXCL2","ICAM1","MMP9","MMP1","MMP3","PTGS2","NFKBIA","FOS","SELE","NCF1","PRKCB","SPP1","THBD","PLAU"}
cycle = {"CCNA2","CDK1","CCNB1","BIRC5","TOP2A","CHEK1","CHEK2"}
colors = []
for n in G.nodes():
    if n in inflam: colors.append("#DD8452")
    elif n in cycle: colors.append("#4C72B0")
    else: colors.append("#9AA5B1")

sizes = [600 + deg[n]*260 for n in G.nodes()]
nx.draw_networkx_nodes(G, pos, node_size=sizes, node_color=colors, alpha=0.9, edgecolors="white", linewidths=1.5, ax=ax)
nx.draw_networkx_labels(G, pos, font_size=9, font_family="Noto Sans CJK SC", ax=ax)

legend_items = [
    plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="#DD8452", markersize=12, label="炎症/基质模块"),
    plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="#4C72B0", markersize=12, label="细胞周期模块"),
    plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="#9AA5B1", markersize=12, label="其他"),
]
ax.legend(handles=legend_items, loc="upper left", fontsize=11, frameon=False)
ax.set_title("58个核心靶点的PPI网络（STRING, confidence>0.9）\n节点大小=连接数，共49条边、39个蛋白参与互作",
             fontsize=14, fontweight="bold")
ax.axis("off")
plt.tight_layout()
plt.savefig("/root/workspace/.tmp/geo/ppi_network.png", bbox_inches="tight", facecolor="white")
print("saved")
