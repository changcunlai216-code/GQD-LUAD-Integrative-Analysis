import csv
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
import networkx as nx

fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams["font.family"] = "Noto Sans CJK SC"

hubs = ["IL6","IL1B","CCNA2","CDK1","MMP9","BIRC5","CCL2","CCNB1","ICAM1","TOP2A"]
hubset = set(hubs)

comp2hubs = defaultdict(set)
comp_herbs = {}
with open('/root/workspace/projects/2282626/data/step0A_成分-靶点-基因映射.csv', encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        g = row["基因符号"].strip().upper()
        if g in hubset:
            key = (row["MOL_ID"], row["成分"])
            comp2hubs[key].add(g)
            comp_herbs[key] = row["药材"]

G = nx.Graph()
herb_color = {"葛根":"#7FA653","甘草":"#C9A227","黄连":"#B0413E","黄芩":"#5B7FB4"}
for (mol, comp), hs in comp2hubs.items():
    cname = comp if len(comp) <= 22 else comp[:20] + "…"
    G.add_node(("C", mol, cname), kind="comp", herb=comp_herbs[(mol,comp)], nhub=len(hs))
    for h in hs:
        G.add_node(("T", h), kind="target", nhub=None)
        G.add_edge(("C", mol, cname), ("T", h))

pos = nx.spring_layout(G, seed=7, k=0.5)

fig, ax = plt.subplots(figsize=(13, 10), dpi=150)
nx.draw_networkx_edges(G, pos, alpha=0.3, edge_color="#999999", width=1.0, ax=ax)

comp_nodes = [n for n in G.nodes() if n[0]=="C"]
targ_nodes = [n for n in G.nodes() if n[0]=="T"]
comp_sizes = [120 + G.nodes[n]["nhub"]*220 for n in comp_nodes]
comp_colors = [herb_color[G.nodes[n]["herb"]] for n in comp_nodes]
targ_sizes = [900 + sum(1 for e in G.edges(n))*0 for n in targ_nodes]
deg = dict(G.degree())
targ_sizes = [500 + deg[n]*260 for n in targ_nodes]

nx.draw_networkx_nodes(G, pos, nodelist=comp_nodes, node_size=comp_sizes, node_color=comp_colors, alpha=0.85, edgecolors="white", linewidths=1, ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=targ_nodes, node_size=targ_sizes, node_color="#7A1F1F", alpha=0.92, edgecolors="white", linewidths=1.5, ax=ax, node_shape="s")

labels = {}
for n in G.nodes():
    labels[n] = n[2] if n[0]=="C" else n[1]
nx.draw_networkx_labels(G, pos, labels=labels, font_size=7.5, font_family="Noto Sans CJK SC", ax=ax)

legend_items = [plt.Line2D([0],[0], marker="o", color="w", markerfacecolor=c, markersize=11, label=f"{h}成分") for h,c in herb_color.items()]
legend_items.append(plt.Line2D([0],[0], marker="s", color="w", markerfacecolor="#7A1F1F", markersize=11, label="枢纽靶点"))
ax.legend(handles=legend_items, loc="upper left", fontsize=11, frameon=False)
ax.set_title(f"成分-靶点网络图：{len(comp_nodes)}个活性成分 × {len(targ_nodes)}个枢纽靶点\n节点大小=连接数（成分按勾住hub数，靶点按连接成分数）", fontsize=14, fontweight="bold")
ax.axis("off")
plt.tight_layout()
plt.savefig("/root/workspace/.tmp/geo/network_comp_target.png", bbox_inches="tight", facecolor="white")
print(f"saved: {len(comp_nodes)} comps, {len(targ_nodes)} targets, {G.number_of_edges()} edges")
