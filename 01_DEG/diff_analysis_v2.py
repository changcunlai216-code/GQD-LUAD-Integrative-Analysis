import gzip, json, csv
import numpy as np
from scipy import stats
from collections import defaultdict

base = "/root/workspace/.tmp/geo/"
results = {}

# ---- build probe -> gene symbol map from GPL570 annot ----
probe2sym = {}
with gzip.open(f"{base}GPL570.annot.gz", "rt", errors="replace") as f:
    in_table = False
    for line in f:
        if line.startswith("!platform_table_begin"):
            in_table = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if in_table:
            parts = line.rstrip("\n").split("\t")
            if parts[0] in ("ID",) or parts[0].startswith("#"):
                continue
            probe = parts[0]
            sym = parts[2].strip()
            if not sym or sym == "//":
                continue
            syms = [s.strip() for s in sym.split("///") if s.strip()]
            if syms:
                probe2sym[probe] = syms
print(f"probe map: {len(probe2sym)} probes annotated")

# ---- load 262 gene list ----
genes_262 = set()
with open("/root/workspace/projects/2282626/data/step0B_靶点基因清单.csv", encoding="utf-8-sig") as f:
    for row in csv.reader(f):
        if row and row[0].strip() and row[0].strip().upper() not in ("GENE", "GENE_SYMBOL", "SYMBOL"):
            genes_262.add(row[0].strip().upper())
print(f"262 gene list loaded: {len(genes_262)}")

def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.minimum(ranked, 1.0)
    return adj

for gse in ["GSE19188", "GSE30219"]:
    X = np.load(f"{base}{gse}_expr.npy")
    labels = json.load(open(f"{base}{gse}_labels.json"))["labels"]
    probes = open(f"{base}{gse}_probes.txt").read().split("\n")
    idx_t = np.array([i for i, l in enumerate(labels) if l == "TUMOR"])
    idx_n = np.array([i for i, l in enumerate(labels) if l == "NORMAL"])
    Xt, Xn = X[:, idx_t], X[:, idx_n]

    # per-probe t-test
    t_res = stats.ttest_ind(Xt, Xn, axis=1, equal_var=False)
    log2fc = np.nanmean(Xt, axis=1) - np.nanmean(Xn, axis=1)  # data already log2-scale (RMA)
    padj = bh_adjust(np.nan_to_num(t_res.pvalue, nan=1.0))

    # collapse to gene: keep probe with largest |log2FC| per gene
    alias = {"ATP5F1B": "ATP5B", "MT-ND6": "ND6"}
    best = {}
    for i, pr in enumerate(probes):
        if pr not in probe2sym or np.isnan(log2fc[i]):
            continue
        for g in probe2sym[pr]:
            if g not in best or abs(log2fc[i]) > abs(log2fc[best[g]]):
                best[g] = i
    # fold platform-alias genes into current symbols
    for new_g, old_g in alias.items():
        if old_g in best and (new_g not in best or
                              abs(log2fc[best[old_g]]) > abs(log2fc[best[new_g]])):
            best[new_g] = best[old_g]

    rows = []
    for g, i in best.items():
        rows.append((g, float(log2fc[i]), float(t_res.pvalue[i]), float(padj[i])))
    deg = [r for r in rows if r[3] < 0.05 and abs(r[1]) > 1]
    sig_all = [r for r in rows if r[3] < 0.05]
    inter = sorted(set(g for g, *_ in deg) & genes_262)
    deg_set = set(g for g, *_ in deg)

    # save full DEG table
    with open(f"{base}{gse}_DEG.tsv", "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene", "log2FC", "p", "padj"])
        for r in sorted(rows, key=lambda x: x[3]):
            w.writerow(r)

    # intersection details for the 262 targets
    inter_detail = []
    for g in inter:
        i = best[g]
        inter_detail.append({"gene": g, "log2FC": float(log2fc[i]), "padj": float(padj[i]), "in_DEG": g in deg_set})

    results[gse] = {
        "tumor_n": len(idx_t), "normal_n": len(idx_n),
        "genes_tested": len(rows),
        "sig_any_change": len(sig_all),
        "DEG_strict": len(deg),
        "intersection_with_262": len(inter),
        "intersecting_genes_in_DEG": inter,
        "intersection_detail": inter_detail,
    }
    print(f"{gse}: T={len(idx_t)} N={len(idx_n)} genes={len(rows)} sig={len(sig_all)} DEG(|FC|>1,P<0.05)={len(deg)} ∩262={len(inter)}")

with open(f"{base}DEG_summary.json", "w") as f:
    json.dump(results, f, ensure_ascii=False, indent=2)
print("DONE")
