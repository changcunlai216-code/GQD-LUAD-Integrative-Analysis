# -*- coding: utf-8 -*-
"""生成机器学习训练表：GSE19188 的 58 个交集基因表达 + 样本标签"""
import gzip, json, csv
import numpy as np
from collections import defaultdict

base = "/root/workspace/.tmp/geo/"

# 探针 -> 基因符号（与修正后的差异分析一致：展开 /// 全部符号）
sym2probes = defaultdict(list)
with gzip.open(f"{base}GPL570.annot.gz", "rt", errors="replace") as f:
    in_table = False
    for line in f:
        if line.startswith("!platform_table_begin"):
            in_table = True; continue
        if line.startswith("!platform_table_end"):
            break
        if in_table:
            parts = line.rstrip("\n").split("\t")
            if parts[0] in ("ID",) or parts[0].startswith("#"):
                continue
            sym = parts[2].strip()
            for s in sym.split("///"):
                s = s.strip()
                if s:
                    sym2probes[s].append(parts[0])

genes58 = []
with open("/root/workspace/projects/2282626/data/step2_核心交集58.csv", encoding="utf-8-sig") as f:
    for row in csv.reader(f):
        if row and row[0].strip() and row[0].strip().upper() not in ("GENE", "GENE_SYMBOL", "SYMBOL"):
            genes58.append(row[0].strip().upper())
print("58 genes:", len(genes58))

labels = json.load(open(f"{base}GSE19188_labels.json"))["labels"]
expr = np.load(f"{base}GSE19188_expr.npy")
probes = [l.strip() for l in open(f"{base}GSE19188_probes.txt")]
print("expr:", expr.shape, "samples:", len(labels))

# 按基因聚合探针（取平均）
out, missing = {}, []
for g in genes58:
    idxs = [probes.index(p) for p in sym2probes.get(g, []) if p in set(probes)]
    if not idxs:
        missing.append(g); continue
    out[g] = expr[idxs].mean(axis=0) if len(idxs) > 1 else expr[idxs[0]]
print("mapped:", len(out), "missing:", missing)

with open(f"{base}train_GSE19188_58.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["label"] + sorted(out))
    for s in range(expr.shape[1]):
        w.writerow([labels[s]] + [f"{out[g][s]:.4f}" for g in sorted(out)])
print("written train_GSE19188_58.csv,", expr.shape[1], "samples x", len(out), "genes")
