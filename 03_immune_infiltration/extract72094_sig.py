# -*- coding: utf-8 -*-
"""GSE72094 标志基因表达提取：
探针名内嵌 RefSeq 转录本编号(merck2-XM_940181_s_at) -> 基因符号"""
import gzip, json, re, time, urllib.request, urllib.parse

BASE = "/root/workspace/.tmp/geo/"
SIGNATURE = ["ADRB2", "AKR1B10", "ALOX5AP", "CA2", "CAT", "CAV1",
             "CDKN2A", "MMP3", "NCF1", "OLR1", "TOP2A"]

def esearch(term, retmax=100):
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
           + urllib.parse.urlencode({"db": "nucleotide", "term": term,
                                     "retmax": retmax, "retmode": "json"}))
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)["esearchresult"]["idlist"]

def esummary_acc(ids):
    accs = []
    for i in range(0, len(ids), 100):
        chunk = ids[i:i+100]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
               + urllib.parse.urlencode({"db": "nucleotide", "id": ",".join(chunk),
                                         "retmode": "json"}))
        with urllib.request.urlopen(url, timeout=60) as r:
            d = json.load(r)["result"]
        for gid in chunk:
            info = d.get(gid, {})
            cap = info.get("caption", "")
            if cap:
                accs.append(cap.split(".")[0])
        time.sleep(0.4)
    return accs

gene2acc = {}
for g in SIGNATURE:
    ids = esearch(f'{g}[Gene Name] AND Homo sapiens[orgn] AND biomol_mrna[PROP]')
    accs = set()
    if ids:
        accs = set(esummary_acc(ids))
    gene2acc[g] = accs
    print(g, len(accs), sorted(accs)[:6], flush=True)

json.dump({g: sorted(a) for g, a in gene2acc.items()},
          open(BASE + "gse72094_acc_map.json", "w"), indent=1)

# 解析系列矩阵：样本标签 + 表达表
acc2gene = {}
for g, accs in gene2acc.items():
    for a in accs:
        acc2gene[a] = g

samples, labels, rows = [], [], []
in_expr = False
with gzip.open(BASE + "GSE72094_matrix.txt.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith('!Sample_characteristics_ch1') or line.startswith('!Sample_title'):
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            print("META:", parts[0], "|", parts[1:5], "...")
            if "tumor" in parts[0].lower() or "normal" in parts[0].lower() or "tissue" in parts[0].lower():
                labels_meta = parts[1:]
            continue
        if line.startswith("!series_matrix_table_begin"):
            in_expr = True; continue
        if line.startswith("!series_matrix_table_end"):
            break
        if not in_expr:
            continue
        parts = line.rstrip("\n").split("\t")
        if parts[0].strip('"') == "ID_REF":
            samples = [s.strip().strip('"') for s in parts[1:]]
            continue
        m = re.search(r"(N[MX]_\d+)", parts[0])
        if m and m.group(1) in acc2gene:
            rows.append((acc2gene[m.group(1)], parts[1:]))

print("matched probe rows:", len(rows), "| samples:", len(samples))

# 按基因聚合（多探针取平均）
import statistics
agg = {}
for g, vals in rows:
    try:
        v = [float(x) for x in vals]
    except ValueError:
        continue
    agg.setdefault(g, []).append(v)

with open(BASE + "GSE72094_signature_expr.csv", "w") as f:
    f.write("gene\t" + "\t".join(samples) + "\n")
    for g in SIGNATURE:
        vv = agg.get(g)
        if not vv:
            f.write(g + "\t" + "\t".join(["NA"] * len(samples)) + "\n")
            continue
        col = [statistics.mean(c) for c in zip(*vv)] if len(vv) > 1 else vv[0]
        f.write(g + "\t" + "\t".join(f"{x:.4f}" for x in col) + "\n")
print("genes covered:", sorted(agg), "| missing:", [g for g in SIGNATURE if g not in agg])
print("DONE -> GSE72094_signature_expr.csv")
