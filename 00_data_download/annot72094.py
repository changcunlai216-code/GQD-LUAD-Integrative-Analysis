# -*- coding: utf-8 -*-
"""GSE72094 平台注释转换：GPL15048 探针 -> 基因符号，输出基因级表达矩阵 CSV"""
import gzip, io, re, sys, urllib.request

GEO = "/root/workspace/.tmp/geo"
SOFT_URLS = [
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GPL15048&format=file",
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL150xx/GPL15048/soft/GPL15048_family.soft.gz",
]
MATRIX = f"{GEO}/GSE72094_matrix.txt.gz"
OUT = f"{GEO}/GSE72094_expr_genes.csv"
UNMAP = f"{GEO}/GSE72094_unmapped_probes.txt"

def log(*a):
    print(*a, flush=True)

# 1) 下载平台注释
log("downloading GPL15048 annotation ...")
soft = None
for url in SOFT_URLS:
    try:
        with urllib.request.urlopen(url, timeout=120) as r:
            soft = gzip.decompress(r.read()).decode("utf-8", errors="replace")
        log("annot ok:", url)
        break
    except Exception as e:
        log("annot fail:", url, e)
if soft is None:
    sys.exit("FATAL: cannot download GPL15048 annotation")

# 2) 解析 !Platform_table：探针 ID 与基因符号列
probe_col = gene_col = None
probe2gene = {}
in_table = False
for line in soft.splitlines():
    if line.startswith("!platform_table_begin"):
        in_table = True
        continue
    if line.startswith("!platform_table_end"):
        break
    if in_table:
        if probe_col is None:
            cols = [c.strip().strip('"') for c in line.split("\t")]
            for i, c in enumerate(cols):
                cl = c.lower()
                if cl in ("id", "probe_id", "probeid", "probe_name", "probe name"):
                    probe_col = i
                if ("gene" in cl and "symbol" in cl) or cl in ("gene_symbol", "gene symbol", "symbol"):
                    gene_col = i
            log("annot columns:", cols, "-> probe", probe_col, "gene", gene_col)
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(probe_col, gene_col):
            continue
        probe = parts[probe_col].strip().strip('"')
        gene = parts[gene_col].strip().strip('"')
        gene = re.sub(r"\s.*$", "", gene)  # 去掉 "symbol // note" 尾巴
        if probe and gene and gene not in ("", "---"):
            probe2gene[probe] = gene
log("probe->gene pairs:", len(probe2gene))

# 3) 读系列矩阵表达表
log("reading GSE72094 series matrix ...")
samples, rows, in_expr = [], [], False
with gzip.open(MATRIX, "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            in_expr = True
            continue
        if line.startswith("!series_matrix_table_end"):
            break
        if not in_expr:
            continue
        parts = line.rstrip("\n").split("\t")
        if parts[0] == "ID_REF":
            samples = [s.strip().strip('"').replace("_", "-") for s in parts[1:]]
            log("samples:", len(samples))
            continue
        rows.append((parts[0], [x for x in parts[1:]]))
log("probe rows:", len(rows))

# 4) 映射并按基因聚合（同基因多探针取平均）
import statistics
gene_vals, unmapped = {}, []
for probe, vals in rows:
    g = probe2gene.get(probe)
    if not g:
        unmapped.append(probe)
        continue
    try:
        v = [float(x) for x in vals]
    except ValueError:
        continue
    gene_vals.setdefault(g, []).append(v)

with open(OUT, "w") as f:
    f.write("gene\t" + "\t".join(samples) + "\n")
    for g, vv in sorted(gene_vals.items()):
        if len(vv) == 1:
            agg = vv[0]
        else:
            agg = [statistics.mean(col) for col in zip(*vv)]
        f.write(g + "\t" + "\t".join(f"{x:.4f}" for x in agg) + "\n")
with open(UNMAP, "w") as f:
    f.write("\n".join(unmapped))
log("genes written:", len(gene_vals), "| unmapped probes:", len(unmapped))
log("DONE ->", OUT)
