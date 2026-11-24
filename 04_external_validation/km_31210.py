# -*- coding: utf-8 -*-
"""GSE31210 外部验证：11基因签名评分 + 单基因，中位数分组，KM + log-rank
复用 km_72094.py 已验证的手写 km_fit/logrank（O1 只累加高分组事件的修法）"""
import csv, gzip, json, re
import numpy as np

BASE = "/root/workspace/.tmp/geo/ext_val/"
SIGNATURE = ["ADRB2","AKR1B10","ALOX5AP","CA2","CAT","CAV1",
             "CDKN2A","MMP3","NCF1","OLR1","TOP2A"]

def log(*a): print(*a, flush=True)

# ---------- 1) 元数据（GSE31210 特征行错位混排，必须按列解析） ----------
gsm = None
char_rows = []
with gzip.open(BASE + "GSE31210_series_matrix.txt.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsm = [s.strip().strip('"') for s in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            p = line.rstrip("\n").split("\t")[1:]
            char_rows.append([s.strip().strip('"') for s in p])
        elif line.startswith("!series_matrix_table_begin"):
            break

# 按列聚合每个样本的全部 "key: value"
sample_chars = {g: {} for g in gsm}
for row in char_rows:
    for i, g in enumerate(gsm):
        v = row[i].strip() if i < len(row) else ""
        if not v:
            continue
        if ":" in v:
            k, val = v.split(":", 1)
            sample_chars[g][k.strip().lower()] = val.strip()
        else:
            sample_chars[g][v.lower()] = ""

# 生存字段：OS = "days before death/censor" + "death: dead/alive"
# 复发（备用）= "days before relapse/censor" + "relapse: relapsed/not relapsed"
# 排除标记 = "exclude for prognosis analysis..." : exclude/none
meta = {}
excluded = []
for i, g in enumerate(gsm):
    c = sample_chars[g]
    if "days before death/censor" not in c:
        continue
    try:
        t = float(c["days before death/censor"])
    except ValueError:
        continue
    st = 1 if c.get("death", "").lower().startswith("dead") else 0
    ex = c.get("exclude for prognosis analysis due to incomplete resection or adjuvant therapy", "none").lower()
    meta[g] = (t, st, ex.startswith("exclude"))
log("samples with OS info:", len(meta),
    "| deaths:", sum(1 for v in meta.values() if v[1] == 1),
    "| flagged exclude:", sum(1 for v in meta.values() if v[2]))
excluded = [g for g, v in meta.items() if v[2]]

# ---------- 2) 表达矩阵 + 探针映射 ----------
samples = None
probe_rows = []
with gzip.open(BASE + "GSE31210_series_matrix.txt.gz", "rt", errors="replace") as f:
    in_table = False
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            in_table = True; continue
        if line.startswith("!series_matrix_table_end"):
            break
        if in_table:
            if samples is None:
                samples = [s.strip().strip('"') for s in line.rstrip("\n").split("\t")[1:]]
                log("expr samples:", len(samples))
                continue
            p = line.rstrip("\n").split("\t")
            probe_rows.append((p[0].strip('"'), p[1:]))
log("probes:", len(probe_rows))

# GPL570 annot: 提取 probe -> gene symbol
probe2gene = {}
cur = None
with gzip.open(BASE + "GPL570.annot.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith("^probe_set") or line.startswith("!platform_table_begin") or line.startswith("!annotation_begin"):
            continue
        if line.startswith("!annotation_end"):
            break
        if line.startswith("!") or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if parts[0].startswith("ID"):
            continue
        pid = parts[0].strip().strip('"')
        # annot 格式：ID / Gene title / Gene symbol / ...
        sym = parts[2].strip().strip('"') if len(parts) > 2 else ""
        if sym and sym != "--":
            probe2gene[pid] = sym.split("///")[0].strip()

log("annot mapped probes:", len(probe2gene))

# 11 基因多探针取均值
col_of = {s: i for i, s in enumerate(samples)}
# 主分析：按数据集标记剔除切缘不全/辅助治疗样本（原文献口径）
common_all = [s for s in samples if s in meta]
common = [s for s in common_all if not meta[s][2]]
T = np.array([meta[s][0] for s in common])
E = np.array([meta[s][1] for s in common])
log(f"matched with survival: {len(common_all)} | 主分析（剔除exclude标记）: {len(common)}")

Z = {}
for gene in SIGNATURE:
    vecs = []
    for pid, vals in probe_rows:
        g = probe2gene.get(pid)
        if g == gene:
            try:
                vecs.append(np.array([float(x) for x in vals]))
            except ValueError:
                pass
    if not vecs:
        log(f"!! {gene}: no probe found")
        Z[gene] = None
        continue
    m = np.mean(vecs, axis=0)[[col_of[s] for s in common]]
    Z[gene] = m
    log(f"{gene}: {len(vecs)} probes, mean-range {m.min():.1f}~{m.max():.1f}")

avail = [g for g in SIGNATURE if Z[g] is not None]
Zmat = np.array([(Z[g] - Z[g].mean()) / (Z[g].std() + 1e-12) for g in avail])
score = Zmat.mean(axis=0)

# ---------- 3) KM + log-rank ----------
def km_fit(t, e):
    order = np.argsort(t)
    t, e = t[order], e[order]
    times, surv = [0.0], [1.0]
    s = 1.0
    ut = np.unique(t[e == 1])
    for utime in ut:
        n = np.sum(t >= utime)
        d = np.sum((t == utime) & (e == 1))
        if n > 0:
            s *= (1 - d / n)
        times.append(utime); surv.append(s)
    return np.array(times), np.array(surv)

def logrank(t1, e1, t2, e2):
    t = np.concatenate([t1, t2]); e = np.concatenate([e1, e2])
    g = np.concatenate([np.zeros(len(t1), int), np.ones(len(t2), int)])
    O1 = E1 = V = 0.0
    for utime in np.unique(t[e == 1]):
        at_risk = np.sum(t >= utime)
        d = np.sum((t == utime) & (e == 1))
        n1 = np.sum((t >= utime) & (g == 1))
        d1 = np.sum((t == utime) & (e == 1) & (g == 1))
        O1 += d1
        E1 += d * n1 / at_risk
        if at_risk > 1:
            V += d * (n1 / at_risk) * (1 - n1 / at_risk) * (at_risk - d) / (at_risk - 1)
    stat = (O1 - E1) ** 2 / V
    from scipy.stats import chi2
    return stat, float(chi2.sf(stat, 1))

def km_plot(t1, e1, t2, e2, lab1, lab2, title, fname):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager, pyplot as plt
    font_manager.fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
    plt.rcParams["font.family"] = "Noto Sans CJK SC"
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(7, 5.5))
    for t, e, lab, c in [(t1, e1, lab1, "#d62728"), (t2, e2, lab2, "#1f77b4")]:
        tt, ss = km_fit(t, e)
        ax.step(tt, ss, where="post", color=c, label=lab, lw=2)
        ut = np.array(sorted(set(t[e == 0])))
        st_map = dict(zip(*km_fit(t, e)))
        ys = []
        for x in ut:
            prev = max([v for v in st_map if v <= x], default=0)
            ys.append(st_map[prev])
        ax.plot(ut, ys, "|", color=c, ms=8, mew=1.5)
    stat, p = logrank(t1, e1, t2, e2)
    ax.set_xlabel("生存时间（月）"); ax.set_ylabel("生存概率")
    ax.set_title(f"{title}\nlog-rank p = {p:.3g}")
    ax.legend(); ax.set_ylim(0, 1.02)
    plt.tight_layout(); plt.savefig(fname, dpi=160); plt.close()
    return p

med = np.median(score)
hi = score >= med
p_sig = km_plot(T[hi], E[hi], T[~hi], E[~hi],
                f"签名评分高 (n={hi.sum()})", f"签名评分低 (n={(~hi).sum()})",
                "GSE31210：11基因签名评分与总生存（中位数分组）",
                BASE + "km_signature_31210.png")
log(f"signature KM: log-rank p={p_sig:.4g} | 高组死亡 {E[hi].sum()}/{hi.sum()}, 低组死亡 {E[~hi].sum()}/{(~hi).sum()}")

per_gene = {}
for i, g in enumerate(avail):
    v = Zmat[i]
    m = v >= np.median(v)
    if E[m].sum() == 0 or E[~m].sum() == 0:
        per_gene[g] = None; continue
    p = logrank(T[m], E[m], T[~m], E[~m])[1]
    per_gene[g] = p
    if g in ("ADRB2", "TOP2A", "OLR1", "ALOX5AP"):
        km_plot(T[m], E[m], T[~m], E[~m],
                f"{g} 高表达 (n={m.sum()})", f"{g} 低表达 (n={(~m).sum()})",
                f"GSE31210：{g} 表达与总生存（中位数分组）",
                BASE + f"km_{g}_31210.png")
log("per-gene log-rank p:")
for g, p in sorted(per_gene.items(), key=lambda x: (x[1] is None, x[1])):
    log(f"  {g:9s} p={p if p is None else ('%.4g' % p)}")

json.dump({"signature_logrank_p": p_sig, "per_gene": per_gene,
           "n": len(common), "deaths": int(E.sum()),
           "genes_available": avail, "genes_missing": [g for g in SIGNATURE if g not in avail],
           "direction": "high score vs low score, median split"},
          open(BASE + "km_results_31210.json", "w"), indent=1)
log("DONE -> km_signature_31210.png, km_results_31210.json")
