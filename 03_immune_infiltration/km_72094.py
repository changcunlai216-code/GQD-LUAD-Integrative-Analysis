# -*- coding: utf-8 -*-
"""GSE72094 KM 生存验证：11基因签名评分 + 单基因，中位数分组，KM + log-rank"""
import csv, gzip, json
import numpy as np

BASE = "/root/workspace/.tmp/geo/"
SIGNATURE = ["ADRB2","AKR1B10","ALOX5AP","CA2","CAT","CAV1",
             "CDKN2A","MMP3","NCF1","OLR1","TOP2A"]

def log(*a): print(*a, flush=True)

# ---------- 1) 生存信息 ----------
meta = {}   # gsm -> (days, status)
fields = {}
with gzip.open(BASE + "GSE72094_matrix.txt.gz", "rt", errors="replace") as f:
    gsm = None
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsm = [s.strip().strip('"') for s in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            p = line.rstrip("\n").split("\t")[1:]
            key = p[0].strip('"').split(":")[0].strip()
            vals = [s.strip().strip('"').split(":")[-1].strip() for s in p]
            fields[key] = vals
        elif line.startswith("!series_matrix_table_begin"):
            break
days = fields["survival_time_in_days"]
vital = fields["vital_status"]
for i, g in enumerate(gsm):
    try:
        t = float(days[i])
    except (ValueError, TypeError):
        continue
    st = 1 if vital[i].lower().startswith("dead") else 0
    meta[g] = (t, st)
log("survival info:", len(meta), "| deaths:", sum(1 for v in meta.values() if v[1] == 1))

# ---------- 2) 表达 ----------
expr = {}
with open(BASE + "GSE72094_signature_expr.csv") as f:
    r = csv.reader(f, delimiter="\t"); next(r)
    for row in r:
        expr[row[0]] = np.array([float(x) for x in row[1:]])
samples = None
with open(BASE + "GSE72094_signature_expr.csv") as f:
    samples = f.readline().rstrip("\n").split("\t")[1:]
log("expr samples:", len(samples))

# GSM -> 表达列：signature_expr.csv 的列顺序即 series matrix 样本顺序
common = [s for s in samples if s in meta]
T = np.array([meta[s][0] for s in common])
E = np.array([meta[s][1] for s in common])
log("matched with survival:", len(common))

# 签名评分 = 11 基因 z-score 均值
Z = np.zeros((len(SIGNATURE), len(common)))
for i, g in enumerate(SIGNATURE):
    v = expr[g][[samples.index(s) for s in common]]
    Z[i] = (v - v.mean()) / (v.std() + 1e-12)
score = Z.mean(axis=0)

# ---------- 3) KM + log-rank（手写实现） ----------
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
        # censoring ticks
        ut = np.array(sorted(set(t[e == 0])))
        st_map = dict(zip(*km_fit(t, e)))
        ys = []
        for x in ut:
            prev = max([v for v in st_map if v <= x], default=0)
            ys.append(st_map[prev])
        ax.plot(ut, ys, "|", color=c, ms=8, mew=1.5)
    stat, p = logrank(t1, e1, t2, e2)
    ax.set_xlabel("生存时间（天）"); ax.set_ylabel("生存概率")
    ax.set_title(f"{title}\nlog-rank p = {p:.3g}")
    ax.legend(); ax.set_ylim(0, 1.02)
    plt.tight_layout(); plt.savefig(fname, dpi=160); plt.close()
    return p

med = np.median(score)
hi = score >= med
p_sig = km_plot(T[hi], E[hi], T[~hi], E[~hi],
                f"签名评分高 (n={hi.sum()})", f"签名评分低 (n={(~hi).sum()})",
                "GSE72094：11基因签名评分与总生存（中位数分组）",
                BASE + "km_signature.png")
log(f"signature KM: log-rank p={p_sig:.4g} | 高组死亡 {E[hi].sum()}/{hi.sum()}, 低组死亡 {E[~hi].sum()}/{(~hi).sum()}")

# 单基因（每个基因也出一张，重点看 ADRB2）
per_gene = {}
for i, g in enumerate(SIGNATURE):
    v = Z[i]
    m = v >= np.median(v)
    if E[m].sum() == 0 or E[~m].sum() == 0:
        per_gene[g] = None; continue
    p = logrank(T[m], E[m], T[~m], E[~m])[1]
    per_gene[g] = p
    if g in ("ADRB2", "TOP2A", "NCF1", "CDKN2A"):
        km_plot(T[m], E[m], T[~m], E[~m],
                f"{g} 高表达 (n={m.sum()})", f"{g} 低表达 (n={(~m).sum()})",
                f"GSE72094：{g} 表达与总生存（中位数分组）",
                BASE + f"km_{g}.png")
log("per-gene log-rank p:")
for g, p in sorted(per_gene.items(), key=lambda x: (x[1] is None, x[1])):
    log(f"  {g:9s} p={p if p is None else round(p, 4)}")

json.dump({"signature_logrank_p": p_sig, "per_gene": per_gene,
           "n": len(common), "deaths": int(E.sum())},
          open(BASE + "km_results.json", "w"), indent=1)
log("DONE -> km_signature.png, km_results.json")
