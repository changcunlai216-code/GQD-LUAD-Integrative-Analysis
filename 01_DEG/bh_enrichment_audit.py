# -*- coding: utf-8 -*-
"""B档档案核查计算：FDR/Cox/外验AUC/富集OR"""
import csv, gzip, json
import numpy as np
from scipy.optimize import minimize

BASE = "/root/workspace/.tmp/geo/"
SIGNATURE = ["ADRB2","AKR1B10","ALOX5AP","CA2","CAT","CAV1",
             "CDKN2A","MMP3","NCF1","OLR1","TOP2A"]
out = {}

# ---------- 1) 90对相关的 BH-FDR ----------
p = np.load(BASE + "corr_72094_p.npy")
print("corr p matrix shape:", p.shape)
flat = p.flatten()
n_sig = int((flat < 0.01).sum())
order = np.argsort(flat)
m = len(flat)
bh = np.minimum.accumulate((flat[order] * m / (np.arange(m) + 1))[::-1])[::-1]
q = np.empty(m); q[order] = np.clip(bh, 0, 1)
out["fdr"] = {
    "tests": m, "p_lt_0.01": n_sig,
    "bh_fdr_lt_0.05": int((q < 0.05).sum()),
    "bh_fdr_lt_0.10": int((q < 0.10).sum()),
    "min_bh_q_among_p0.01": float(q[flat < 0.01].min()),
}

# ---------- 2) GSE72094 Cox HR ----------
meta = {}
gsm = None; fields = {}
with gzip.open(BASE + "GSE72094_matrix.txt.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsm = [s.strip().strip('"') for s in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            pr = line.rstrip("\n").split("\t")[1:]
            key = pr[0].strip('"').split(":")[0].strip()
            fields[key] = [s.strip().strip('"').split(":")[-1].strip() for s in pr]
        elif line.startswith("!series_matrix_table_begin"):
            break
days = fields["survival_time_in_days"]; vital = fields["vital_status"]
for i, g in enumerate(gsm):
    try: t = float(days[i])
    except (ValueError, TypeError): continue
    meta[g] = (t, 1 if vital[i].lower().startswith("dead") else 0)

samples = None; expr = {}
with open(BASE + "GSE72094_signature_expr.csv") as f:
    r = csv.reader(f, delimiter="\t")
    samples = next(r)[1:]
    for row in r:
        expr[row[0]] = np.array([float(x) for x in row[1:]])
common = [s for s in samples if s in meta]
T = np.array([meta[s][0] for s in common])
E = np.array([meta[s][1] for s in common])
idx = {s: samples.index(s) for s in common}

def zscore(v): return (v - v.mean()) / (v.std() + 1e-12)
Z = np.array([zscore(expr[g][[idx[s] for s in common]]) for g in SIGNATURE])
score = Z.mean(axis=0)
adrb2 = zscore(expr["ADRB2"][[idx[s] for s in common]])

def cox_efron(t, e, x):
    """单协变量 Cox，Efron 结局处理，返回 (logHR, se, HR, CI, p)"""
    x = (x - x.mean()) / x.std()
    o = np.argsort(-t); t, e, x = t[o], e[o], x[o]  # 降序
    n = len(t)
    def nll(beta):
        s = 0.0
        i = 0
        while i < n:
            if e[i] == 0: i += 1; continue
            j = i
            while j + 1 < n and t[j+1] == t[i] and e[j+1] == 1: j += 1
            d = j - i + 1
            S0 = np.exp(x[i:]).sum()
            S1 = (x[i:] * np.exp(x[i:])).sum()
            risk = np.exp(beta * x[i:]).sum()
            risk_x = (x[i:] * np.exp(beta * x[i:])).sum()
            for l in range(d):
                s += np.log(risk) - np.log(S0 - l/d * (S0 - risk)) \
                     - (beta * x[i+l] - (S1 - l/d * (S1 - risk_x)) / (S0 - l/d * (S0 - risk)))
            i = j + 1
        return s
    res = minimize(nll, np.array([0.0]), method="Nelder-Mead",
                   options={"xatol":1e-8,"fatol":1e-10})
    beta = res.x[0]
    h = 1e-5
    d2 = (nll(np.array([beta+h])) - 2*nll(np.array([beta])) + nll(np.array([beta-h]))) / h**2
    se = 1/np.sqrt(d2)
    from scipy.stats import norm
    z = beta/se; pv = 2*norm.sf(abs(z))
    return beta, se, np.exp(beta), np.exp(beta - 1.96*se), np.exp(beta + 1.96*se), pv

for name, x in [("signature_score", score), ("ADRB2", adrb2)]:
    beta, se, hr, lo, hi, pv = cox_efron(T.astype(float), E, x.astype(float))
    out.setdefault("cox", {})[name] = {
        "n": len(T), "events": int(E.sum()),
        "HR": round(float(hr), 3), "CI95": [round(float(lo), 3), round(float(hi), 3)], "p": f"{float(pv):.2e}",
    }

# ---------- 3) GSE30219 外部诊断 AUC ----------
labels = json.load(open(BASE + "GSE30219_labels.json"))
lab = labels["labels"]
exprE = np.load(BASE + "GSE30219_expr.npy")
probes = [l.strip() for l in open(BASE + "GSE30219_probes.txt")]
annot = {}
with gzip.open(BASE + "GPL570.annot.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith("^") or line.startswith("!") or line.startswith("#") or not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3: continue
        pr = parts[0].strip(); sym = parts[2].strip()
        if sym and sym != "--": annot.setdefault(sym, []).append(pr)
aucs = {}
for g in SIGNATURE:
    prs = annot.get(g, [])
    if not prs: aucs[g] = None; continue
    rows = [probes.index(pr) for pr in prs if pr in probes]
    if not rows: aucs[g] = None; continue
    v = exprE[rows].mean(axis=0)
    tum = v[np.array(lab) == "TUMOR"]; nor = v[np.array(lab) == "NORMAL"]
    # AUC = Mann-Whitney U / (n1*n2)
    allv = np.concatenate([tum, nor])
    ranks = np.empty(len(allv)); ranks[np.argsort(allv)] = np.arange(1, len(allv)+1)
    # 处理并列：用平均秩
    srt = np.sort(allv); r = np.arange(1, len(allv)+1).astype(float)
    i = 0
    while i < len(srt):
        j = i
        while j+1 < len(srt) and srt[j+1] == srt[i]: j += 1
        if j > i: ranks[np.argsort(allv)[i:j+1]] = (i+1+j+1)/2
        i = j+1
    r1 = ranks[:len(tum)].sum()
    u = r1 - len(tum)*(len(tum)+1)/2
    aucs[g] = round(u / (len(tum)*len(nor)), 3)
zs = []
for g in SIGNATURE:
    prs = annot.get(g, []); rows = [probes.index(pr) for pr in prs if pr in probes]
    v = exprE[rows].mean(axis=0); zs.append((v - v.mean())/(v.std()+1e-12))
sc = np.mean(zs, axis=0)
tum = sc[np.array(lab) == "TUMOR"]; nor = sc[np.array(lab) == "NORMAL"]
allv = np.concatenate([tum, nor])
ranks = np.empty(len(allv))
order = np.argsort(allv); srt = allv[order]
r = np.arange(1, len(allv)+1).astype(float)
i = 0
while i < len(srt):
    j = i
    while j+1 < len(srt) and srt[j+1] == srt[i]: j += 1
    r[i:j+1] = (i+1+j+1)/2; i = j+1
ranks[order] = r
u = ranks[:len(tum)].sum() - len(tum)*(len(tum)+1)/2
aucs["signature_score"] = round(u/(len(tum)*len(nor)), 3)
out["gse30219_external"] = {
    "n_tumor": int((np.array(lab)=="TUMOR").sum()),
    "n_normal": int((np.array(lab)=="NORMAL").sum()),
    "AUC_tumor_vs_normal": aucs,
}

# ---------- 4) 富集四格表 OR ----------
v2 = json.load(open("/root/workspace/projects/2282626/data/step2_验货_v2.json"))["GSE19188"]
N = v2["N"]; tested = v2["tested"]; strict_n = v2["strict_n"]
bg_rate = v2["bg_strict_rate"]
bg_strict = round(bg_rate * N)
a = strict_n; b = tested - strict_n
c = bg_strict; d = N - tested - bg_strict
OR = (a*d)/(b*c)
from scipy.stats import fisher_exact
orr, pfish = fisher_exact([[a, b], [c, d]])
out["enrichment"] = {
    "table": {"DEG测试集命中": a, "DEG测试集未命中": b, "背景命中": c, "背景未命中": d},
    "OR": round(OR, 2), "fisher_p": f"{pfish:.2e}",
    "fold": round((a/tested)/(c/N), 2),
}

print(json.dumps(out, indent=1, ensure_ascii=False))
json.dump(out, open(BASE + "b_audit_results.json", "w"), ensure_ascii=False, indent=1)
