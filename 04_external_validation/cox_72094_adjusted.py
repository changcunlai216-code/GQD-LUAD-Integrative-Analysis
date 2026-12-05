# -*- coding: utf-8 -*-
"""GSE72094 多因素 Cox：11基因签名评分 + 临床协变量（年龄/分期/性别/吸烟）"""
import csv, gzip, json
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test

BASE = "/root/workspace/.tmp/geo/"
SIGNATURE = ["ADRB2","AKR1B10","ALOX5AP","CA2","CAT","CAV1",
             "CDKN2A","MMP3","NCF1","OLR1","TOP2A"]

# ---------- 1) 临床信息（与 km_72094.py 同一解析逻辑） ----------
gsm = None
fields = {}
with gzip.open(BASE + "GSE72094_matrix.txt.gz", "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsm = [s.strip().strip('"') for s in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            p = line.rstrip("\n").split("\t")[1:]
            key = p[0].strip('"').split(":")[0].strip()
            fields[key] = [s.strip().strip('"').split(":")[-1].strip() for s in p]
        elif line.startswith("!series_matrix_table_begin"):
            break

clin = pd.DataFrame({
    "gsm": gsm,
    "time": pd.to_numeric(fields["survival_time_in_days"], errors="coerce"),
    "event": [1 if v.lower().startswith("dead") else 0 for v in fields["vital_status"]],
    "age": pd.to_numeric(fields["age_at_diagnosis"], errors="coerce"),
    "gender": fields["gender"],
    "stage_raw": fields["Stage"],
    "smoking": fields["smoking_status"],
})
# 分期取首位数字 1-4；无效置 NaN
clin["stage"] = pd.to_numeric(clin["stage_raw"].str.extract(r"(\d)")[0], errors="coerce")
clin["gender"] = clin["gender"].map({"F": "F", "M": "M"}).fillna(np.nan)
clin = clin[clin["time"].notna() & clin["event"].notna()].copy()
print("with survival:", len(clin), "| deaths:", int(clin["event"].sum()))

# ---------- 2) 签名评分（与 km_72094.py 完全一致） ----------
expr = {}
with open(BASE + "GSE72094_signature_expr.csv") as f:
    r = csv.reader(f, delimiter="\t"); next(r)
    for row in r:
        expr[row[0]] = np.array([float(x) for x in row[1:]])
with open(BASE + "GSE72094_signature_expr.csv") as f:
    samples = f.readline().rstrip("\n").split("\t")[1:]

common = [s for s in samples if s in set(clin["gsm"])]
Z = np.zeros((len(SIGNATURE), len(common)))
for i, g in enumerate(SIGNATURE):
    v = expr[g][[samples.index(s) for s in common]]
    Z[i] = (v - v.mean()) / (v.std() + 1e-12)
score = Z.mean(axis=0)

df = clin.set_index("gsm").loc[common].copy()
df["score"] = score
df["age"] = df["age"].fillna(df["age"].median())
df["stage"] = df["stage"].fillna(1)  # 缺失分期按最低期处理（敏感性另查）
df["male"] = (df["gender"] == "M").astype(int)
df["ever_smoker"] = df["smoking"].map({"Ever": 1, "Never": 0}).fillna(0).astype(int)
print("stage dist:", df["stage"].value_counts().sort_index().to_dict())
print("missing stage filled:", int(clin["stage"].isna().sum()))

# ---------- 3) Cox 模型 ----------
def fit_cox(data, cols, label):
    cph = CoxPHFitter()
    cph.fit(data[["time", "event"] + cols], duration_col="time", event_col="event")
    s = cph.summary[["coef", "exp(coef)", "p"]].round(4)
    print(f"\n=== {label} ===")
    print(s.to_string())
    return cph

# 单因素（复现 HR=0.80）
c1 = fit_cox(df, ["score"], "Univariate: signature only")
# 多因素：签名 + 年龄 + 分期 + 性别
c2 = fit_cox(df, ["score", "age", "stage", "male"], "Multivariate: + age/stage/sex")
# 多因素：再加吸烟
c3 = fit_cox(df, ["score", "age", "stage", "male", "ever_smoker"], "Multivariate: + smoking")

# PH 假定检验（多因素主模型）
ph = proportional_hazard_test(c2, df[["time", "event", "score", "age", "stage", "male"]], time_transform="rank")
print("\n=== PH assumption (multivariate main) ===")
print(ph.summary[["test_statistic", "p"]].round(4).to_string())

# C-index
print("\nC-index univariate:", round(c1.concordance_index_, 4))
print("C-index multivariate:", round(c2.concordance_index_, 4))

# 保存
out = {
    "n": int(len(df)), "deaths": int(df["event"].sum()),
    "univariate": c1.summary[["coef", "exp(coef)", "p"]].to_dict(),
    "multivariate": c2.summary[["coef", "exp(coef)", "p"]].to_dict(),
    "multivariate_smoking": c3.summary[["coef", "exp(coef)", "p"]].to_dict(),
    "c_index": {"uni": c1.concordance_index_, "multi": c2.concordance_index_},
}
with open(BASE + "cox_72094_adjusted_results.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print("\nsaved -> cox_72094_adjusted_results.json")
