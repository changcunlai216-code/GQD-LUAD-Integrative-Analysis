import time, warnings, glob, json
warnings.filterwarnings("ignore")
import scanpy as sc, liana as li
import pandas as pd, numpy as np
t0=time.time()
ann = pd.read_csv("singlecell_out/cell_annotations.csv", index_col=0)
files = sorted(glob.glob("GSM33040*_processed_data.txt.gz"))
allres = []
for f in files:
    gsm = f.split("_")[0]
    t1=time.time()
    df = pd.read_csv(f, sep="\t", index_col=0).T
    sub = ann[ann.index.str.startswith(gsm+"_")]
    sub.index = [x.replace(gsm+"_","") for x in sub.index]
    common = df.index.intersection(sub.index)
    df = df.loc[common]; lab = sub.loc[common,'cell_type']
    tissue = sub.loc[common,'tissue'].iloc[0]; patient = sub.loc[common,'patient'].iloc[0]
    X = sc.AnnData(df.values.astype(np.float32),
                   obs=pd.DataFrame({"cell_type":lab.values}, index=df.index),
                   var=pd.DataFrame(index=df.columns))
    X.var_names_make_unique()
    sc.pp.normalize_total(X, target_sum=1e4); sc.pp.log1p(X)
    li.mt.rank_aggregate(X, groupby="cell_type", resource_name="consensus", verbose=False, use_raw=False, n_perms=100)
    res = X.uns["liana_res"].copy()
    res["gsm"]=gsm; res["patient"]=patient; res["tissue"]=tissue
    allres.append(res)
    print(f"{gsm} {tissue} cells={X.n_obs} pairs={len(res)} {time.time()-t1:.0f}s", flush=True)
big = pd.concat(allres)
big.to_csv("liana_out/liana_all_samples.csv", index=False)
# 肿瘤vs正常：按 cell-type pair 汇总 magnitude_rank 中位数
summ = big.groupby(["tissue","source","target"])[["magnitude_rank","specificity_rank"]].median().reset_index()
summ.to_csv("liana_out/liana_tumor_vs_normal_summary.csv", index=False)
meta = {"n_samples": len(files), "n_cells_total": int(sum(len(pd.read_csv(f,sep='\t',index_col=0).columns) for f in files),), "runtime_s": round(time.time()-t0)}
json.dump(meta, open("liana_out/meta.json","w"), ensure_ascii=False, indent=1)
print("ALL DONE", meta)