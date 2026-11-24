import gzip, json
from collections import Counter
import numpy as np

base = "/root/workspace/.tmp/geo/"
out = {}

for gse in ["GSE19188", "GSE30219"]:
    path = f"{base}{gse}_matrix.txt.gz"
    meta = {}
    expr_vals = []
    probe_ids = []
    reading_expr = False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                reading_expr = True
                continue
            if line.startswith("!series_matrix_table_end"):
                reading_expr = False
                continue
            if reading_expr:
                if line.startswith('"ID_REF"') or line.startswith("ID_REF"):
                    continue
                parts = line.split("\t")
                probe_ids.append(parts[0].strip().strip('"'))
                expr_vals.append([float(x) if x not in ("", "null", "NA") else np.nan for x in parts[1:]])
            elif line.startswith("!"):
                p = line.split("\t")
                key = p[0].lstrip("!").strip()
                meta.setdefault(key, []).append([v.strip().strip('"') for v in p[1:]])

    geo_ids = meta.get("Sample_geo_accession", [[]])[0]
    chars = meta.get("Sample_characteristics_ch1", [])
    n = len(geo_ids)

    tissue_row = None
    for row in chars:
        joined = " ".join(row).lower()
        if "tissue" in joined or "healthy" in joined or "tumour" in joined or "tumor" in joined:
            tissue_row = row
            break

    labels = []
    for i in range(n):
        tv = (tissue_row[i] if tissue_row and i < len(tissue_row) else "").lower()
        title = (meta.get("Sample_title", [[]])[0][i] if meta.get("Sample_title") and i < len(meta["Sample_title"][0]) else "").lower()
        if any(k in tv or k in title for k in ("healthy", "non tumoral", "nontumoral", "normal")):
            labels.append("NORMAL")
        elif "tumor" in tv or "tumour" in tv:
            labels.append("TUMOR")
        else:
            labels.append("OTHER")

    values = np.array(expr_vals, dtype=np.float32)
    np.save(f"{base}{gse}_expr.npy", values)
    with open(f"{base}{gse}_probes.txt", "w") as f:
        f.write("\n".join(probe_ids))
    with open(f"{base}{gse}_labels.json", "w") as f:
        json.dump({"geo_ids": geo_ids, "labels": labels}, f)

    print(f"{gse}: {dict(Counter(labels))} probes={len(probe_ids)} shape={values.shape}")
    del expr_vals, values

print("DONE")
