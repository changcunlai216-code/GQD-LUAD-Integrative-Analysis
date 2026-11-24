# -*- coding: utf-8 -*-
"""免疫浸润准备：下载 TCGA-LUAD 表达矩阵 + LM22 签名矩阵"""
import os, sys, urllib.request

GEO = "/root/workspace/.tmp/geo"

def log(*a):
    print(*a, flush=True)

# 1) TCGA-LUAD TPM 表达矩阵（UCSC Xena GDC hub）
dest = f"{GEO}/TCGA-LUAD_star_tpm.tsv.gz"
if not (os.path.exists(dest) and os.path.getsize(dest) > 1e6):
    for url in [
        "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LUAD.star_tpm.tsv.gz",
        "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LUAD.gene_tpm.tsv.gz",
    ]:
        try:
            log("downloading", url)
            urllib.request.urlretrieve(url, dest)
            log("ok:", os.path.getsize(dest), "bytes")
            break
        except Exception as e:
            log("FAIL:", e)
else:
    log("TCGA-LUAD already present:", os.path.getsize(dest), "bytes")

# 2) LM22 签名矩阵（CIBERSORT 22 种免疫细胞）
dest22 = f"{GEO}/LM22.txt"
if not (os.path.exists(dest22) and os.path.getsize(dest22) > 1e5):
    for url in [
        "https://raw.githubusercontent.com/ICGC-TCGA-PanCancer/immunedeconv/master/inst/extdata/LM22.txt",
        "https://raw.githubusercontent.com/svigneish/CIBERSORT/master/LM22.txt",
        "https://raw.githubusercontent.com/Amalab/PyMicroCibersort/main/LM22.txt",
        "https://cibersortx.stanford.edu/tcshelp.php?down=LM22.txt",
    ]:
        try:
            log("trying LM22:", url)
            urllib.request.urlretrieve(url, dest22)
            size = os.path.getsize(dest22)
            if size > 1e5:
                log("LM22 ok:", size, "bytes")
                break
            log("LM22 too small, next")
        except Exception as e:
            log("LM22 FAIL:", e)
else:
    log("LM22 already present:", os.path.getsize(dest22), "bytes")

log("DONE")
