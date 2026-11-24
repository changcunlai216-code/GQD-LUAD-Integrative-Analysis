# -*- coding: utf-8 -*-
"""GSE117570 单细胞矩阵补下载 v2：按样本逐个抓 processed data 文件"""
import os, re, sys, urllib.request

GEO = "/root/workspace/.tmp/geo"
GSM = ["GSM3304007_P1_Tumor", "GSM3304008_P1_Normal", "GSM3304009_P2_Tumor",
       "GSM3304010_P2_Normal", "GSM3304011_P3_Tumor", "GSM3304012_P3_Normal",
       "GSM3304013_P4_Tumor", "GSM3304014_P4_Normal"]

def log(*a):
    print(*a, flush=True)

for name in GSM:
    gsm = name.split("_")[0]
    grp = gsm[:7] + "nnn"          # GSM3304nnn
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{grp}/{gsm}/suppl/{name}_processed_data.txt.gz"
    dest = os.path.join(GEO, name + "_processed_data.txt.gz")
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        log("skip existing:", name); continue
    log("downloading", url)
    try:
        urllib.request.urlretrieve(url, dest)
        log("ok:", name, os.path.getsize(dest), "bytes")
    except Exception as e:
        log("FAIL:", name, e)
log("DONE")
