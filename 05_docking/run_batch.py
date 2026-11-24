# -*- coding: utf-8 -*-
"""批量分子对接：11 标志基因受体 × 16 个成分配对（Vina, exhaustiveness=8）"""
import json, os, sys, urllib.request
import numpy as np

BASE = "/root/workspace/.tmp/geo/docking_batch/"
os.makedirs(BASE, exist_ok=True)

# 受体配置：PDB / 锚点配体（None=质心盲盒）/ 保留链（None=全部）/ 排除的辅助因子
RECEPTORS = {
    "ADRB2":  dict(pdb="2RH1", anchor={"CAU"}, chains=None, exclude=set()),
    "AKR1B10":dict(pdb="1ZUA", anchor={"TOL"}, chains=None, exclude={"NAP","NDP","NAD"}),
    "ALOX5AP":dict(pdb="6VGC", anchor=None, chains=None, exclude=set()),
    "CA2":    dict(pdb="1BCD", anchor=None, chains=None, exclude=set()),
    "CAT":    dict(pdb="1DGF", anchor={"HEM"}, chains=None, exclude={"NAP","NDP"}),
    "CAV1":   dict(pdb="7SC0", anchor=None, chains=None, exclude=set(), keep_chain="auto"),
    "CDKN2A": dict(pdb="1BI7", anchor=None, chains=None, exclude=set(), keep_chain="B"),
    "MMP3":   dict(pdb="1CIZ", anchor=None, chains=None, exclude=set()),
    "NCF1":   dict(pdb="1KQ6", anchor=None, chains=None, exclude=set()),
    "OLR1":   dict(pdb="6TL7", anchor=None, chains=None, exclude=set()),
    "TOP2A":  dict(pdb="1ZXM", anchor={"ANP"}, chains=None, exclude=set()),
}
# CAV1/CDKN2A 只保留目标蛋白链（复合物里去掉 nanobody/cavin）
UNIPROT_CHAIN = {"CAV1": ("7SC0", "Q03135"), "CDKN2A": ("7OZT", "P42771")}

PAIRS = [(g, c) for g, c, _ in json.load(open("/root/workspace/.tmp/geo/docking_pairs.json"))]
EXCLUDE_RES = {"HOH","WAT","SO4","PO4","CL","NA","MG","ZN","CA","K","GOL","EDO",
               "MES","TRS","ACT","DMS","PEG","BME","MPD","FMT","NH4","SCN","IOD",
               "CLR","PLM","12P","PE5","PE8","BOG","DDM","LMT","C8E","CHS",
               "PG4","P6G","OLA","OLC","STE","MYR","1PE","2PE","EPE","B3P"}

def log(*a): print(*a, flush=True)

def fetch(url, dest, binary=False):
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    for i in range(3):
        try:
            urllib.request.urlretrieve(url, dest)
            return dest
        except Exception as e:
            log("  fetch retry", i, e)
    raise RuntimeError("fetch fail " + url)

from openbabel import pybel
from vina import Vina

def prep_receptor(gene):
    """返回 (pdbqt路径, 盒中心)"""
    cfg = RECEPTORS[gene]
    out = BASE + f"receptor_{gene}.pdbqt"
    if os.path.exists(out):
        center = json.load(open(BASE + f"receptor_{gene}_box.json"))
        return out, np.array(center)
    pdb = fetch(f"https://files.rcsb.org/download/{cfg['pdb']}.pdb", BASE + f"rec_{gene}.pdb")
    keep = cfg.get("keep_chain")
    if keep == "auto":
        pid, acc = UNIPROT_CHAIN[gene]
        with urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/1", timeout=30) as r:
            d = json.load(r)
        auth = d["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
        keep = auth[0]
        log(f"  {gene}: keep chain {keep} (uniprot {acc})")
    atoms, het = [], []
    for line in open(pdb, errors="replace"):
        if line.startswith("ATOM"):
            if keep and line[21] != keep:
                continue
            atoms.append(line)
        elif line.startswith("HETATM"):
            res = line[17:20].strip()
            if res in EXCLUDE_RES or res in cfg["exclude"]:
                continue
            if keep and line[21] != keep:
                continue
            het.append(line)
    with open(BASE + f"rec_{gene}_clean.pdb", "w") as f:
        f.writelines(atoms + het)
    mol = next(pybel.readfile("pdb", BASE + f"rec_{gene}_clean.pdb"))
    mol.addh()
    for a in mol:
        pass
    mol.write("pdbqt", out, overwrite=True)
    # 清理 vina 不认的柔性标记行
    lines = [l for l in open(out) if l.startswith(("ATOM", "HETATM"))]
    with open(out, "w") as f:
        f.writelines(lines)
    # 盒中心：显式锚点 > 最大药物样 HETATM > 蛋白质心（盲盒）
    if cfg["anchor"]:
        anchor_lines = [l for l in (atoms + het) if l.startswith("HETATM") and l[17:20].strip() in cfg["anchor"]]
    elif het:
        from collections import Counter
        resn = [l[17:20].strip() for l in het]
        biggest = Counter(resn).most_common(1)[0][0]
        anchor_lines = [l for l in het if l[17:20].strip() == biggest]
        log(f"  {gene}: anchor = {biggest}")
    else:
        anchor_lines = []
        log(f"  {gene}: no ligand -> centroid blind box")
    src = anchor_lines if anchor_lines else atoms
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in src])
    center = xyz.mean(axis=0) if len(xyz) else np.zeros(3)
    json.dump(list(center), open(BASE + f"receptor_{gene}_box.json", "w"))
    log(f"receptor {gene} ready: {'anchor ' + str(cfg['anchor']) if anchor_lines else 'centroid blind box'}, center={center.round(1)}")
    return out, center

def prep_ligand(name):
    out = BASE + f"lig_{name}.pdbqt"
    if os.path.exists(out):
        return out
    sdf = BASE + f"lig_{name}.sdf"
    try:
        fetch(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(name)}/record/SDF?record_type=3d", sdf)
        mols = list(pybel.readfile("sdf", sdf))
        if not mols:
            raise ValueError("empty sdf")
        mol = mols[0]
    except Exception as e:
        log(f"  ligand {name}: 3D SDF fail ({e}), try 2D + mmff94")
        fetch(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(name)}/record/SDF", sdf)
        mol = next(pybel.readfile("sdf", sdf))
        from openbabel import OBOp
        mol.addh()
        OBOp.FindType("gen3D").Do(mol.OB)
        mol.make3D()
    mol.addh()
    mol.write("pdbqt", out, overwrite=True)
    return out

results = {}
for gene, comp in PAIRS:
    key = f"{gene}__{comp}"
    outlog = BASE + f"out_{key}.pdbqt"
    if os.path.exists(outlog):
        cached = None
        for line in open(outlog):
            if "VINA RESULT" in line:
                cached = float(line.split()[3]); break
        if cached is not None:
            results[key] = cached
            log(f"{gene} x {comp}: {cached:.2f} kcal/mol (cached)")
            continue
    try:
        rec, center = prep_receptor(gene)
        lig = prep_ligand(comp)
        if os.path.exists(outlog) and key in results:
            pass
        v = Vina(sf_name="vina", verbosity=0)
        v.set_receptor(rec)
        v.set_ligand_from_file(lig)
        v.compute_vina_maps(center=[float(x) for x in center], box_size=[22.5, 22.5, 22.5])
        v.dock(exhaustiveness=8, n_poses=5)
        v.write_poses(outlog, n_poses=3, overwrite=True)
        energy = None
        for line in open(outlog):
            if "VINA RESULT" in line:
                energy = float(line.split()[3]); break
        results[key] = energy
        log(f"{gene} x {comp}: {energy:.2f} kcal/mol")
        json.dump(results, open(BASE + "results.json", "w"), indent=1)
    except Exception as e:
        results[key] = None
        log(f"{gene} x {comp}: FAIL {e}")
        json.dump(results, open(BASE + "results.json", "w"), indent=1)
log("ALL DONE")
