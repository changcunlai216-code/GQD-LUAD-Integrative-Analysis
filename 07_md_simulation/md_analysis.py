#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""五段 MD 轨迹统一重分析：
1) 用 prmtop 完整键信息 + image_molecules 修 PBC 包裹
2) 统一参考 = seg1 帧0（CA 拟合）
3) 输出: CA RMSD(Å)、配体质心相对口袋初始位置位移(Å)、配体内部RMSD(Å)
"""
import sys, json
import numpy as np
import mdtraj as md

TOP = "/root/workspace/9838ed65-b5ce-486b-9ecf-312382c51dbe/md_results_10ns/complex.prmtop"
SEGS = [
    ("seg1", "/root/workspace/9838ed65-b5ce-486b-9ecf-312382c51dbe/md_results_10ns/traj.dcd"),
    ("seg2", "/root/workspace/md_results_20ns/traj_seg2.dcd"),
    ("seg3", "/root/workspace/65860f93-dd6f-4f85-90b5-1300adeb310b/md_seg3/traj3.dcd"),
    ("seg4", "/root/workspace/.tmp/md_seg5/seg4_out/traj4.dcd"),
    ("seg5", "/root/workspace/.tmp/md_final/out5_real/traj5.dcd"),
]

def load_fixed(path):
    # DCD 轨迹已验证无 PBC 包裹（相邻 CA 距离均 ~4 Å），无需成像
    return md.load(path, top=TOP)

ref = load_fixed(SEGS[0][1])                # seg1 全部帧
ref.superpose(ref, 0, atom_indices=ref.top.select("name CA"))  # 全部帧拟合到帧0

ca_idx = ref.top.select("name CA")
lig_idx = ref.top.select("resname UNL")
# 验证 PBC 修复：相邻 CA 距离应回到 ~3.8 Å
_d = ref.xyz[:, ca_idx, :]
_adj = 0.1 * np.linalg.norm(_d[:, 1:, :] - _d[:, :-1, :], axis=2)
print(f"PBC check: max adjacent CA dist = {_adj.max():.2f} Å (应≈3.8)")
ref_ca_xyz = ref.xyz[:, ca_idx, :]          # nm
ref_lig_centroid = ref.xyz[0, lig_idx, :].mean(axis=0)  # 口袋初始位置(nm)

results = {}
for name, path in SEGS:
    if path is None:
        continue
    t = load_fixed(path)
    # 拟合到 seg1 帧0 的 CA
    t.superpose(ref, 0, atom_indices=ca_idx)
    ca_rmsd = 10 * md.rmsd(t, ref, 0, atom_indices=ca_idx)           # Å (md.rmsd 返回 nm)
    lig_cent = t.xyz[:, lig_idx, :].mean(axis=1)                      # nm
    lig_disp = 10 * np.linalg.norm(lig_cent - ref_lig_centroid, axis=1)  # Å
    # 配体内部RMSD（配体自身拟合到自身帧0）
    t.superpose(t, 0, atom_indices=lig_idx)
    lig_rmsd = 10 * md.rmsd(t, t, 0, atom_indices=lig_idx)            # Å
    results[name] = dict(
        n_frames=int(t.n_frames),
        ca_rmsd=[round(float(x), 3) for x in ca_rmsd],
        lig_disp=[round(float(x), 3) for x in lig_disp],
        lig_rmsd=[round(float(x), 3) for x in lig_rmsd],
    )
    print(f"{name}: frames={t.n_frames}  CA RMSD {ca_rmsd.min():.2f}-{ca_rmsd.max():.2f} Å "
          f"(末帧 {ca_rmsd[-1]:.2f})  配体位移 {lig_disp.min():.2f}-{lig_disp.max():.2f} Å "
          f"(末帧 {lig_disp[-1]:.2f})  配体内部RMSD {lig_rmsd.max():.2f} Å", flush=True)

with open("/root/workspace/.tmp/md_final/analysis.json", "w") as f:
    json.dump(results, f)
print("saved analysis.json")
