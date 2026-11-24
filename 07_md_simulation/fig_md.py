#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""50ns MD 出版级验证图：双面板
A: CA RMSD（全蛋白 vs 核心区，统一参考 seg1 帧0）
B: 配体质心位移 + 配体-蛋白最小重原子距离
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

font_manager.fontManager.addfont("/usr/share/fonts/noto-cjk-sc/NotoSansCJKsc-Regular.otf")
plt.rcParams.update({
    "font.family": "Noto Sans CJK SC", "axes.unicode_minus": False,
    "font.size": 9, "axes.linewidth": 0.8,
    "xtick.direction": "in", "ytick.direction": "in",
})
ORANGE, BLUE, GRAY = "#d95f02", "#1b6ca8", "#c9c9c9"

# ---- 数据：逐帧时间轴（每段100帧×100ps，段间连续） ----
def time_axis(n_seg):
    t = np.arange(1, n_seg * 100 + 1) * 0.1  # ns
    return t

def series(segs, key):
    return np.concatenate([np.array(results[s][key]) for s in segs])

results = json.load(open("/root/workspace/.tmp/md_final/analysis.json"))
segs = [k for k in ["seg1", "seg2", "seg3", "seg4", "seg5"] if k in results]
t = time_axis(len(segs))

ca_full = series(segs, "ca_rmsd")
lig_disp = series(segs, "lig_disp")
lig_rmsd = series(segs, "lig_rmsd")

# 核心区 RMSD（扣除 RMSF>8Å 的 26 个柔性残基）逐帧重算
import mdtraj as md
TOP = "/root/workspace/9838ed65-b5ce-486b-9ecf-312382c51dbe/md_results_10ns/complex.prmtop"
ref = md.load("/root/workspace/9838ed65-b5ce-486b-9ecf-312382c51dbe/md_results_10ns/traj.dcd", top=TOP)
ca = ref.top.select("name CA")
ref.superpose(ref, 0, atom_indices=ca)
paths = {
    "seg1": "/root/workspace/9838ed65-b5ce-486b-9ecf-312382c51dbe/md_results_10ns/traj.dcd",
    "seg2": "/root/workspace/md_results_20ns/traj_seg2.dcd",
    "seg3": "/root/workspace/65860f93-dd6f-4f85-90b5-1300adeb310b/md_seg3/traj3.dcd",
    "seg4": "/root/workspace/.tmp/md_seg5/seg4_out/traj4.dcd",
    "seg5": "/root/workspace/.tmp/md_final/out5_real/traj5.dcd",
}
big = md.join([md.load(paths[s], top=TOP) for s in segs])
big.superpose(ref, 0, atom_indices=ca)
rmsf = 10 * md.rmsf(big, big, 0, atom_indices=ca)
resids = np.array([ref.top.atom(i).residue.resSeq for i in ca])
core_idx = ca[rmsf <= 8]
ca_core = np.concatenate([10 * md.rmsd(big[i*100:(i+1)*100], ref, 0, atom_indices=core_idx)
                          for i in range(len(segs))])
# 配体-蛋白最小重原子距离
lig = ref.top.select("resname UNL"); prot = ref.top.select("protein")
lig_xyz = big.xyz[:, lig, :]; prot_xyz = big.xyz[:, prot, :]
min_dist = np.array([10 * np.sqrt(((lig_xyz[f][:, None, :] - prot_xyz[f][None, :, :]) ** 2).sum(-1)).min()
                     for f in range(big.n_frames)])

# ---- 画图 ----
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8), dpi=300)
for ax in axes:
    ax.spines[["top", "right"]].set_visible(False)
    # 段边界
    for i in range(1, len(segs)):
        ax.axvline(i * 10, color=GRAY, lw=0.6, ls=":", zorder=0)

ax = axes[0]
ax.plot(t, ca_full, color=ORANGE, lw=0.9, label="全蛋白 CA（333 残基）")
ax.plot(t, ca_core, color=BLUE, lw=0.9, label="核心区 CA（307 残基）")
ax.set_xlabel("时间 (ns)"); ax.set_ylabel("RMSD (Å)")
ax.set_title("(a) 蛋白骨架稳定性", fontsize=10, loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower right")

ax = axes[1]
ax.plot(t, lig_disp, color=ORANGE, lw=0.9, label="配体质心位移（相对口袋初始位置）")
ax.plot(t, min_dist, color=BLUE, lw=0.9, label="配体–蛋白最小重原子距离")
ax.set_xlabel("时间 (ns)"); ax.set_ylabel("距离 (Å)")
ax.set_title("(b) 配体口袋结合稳定性", fontsize=10, loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper left")

fig.tight_layout()
fig.savefig("/root/workspace/.tmp/md_final/fig_md_50ns.png", dpi=300, bbox_inches="tight")
print("saved fig_md_50ns.png")
print(f"core RMSD: {ca_core.min():.2f}-{ca_core.max():.2f} Å | min_dist: {min_dist.min():.2f}-{min_dist.max():.2f} Å")
