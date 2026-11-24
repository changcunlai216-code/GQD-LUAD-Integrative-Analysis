# -*- coding: utf-8 -*-
"""批量对接：11 靶点 × 9 主要成分（葛根芩连汤）"""
import os, json, re, time, traceback
import requests
from openbabel import pybel

WORK = os.path.dirname(os.path.abspath(__file__))
os.chdir(WORK)

WATER_IONS = {'HOH','SO4','EDO','ACT','GOL','PO4','NO3','CL','NA','MG','ZN','CA','K',
              'BME','DMS','NAD','NAP','NDP','HEM','MES','EPE','PEG','FMT','ACY','MPD'}

RECEPTORS = {
    'ADRB2':   ['2RH1'],
    'AKR1B10': ['4I5X', '1ZUA'],
    'ALOX5AP': ['2Q7M'],
    'CA2':     ['3HS4', '1A42', '12CA'],
    'CAT':     ['1QQW'],
    'CAV1':    ['7SC0'],
    'CDKN2A':  ['1BI7'],
    'MMP3':    ['1CAQ', '1SLN'],
    'NCF1':    ['1K4U'],
    'OLR1':    ['1YPQ', '1YPO'],
    'TOP2A':   ['5GWK'],
}
LIGANDS = ['quercetin','formononetin','kaempferol','wogonin','baicalein',
           'puerarin','berberine','coptisine','licochalcone a']

RESULT_FILE = 'results_batch.json'

def load_results():
    if os.path.exists(RESULT_FILE):
        return json.load(open(RESULT_FILE))
    return {}

def save_results(res):
    json.dump(res, open(RESULT_FILE,'w'), ensure_ascii=False, indent=1)

def download_pdb(pid):
    """带重试的 PDB 下载，成功后缓存到本地"""
    cache = f'{pid}.pdb'
    if os.path.exists(cache) and os.path.getsize(cache) > 1000:
        return open(cache).read()
    for attempt in range(10):
        try:
            r = requests.get(f'https://files.rcsb.org/download/{pid}.pdb', timeout=90)
            if r.status_code == 200 and len(r.text) > 1000:
                open(cache,'w').write(r.text)
                return r.text
        except Exception as e:
            print(f'  下载 {pid} 第{attempt+1}次失败: {str(e)[:80]}', flush=True)
        time.sleep(8)
    return None

def prep_receptor(gene, pdb_ids):
    """下载 PDB，取第一条链；有共晶配体则用其质心定盒，否则全链盲对接盒"""
    pdbqt_path = f'{gene}_receptor.pdbqt'
    meta = {}
    for pid in pdb_ids:
        for attempt in range(2):
          try:
            pdb_text = download_pdb(pid)
            if pdb_text is None:
                continue
            # 核磁结构只保留第一个模型
            if re.search(r'^MODEL', pdb_text, re.M):
                mobj = re.search(r'^(MODEL.*?ENDMDL)', pdb_text, re.M | re.S)
                if mobj:
                    pdb_text = mobj.group(1)
            # 第一条链
            chain = None
            atom_lines = []
            for l in pdb_text.splitlines():
                if l.startswith('ATOM'):
                    c = l[21].strip()
                    if chain is None:
                        chain = c
                    if c == chain:
                        atom_lines.append(l)
            if len(atom_lines) < 200:
                continue
            open(f'{gene}_protein.pdb','w').write('\n'.join(atom_lines)+'\n')
            # 共晶配体：按（残基名,链）分组，组内再取最大原子簇，避免跨链混平均
            het = {}
            for l in pdb_text.splitlines():
                if l.startswith('HETATM'):
                    res = l[17:20].strip()
                    if res in WATER_IONS:
                        continue
                    try:
                        x,y,z = float(l[30:38]), float(l[38:46]), float(l[46:54])
                    except ValueError:
                        continue
                    het.setdefault((res, l[21].strip()), []).append((x,y,z))

            def largest_cluster(coords, cutoff=10.0):
                idx = list(range(len(coords)))
                best = []
                while idx:
                    seed = [idx.pop(0)]
                    changed = True
                    while changed:
                        changed = False
                        for i in idx[:]:
                            if any(sum((coords[i][k]-coords[j][k])**2 for k in range(3)) < cutoff**2 for j in seed):
                                seed.append(i); idx.remove(i); changed = True
                    if len(seed) > len(best):
                        best = seed
                pts = [coords[i] for i in best]
                return len(best), [sum(p[k] for p in pts)/len(pts) for k in range(3)]

            groups = {}
            for (res, ch), coords in het.items():
                n, cen = largest_cluster(coords)
                groups[(res, ch)] = {'n': n, 'center': cen}

            box = None; lig_name = None
            xs=[float(l[30:38]) for l in atom_lines]; ys=[float(l[38:46]) for l in atom_lines]; zs=[float(l[46:54]) for l in atom_lines]
            if groups:
                # 蛋白包围盒（扩 6Å），配体簇中心必须落在其中
                lo=[min(xs)-6,min(ys)-6,min(zs)-6]; hi=[max(xs)+6,max(ys)+6,max(zs)+6]
                def inside(g):
                    c=g['center']
                    return all(lo[i]<=c[i]<=hi[i] for i in range(3))
                same = {k:g for k,g in groups.items() if k[1]==chain and inside(g)}
                pool = same or {k:g for k,g in groups.items() if inside(g)}
                if pool:
                    (lig_res, lig_ch), g = max(pool.items(), key=lambda kv: kv[1]['n'])
                    if g['n'] >= 5:
                        center = g['center']
                        box = [22.5,22.5,22.5]; lig_name = f'{lig_res}({pid})'
            if box is None:
                cx=(min(xs)+max(xs))/2; cy=(min(ys)+max(ys))/2; cz=(min(zs)+max(zs))/2
                box=[max(xs)-min(xs)+8, max(ys)-min(ys)+8, max(zs)-min(zs)+8]
                center=[cx,cy,cz]; lig_name='BLIND'
            prot = next(pybel.readfile('pdb', f'{gene}_protein.pdb'))
            prot.addh()
            prot.write('pdbqt', f'{gene}_tmp.pdbqt', overwrite=True)
            with open(f'{gene}_tmp.pdbqt') as fin, open(pdbqt_path,'w') as fout:
                for line in fin:
                    if line.startswith(('ATOM','HETATM')):
                        fout.write(line)
            meta = {'pdb': pid, 'chain': chain, 'cocrystal': lig_name,
                    'center': [round(c,2) for c in center], 'box': [round(b,1) for b in box],
                    'n_atoms': len(atom_lines)}
            print(f'  [{gene}] 受体 {pid} 链{chain} 口袋:{lig_name} 盒:{meta["box"]} 原子:{len(atom_lines)}', flush=True)
            return pdbqt_path, meta
          except Exception as e:
            print(f'  [{gene}] {pid} 失败: {e}', flush=True)
            time.sleep(5)
    raise RuntimeError(f'{gene} 所有候选结构均失败')

def prep_ligand(cname):
    safe = cname.replace(' ','_')
    pdbqt = f'{safe}.pdbqt'
    if os.path.exists(pdbqt):
        return pdbqt
    sdf = None
    for attempt in range(3):
        try:
            r = requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{cname}/record/SDF?record_type=3d', timeout=90)
            if r.status_code == 200 and 'V2000' in r.text:
                sdf = r.text; break
        except Exception:
            time.sleep(3)
    if sdf is None:
        r = requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{cname}/SDF', timeout=90)
        m = next(pybel.readstring('sdf', r.text))
        m.localopt(forcefield='mmff94', steps=2000)
        open(f'{safe}_2d.sdf','w').write(m.write('sdf'))
        m = next(pybel.readfile('sdf', f'{safe}_2d.sdf'))
    else:
        open(f'{safe}.sdf','w').write(sdf)
        m = next(pybel.readfile('sdf', f'{safe}.sdf'))
    m.addh()
    m.write('pdbqt', pdbqt, overwrite=True)
    return pdbqt

def main():
    from vina import Vina
    results = load_results()
    # 预备全部配体
    lig_pdbqt = {}
    for cname in LIGANDS:
        lig_pdbqt[cname] = prep_ligand(cname)
        print(f'配体就绪: {cname}', flush=True)
    for gene, pids in RECEPTORS.items():
        if all(f'{gene}|{c}' in results for c in LIGANDS):
            print(f'[{gene}] 已全部完成，跳过', flush=True)
            continue
        try:
            rec_path, meta = prep_receptor(gene, pids)
        except Exception as e:
            print(f'[{gene}] 受体准备失败: {e}', flush=True)
            for c in LIGANDS:
                results.setdefault(f'{gene}|{c}', {'error': f'receptor_fail: {e}'})
            save_results(results)
            continue
        for cname in LIGANDS:
            key = f'{gene}|{cname}'
            if key in results:
                continue
            try:
                t0 = time.time()
                v = Vina(sf_name='vina', verbosity=0)
                v.set_receptor(rec_path)
                v.set_ligand_from_file(lig_pdbqt[cname])
                v.compute_vina_maps(center=meta['center'], box_size=meta['box'])
                v.dock(exhaustiveness=8, n_poses=9)
                pose_text = v.poses()
                m = re.search(r'VINA RESULT:\s*(-?\d+\.\d+)', pose_text)
                best = float(m.group(1))
                pose_path = f'{gene}_{cname.replace(" ","_")}_best.pdbqt'
                if os.path.exists(pose_path):
                    os.remove(pose_path)
                v.write_pose(pose_path)
                results[key] = {'best': best, 'sec': round(time.time()-t0,1), **meta}
                print(f'  {gene} × {cname}: {best:.2f} kcal/mol ({results[key]["sec"]}s)', flush=True)
            except Exception as e:
                results[key] = {'error': str(e)[:200], **meta}
                print(f'  {gene} × {cname}: 失败 {e}', flush=True)
            save_results(results)
        save_results(results)
    print('ALL_DONE', flush=True)

if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        print('FATAL', flush=True)
