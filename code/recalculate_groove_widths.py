#!/usr/bin/env python3
"""Recalculate minor-groove widths for an existing Rohs contacts.csv.

This uses the cached biological-assembly mmCIF files and a direct local
phosphate-trace estimate.  For each DNA base, it finds the shortest observed
cross-strand phosphate distance within a small paired-base window and subtracts
5.8 A, the two phosphate van-der-Waals radii used by Rohs et al.
"""
from __future__ import annotations
import argparse, csv, gzip, json
from pathlib import Path
from collections import defaultdict
import numpy as np
import gemmi
from scipy.interpolate import CubicSpline
from rohs_pdb_pipeline import parse_structure, duplex_runs

DNA = {"DA":"A", "DG":"G", "DC":"C", "DT":"T", "A":"A", "G":"G", "C":"C", "T":"T"}
DNA_ATOMS = {"A":{"N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"},
             "G":{"N9","C8","N7","C5","C6","O6","N1","C2","N2","N3","C4"},
             "C":{"N1","C2","O2","N3","C4","N4","C5","C6"},
             "T":{"N1","C2","O2","N3","C4","O4","C5","C6","C7"}}
MINOR_REF = {"A":{"N3"}, "G":{"N3","N2"}, "C":{"O2"}, "T":{"O2"}}

def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

def norm_num(value):
    s=str(value or "").strip()
    if s.endswith(".0"): s=s[:-2]
    return s

def cache_path(results, pdb, assembly):
    cache=results/"cache"; assembly=norm_num(assembly)
    names=[pdb, pdb.replace("-", "")]
    for name in dict.fromkeys(names):
        p=cache/f"{name}-assembly{assembly}.cif.gz"
        if p.exists(): return p
    target=f"{pdb.replace('-', '').upper()}-assembly{assembly}"
    for p in cache.glob(f"*-assembly{assembly}.cif.gz"):
        if p.name[:-7].replace("-", "").upper()==target:
            return p
    return None

def pos(atom):
    return np.array([float(atom.pos.x), float(atom.pos.y), float(atom.pos.z)])

def atom_map(res):
    out = {}
    for a in res:
        name = a.name.strip()
        if name and name not in out:
            out[name] = a
    return out

def parse_dna(path):
    st = gemmi.read_structure(str(path)); st.setup_entities()
    dna_subchains = set()
    for e in st.entities:
        if e.polymer_type == gemmi.PolymerType.Dna:
            dna_subchains.update(e.subchains)
    nucs = []
    for ci, chain in enumerate(st[0]):
        for ri, res in enumerate(chain):
            name = res.name.strip().upper()
            if res.subchain not in dna_subchains or name not in DNA:
                continue
            amap = atom_map(res)
            if "P" not in amap:
                continue
            nucs.append({"ci":ci, "ri":ri, "chain":chain.name,
                         "subchain":res.subchain, "resnum":norm_num(res.seqid),
                         "base":DNA[name], "p":pos(amap["P"])})
    return nucs

def pair_score(a, b):
    if a["ci"] == b["ci"]: return None
    if {a["base"], b["base"]} not in ({"A","T"}, {"G","C"}): return None
    d = float(np.linalg.norm(a["p"] - b["p"]))
    return d

def width_map(nucs, window=2):
    """Return (chain, subchain, residue number) -> estimated width in A."""
    by_chain = defaultdict(list)
    for n in nucs: by_chain[n["ci"]].append(n)
    for values in by_chain.values(): values.sort(key=lambda n:n["ri"])
    out = {}
    # Pair each DNA chain with every other DNA chain using nearest compatible
    # Watson-Crick phosphate pairs, then retain consecutive paired runs.
    for ci, left in by_chain.items():
        for cj, right in by_chain.items():
            if cj <= ci: continue
            pairs=[]
            for a in left:
                for b in right:
                    if pair_score(a,b) is not None:
                        pairs.append((a,b))
            pairs.sort(key=lambda ab:(ab[0]["ri"], ab[1]["ri"]))
            used_a=set(); used_b=set(); chosen=[]
            for a,b in sorted(pairs, key=lambda ab:pair_score(*ab)):
                if a["ri"] not in used_a and b["ri"] not in used_b:
                    chosen.append((a,b)); used_a.add(a["ri"]); used_b.add(b["ri"])
            chosen.sort(key=lambda ab:ab[0]["ri"])
            runs=[]; current=[]
            for row in chosen:
                if (not current or
                    (row[0]["ri"] == current[-1][0]["ri"] + 1 and
                     row[1]["ri"] == current[-1][1]["ri"] - 1)):
                    current.append(row)
                else:
                    if len(current) >= 10: runs.append(current)
                    current=[row]
            if len(current) >= 10: runs.append(current)
            for run in runs:
                for i,(a,b) in enumerate(run):
                    candidates=[]
                    for j in range(max(0,i-window), min(len(run),i+window+1)):
                        aa,bb=run[j]
                        candidates.append(float(np.linalg.norm(a["p"]-bb["p"])))
                        candidates.append(float(np.linalg.norm(b["p"]-aa["p"])))
                    if candidates:
                        width=max(0.0, min(candidates)-5.8)
                        out[(a["chain"],a["subchain"],a["resnum"])] = width
                        out[(b["chain"],b["subchain"],b["resnum"])] = width
    return out

def width_map_from_runs(runs, window=2):
    """Use duplex pairing plus a spline-based shortest cross-strand distance."""
    out={}
    for run in runs:
        valid=[row for row in run if row[2].phosphate is not None and row[3].phosphate is not None]
        if not valid: continue
        pa=np.asarray([row[2].phosphate for row in valid],float)
        pb=np.asarray([row[3].phosphate for row in valid],float)
        t=np.arange(len(valid),dtype=float)
        dense=np.linspace(0,len(valid)-1,max(200,20*len(valid)))
        if len(valid)>=4:
            sa=[CubicSpline(t,pa[:,j]) for j in range(3)]
            sb=[CubicSpline(t,pb[:,j]) for j in range(3)]
            qa=np.column_stack([s(dense) for s in sa])
            qb=np.column_stack([s(dense) for s in sb])
        else:
            qa,qb=pa,pb; dense=t
        for i,row in enumerate(valid):
            lo=max(0.0,i-window); hi=min(float(len(valid)-1),i+window)
            mask=(dense>=lo)&(dense<=hi)
            a_xyz=pa[i]; b_xyz=pb[i]
            d1=float(np.min(np.linalg.norm(qb[mask]-a_xyz,axis=1)))
            d2=float(np.min(np.linalg.norm(qa[mask]-b_xyz,axis=1)))
            width=max(0.0,min(d1,d2)-5.8)
            a,b=row[2],row[3]
            out[(a.chain,a.subchain,a.seq)]=width
            out[(b.chain,b.subchain,b.seq)]=width
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--results", required=True, type=Path,
                    help="Original pipeline output containing contacts.csv and cache/")
    ap.add_argument("--output", required=True, type=Path,
                    help="Output recalculated contacts CSV")
    ap.add_argument("--window", type=int, default=4,
                    help="Neighboring paired bases used for local minimum (default: 4)")
    args=ap.parse_args()
    rows=read_csv(args.results/"contacts.csv")
    groups=defaultdict(list)
    for r in rows: groups[(r["pdb_id"].upper().replace("-",""),r["assembly"])].append(r)
    total=len(groups); done=0; widths_all={}
    for (pdb,assembly), group in groups.items():
        path=cache_path(args.results,pdb,assembly)
        try:
            if path is None: raise FileNotFoundError(f"No cached assembly for {pdb} assembly {assembly}")
            st, proteins, nucs=parse_structure(path)
            widths_all[(pdb,assembly)]=width_map_from_runs(duplex_runs(nucs,10),args.window)
        except Exception as e:
            widths_all[(pdb,assembly)]={}
            print(f"[{done+1}/{total}] {pdb} failed: {e}",flush=True)
        done += 1
        if done==1 or done%25==0 or done==total:
            print(f"Recalculating widths [{done}/{total}]",flush=True)
    out=[]
    for r in rows:
        r=dict(r); pdb=r["pdb_id"].upper().replace("-","")
        key=(pdb,r["assembly"])
        # Older contacts files may not contain the explicit minor-reference
        # fields; fall back to the DNA atom's nucleotide fields.
        ref=(r.get("minor_reference_chain") or r.get("dna_chain") or "",
             r.get("minor_reference_subchain") or r.get("dna_subchain") or "",
             norm_num(r.get("minor_reference_residue_number") or r.get("dna_residue_number") or ""))
        ref=(ref[0],ref[1],norm_num(ref[2]))
        width=widths_all.get(key,{}).get(ref)
        r["minor_groove_width_recalculated"]="" if width is None else round(width,3)
        r["narrow_minor_groove_recalculated"]=bool(width is not None and width<5.0)
        out.append(r)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fields=list(out[0].keys()) if out else []
    write_csv(args.output,out,fields)
    minor=[r for r in out if r.get("groove")=="minor"]
    widths=[float(r["minor_groove_width_recalculated"]) for r in minor if r["minor_groove_width_recalculated"]]
    if widths:
        q=np.percentile(widths,[0,25,50,75,100])
        print(f"Width min/25%/median/75%/max: {q.tolist()}",flush=True)
    print(f"Minor contacts: {len(minor)}; widths recovered: {len(widths)}; narrow: {sum(x<5 for x in widths)}",flush=True)
    print(f"Wrote {args.output}",flush=True)

if __name__=="__main__": main()
