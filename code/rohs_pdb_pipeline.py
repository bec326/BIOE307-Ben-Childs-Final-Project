#!/usr/bin/env python3
"""Reproduce the Rohs et al. protein-DNA structural screen.

The default search is the current live RCSB archive restricted to X-ray
diffraction entries containing protein and DNA. Use --historical-2008 to apply
the original 2008-06-01 release cutoff. Each
RCSB biological assembly 1 is downloaded as mmCIF, then screened for:
  1. protein side-chain heavy atom to DNA-base heavy atom distance < 6.0 Å;
  2. at least 10 consecutive canonical Watson-Crick base pairs;
  3. a minor-groove side-chain contact using a transparent base-edge test.
  4. a Python-only phosphate-trace estimate of minor-groove width.
"""
from __future__ import annotations
import argparse, csv, json, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import gemmi
import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline

AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
DNA = {"DA":"A", "DG":"G", "DC":"C", "DT":"T", "A":"A", "G":"G", "C":"C", "T":"T"}
DNA_ATOMS = {"A":{"N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"}, "G":{"N9","C8","N7","C5","C6","O6","N1","C2","N2","N3","C4"}, "C":{"N1","C2","O2","N3","C4","N4","C5","C6"}, "T":{"N1","C2","O2","N3","C4","O4","C5","C6","C7"}}
MINOR_REF = {"A":{"N3"}, "G":{"N3","N2"}, "C":{"O2"}, "T":{"O2"}}
MAJOR_REF = {"A":{"N6","N7"}, "G":{"O6","N7"}, "C":{"N4"}, "T":{"O4","C7"}}
BACKBONE = {"N","CA","C","O","OXT"}

@dataclass
class AtomRec:
    xyz: tuple[float,float,float]; chain: str; subchain: str; resname: str; seq: str; atom: str; residue_key: tuple

@dataclass
class Nuc:
    chain_i: int; res_i: int; chain: str; subchain: str; name: str; base: str; seq: str; atoms: dict[str,AtomRec]; phosphate: tuple[float,float,float]|None

def get(url: str, binary=True, tries=4):
    for k in range(tries):
        try:
            with urlopen(Request(url, headers={"User-Agent":"rohs-pdb-pipeline/1.0"}), timeout=120) as r:
                return r.read()
        except (HTTPError, URLError, TimeoutError):
            if k == tries-1: raise
            time.sleep(2**k)

def rcsb_ids(cutoff: str|None):
    nodes = [
      {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.polymer_entity_count_protein","operator":"greater_or_equal","value":1}},
      {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.polymer_entity_count_DNA","operator":"greater_or_equal","value":1}},
      {"type":"terminal","service":"text","parameters":{"attribute":"exptl.method","operator":"exact_match","value":"X-RAY DIFFRACTION"}},
    ]
    if cutoff:
        nodes.append({"type":"terminal","service":"text","parameters":{"attribute":"rcsb_accession_info.initial_release_date","operator":"less_or_equal","value":cutoff}})
    q={"query":{"type":"group","logical_operator":"and","nodes":nodes},"return_type":"entry","request_options":{"return_all_hits":True,"results_content_type":["experimental"]}}
    req=Request("https://search.rcsb.org/rcsbsearch/v2/query", data=json.dumps(q).encode(), headers={"Content-Type":"application/json","User-Agent":"rohs-pdb-pipeline/1.0"})
    d=json.loads(urlopen(req,timeout=180).read())
    return sorted(x["identifier"].upper() for x in d.get("result_set",[])), q

def atom_map(res):
    out={}
    for a in res:
        n=a.name.strip()
        if not n or a.element.name in {"H","D"}: continue
        old=out.get(n)
        # Prefer blank/A altloc and then larger occupancy.
        score=(0 if a.altloc in ("\x00","","A") else 1, -float(a.occ))
        if old is None or score < old[0]: out[n]=(score,a)
    return {n:a for n,(score,a) in out.items()}

def pos(a): return (float(a.pos.x),float(a.pos.y),float(a.pos.z))

def seqstr(chain):
    vals=[]
    for r in chain:
        if r.name in AA: vals.append(gemmi.one_letter_code([r.name]))
    return "".join(vals)

def entity_sets(st):
    p,d=set(),set()
    for e in st.entities:
        subs=set(e.subchains)
        if e.polymer_type == gemmi.PolymerType.PeptideL: p |= subs
        if e.polymer_type == gemmi.PolymerType.Dna: d |= subs
    return p,d

def parse_structure(path):
    st=gemmi.read_structure(str(path)); st.setup_entities()
    psubs,dsubs=entity_sets(st); model=st[0]; proteins=[]; nucs=[]
    for ci,ch in enumerate(model):
        for ri,res in enumerate(ch):
            sub=res.subchain
            amap=atom_map(res)
            if sub in dsubs and res.name in DNA:
                base=DNA[res.name]; atoms={n:AtomRec(pos(a),ch.name,sub,res.name,str(res.seqid),n,(ci,ri)) for n,a in amap.items() if n in DNA_ATOMS[base]}
                phosphate=pos(amap["P"]) if "P" in amap else None
                if atoms: nucs.append(Nuc(ci,ri,ch.name,sub,res.name,base,str(res.seqid),atoms,phosphate))
            elif sub in psubs and res.name in AA:
                side={n:a for n,a in amap.items() if n not in BACKBONE}
                if side: proteins.append((ci,ri,ch.name,sub,res,side))
    return st, proteins, nucs

def dist(a,b): return float(np.linalg.norm(np.asarray(a)-np.asarray(b)))

def pair_score(a:Nuc,b:Nuc):
    if a.chain_i==b.chain_i or a.base not in "ATGC" or b.base not in "ATGC": return None
    if {a.base,b.base}=={"A","T"}:
        x,y=(a,b) if a.base=="A" else (b,a); pairs=[("N1","N3"),("N6","O4")]
    elif {a.base,b.base}=={"G","C"}:
        x,y=(a,b) if a.base=="G" else (b,a); pairs=[("N1","N3"),("N2","O2"),("O6","N4")]
    else: return None
    ds=[]
    for u,v in pairs:
        if u in x.atoms and v in y.atoms: ds.append(dist(x.atoms[u].xyz,y.atoms[v].xyz))
    if len(ds)<2 or max(ds)>4.2: return None
    return sum(ds)/len(ds)

def duplex_runs(nucs, min_bp):
    by={}
    for n in nucs: by.setdefault(n.chain_i,[]).append(n)
    out=[]
    for ca in sorted(by):
      for cb in sorted(by):
        if cb<=ca: continue
        cand=[]
        for a in by[ca]:
          for b in by[cb]:
            s=pair_score(a,b)
            if s is not None: cand.append((a.res_i,b.res_i,a,b,s))
        chosen=[]; used=set(); usedb=set()
        for row in sorted(cand,key=lambda z:z[4]):
            if row[0] not in used and row[1] not in usedb: chosen.append(row); used.add(row[0]); usedb.add(row[1])
        chosen.sort(); best=[]; cur=[]
        for row in chosen:
            if not cur or (row[0]==cur[-1][0]+1 and row[1]==cur[-1][1]-1): cur.append(row)
            else:
                if len(cur)>len(best): best=cur
                cur=[row]
        if len(cur)>len(best): best=cur
        if len(best)>=min_bp: out.append(best)
    return out

def records_for(nucs, refs):
    return [n.atoms[x] for n in nucs for x in refs.get(n.base,set()) if x in n.atoms]

def groove_widths(duplexes, backbone_radius=2.9):
    """Estimate Curves-style minor width from paired phosphate traces.

    For each paired base position, the cross-strand phosphate distance is
    reduced by two 2.9 Å backbone radii. Cubic splines are used when enough
    phosphate points are present; missing phosphates are reported as NaN.
    """
    widths={}
    for run in duplexes:
        valid=[row for row in run if row[2].phosphate is not None and row[3].phosphate is not None]
        if not valid: continue
        pa=np.asarray([row[2].phosphate for row in valid],float)
        pb=np.asarray([row[3].phosphate for row in valid],float)
        t=np.arange(len(valid),dtype=float)
        if len(valid)>=4:
            sa=[CubicSpline(t,pa[:,j]) for j in range(3)]
            sb=[CubicSpline(t,pb[:,j]) for j in range(3)]
            qa=np.column_stack([s(t) for s in sa]); qb=np.column_stack([s(t) for s in sb])
        else:
            qa,qb=pa,pb
        dense=np.linspace(0,len(valid)-1,max(200,20*len(valid)))
        if len(valid)>=4:
            qa_dense=np.column_stack([s(dense) for s in sa]); qb_dense=np.column_stack([s(dense) for s in sb])
        else:
            qa_dense,qb_dense=qa,qb; dense=t
        for i,(row,a_xyz,b_xyz) in enumerate(zip(valid,qa,qb)):
            # The nearest cross-strand spline separation corresponds to the
            # groove opening; restrict the search to a local base-pair window.
            lo=max(0.0,i-3.0); hi=min(float(len(valid)-1),i+3.0)
            mask=(dense>=lo)&(dense<=hi)
            d1=np.min(np.linalg.norm(qb_dense[mask]-a_xyz,axis=1))
            d2=np.min(np.linalg.norm(qa_dense[mask]-b_xyz,axis=1))
            width=max(0.0,float((d1+d2)/2.0-2*backbone_radius))
            widths[(row[2].chain_i,row[2].res_i)]=width
            widths[(row[3].chain_i,row[3].res_i)]=width
    return widths

def contacts(proteins,nucs,duplexes,cutoff,width_map):
    allr=[n.atoms[x] for n in nucs for x in DNA_ATOMS[n.base] if x in n.atoms]
    dr=[]; duplex_id={}
    for di,run in enumerate(duplexes):
        for _,_,a,b,_ in run:
            duplex_id[a.res_i,a.chain_i]=di; duplex_id[b.res_i,b.chain_i]=di
        dr += [n.atoms[x] for _,_,n,_,_ in run for x in MINOR_REF[n.base] if x in n.atoms]
        dr += [n.atoms[x] for _,_,_,n,_ in run for x in MINOR_REF[n.base] if x in n.atoms]
    # Rebuild correctly with both strands and preserve duplicate-free refs.
    minor=[]; major=[]
    for di,run in enumerate(duplexes):
        for _,_,a,b,_ in run:
            for n in (a,b):
                minor += [n.atoms[x] for x in MINOR_REF[n.base] if x in n.atoms]
                major += [n.atoms[x] for x in MAJOR_REF[n.base] if x in n.atoms]
    def nearest(tree, arr, atoms):
        best=(float("inf"),None,None)
        if not arr: return best
        xyz=np.asarray([x.xyz for x in arr]); q=tree
        for an,aa in atoms.items():
            xyz = pos(aa) if hasattr(aa, "pos") else aa.xyz
            d,i=q.query(xyz)
            if d<best[0]: best=(float(d),aa,arr[int(i)])
        return best
    ta=cKDTree(np.asarray([x.xyz for x in allr])) if allr else None
    tm=cKDTree(np.asarray([x.xyz for x in minor])) if minor else None
    tj=cKDTree(np.asarray([x.xyz for x in major])) if major else None
    out=[]
    for ci,ri,ch,sub,res,side in proteins:
        if ta is None: continue
        d,pa,da=nearest(ta,allr,side)
        if d>=cutoff: continue
        dm,pm,ma=nearest(tm,minor,side) if tm is not None else (float('inf'),None,None)
        dj,pj,mj=nearest(tj,major,side) if tj is not None else (float('inf'),None,None)
        groove="minor" if dm<cutoff and dm<dj else "major_or_ambiguous"
        # Use the nucleotide that supplied the closest minor-groove reference
        # atom, not necessarily the nucleotide that supplied the global
        # nearest-base contact.
        width_key = ma.residue_key if ma is not None else da.residue_key
        width=width_map.get(width_key)
        out.append({"protein_chain":ch,"protein_subchain":sub,"protein_residue":res.name,"protein_residue_number":str(res.seqid),"protein_atom":pa.name.strip(),"dna_chain":da.chain,"dna_subchain":da.subchain,"dna_residue":da.resname,"dna_residue_number":da.seq,"dna_atom":da.atom,"distance_angstrom":round(d,3),"minor_reference_distance":round(dm,3) if np.isfinite(dm) else "","minor_reference_chain":ma.chain if ma is not None else "","minor_reference_subchain":ma.subchain if ma is not None else "","minor_reference_residue":ma.resname if ma is not None else "","minor_reference_residue_number":ma.seq if ma is not None else "","minor_reference_atom":ma.atom if ma is not None else "","major_reference_distance":round(dj,3) if np.isfinite(dj) else "","groove":groove,"minor_groove_width":round(width,3) if width is not None else "","narrow_minor_groove":bool(width is not None and width<5.0)})
    return out

def process_assembly(pdb_id, assembly, cache, cutoff, min_bp):
    cache.mkdir(parents=True,exist_ok=True); cif=cache/f"{pdb_id}-assembly{assembly}.cif.gz"; result=cache/f"{pdb_id}-assembly{assembly}.json"
    try:
        if not cif.exists(): cif.write_bytes(get(f"https://files.rcsb.org/download/{pdb_id}-assembly{assembly}.cif.gz"))
        st, proteins, nucs=parse_structure(cif); dpx=duplex_runs(nucs,min_bp); widths=groove_widths(dpx); cs=contacts(proteins,nucs,dpx,cutoff,widths)
        any_contact=bool(cs); minor=[x for x in cs if x["groove"]=="minor"]
        status="kept" if any_contact and dpx and minor else ("excluded_no_sidechain_base_contact" if not any_contact else "excluded_no_helical_turn" if not dpx else "excluded_no_minor_groove_contact")
        out={"pdb_id":pdb_id,"assembly":str(assembly),"status":status,"contacts_under_6A":len(cs),"minor_contacts":len(minor),"narrow_minor_contacts":sum(bool(x.get("narrow_minor_groove")) for x in minor),"duplex_runs":[len(x) for x in dpx],"minor_groove_widths":[round(v,3) for v in widths.values()],"resolution":float(st.resolution) if st.resolution>0 else None,"contacts":cs}
        result.write_text(json.dumps(out))
        return out
    except Exception as e:
        out={"pdb_id":pdb_id,"assembly":str(assembly),"status":"error","error":f"{type(e).__name__}: {e}","contacts":[]}; result.write_text(json.dumps(out)); return out

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--output",required=True,type=Path); ap.add_argument("--ids",help="comma-separated PDB IDs"); ap.add_argument("--ids-file",type=Path); ap.add_argument("--limit",type=int); ap.add_argument("--workers",type=int,default=4); ap.add_argument("--cutoff",type=float,default=6.0); ap.add_argument("--min-base-pairs",type=int,default=10); ap.add_argument("--current-pdb",action="store_true",help="Explicitly use the current RCSB archive (the default)"); ap.add_argument("--historical-2008",action="store_true",help="Restrict entries to those released by 2008-06-01"); ap.add_argument("--force",action="store_true"); args=ap.parse_args()
    out=args.output; cache=out/"cache"; cache.mkdir(parents=True,exist_ok=True)
    if args.ids: ids=sorted(set(x.strip().upper() for x in args.ids.split(",") if x.strip())); query=None
    elif args.ids_file: ids=sorted(set(x.strip().upper() for x in args.ids_file.read_text().split() if x.strip())); query=None
    else: ids,query=rcsb_ids("2008-06-01" if args.historical_2008 else None)
    if args.limit: ids=ids[:args.limit]
    (out/"search_query.json").write_text(json.dumps({"ids":ids,"query":query},indent=2))
    jobs=[(p,"1") for p in ids]
    print(f"Found {len(jobs)} assemblies. Starting processing...", flush=True)
    with ThreadPoolExecutor(max_workers=max(1,args.workers)) as ex:
        future_jobs={ex.submit(process_assembly,p,a,cache,args.cutoff,args.min_base_pairs):(p,a) for p,a in jobs}
        results=[]
        kept=0
        total=len(future_jobs)
        for completed,future in enumerate(as_completed(future_jobs),1):
            pdb_id,assembly=future_jobs[future]
            result=future.result()
            results.append(result)
            kept += int(result.get("status")=="kept")
            print(f"[{completed}/{total}] {pdb_id} assembly {assembly}: {result.get('status','unknown')} (kept {kept})", flush=True)
    results.sort(key=lambda x:(x.get("pdb_id",""),x.get("assembly",""))); (out/"entries.json").write_text(json.dumps(results,indent=2))
    cols=["pdb_id","assembly","status","contacts_under_6A","minor_contacts","narrow_minor_contacts","duplex_runs","minor_groove_widths","resolution"]
    with (out/"entries.csv").open("w",newline="") as f: w=csv.DictWriter(f,fieldnames=cols); w.writeheader(); w.writerows({k:r.get(k,"") for k in cols} for r in results)
    ccols=["pdb_id","assembly","protein_chain","protein_subchain","protein_residue","protein_residue_number","protein_atom","dna_chain","dna_subchain","dna_residue","dna_residue_number","dna_atom","distance_angstrom","minor_reference_distance","minor_reference_chain","minor_reference_subchain","minor_reference_residue","minor_reference_residue_number","minor_reference_atom","major_reference_distance","groove","minor_groove_width","narrow_minor_groove"]
    with (out/"contacts.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=ccols); w.writeheader()
        for r in results:
            for c in r.get("contacts",[]): w.writerow({"pdb_id":r["pdb_id"],"assembly":r["assembly"],**{k:c.get(k,"") for k in ccols if k not in {"pdb_id","assembly"}}})
    print(f"Processed {len(results)} assemblies; kept {sum(r.get('status')=='kept' for r in results)}. Results: {out}")

if __name__=="__main__": main()
