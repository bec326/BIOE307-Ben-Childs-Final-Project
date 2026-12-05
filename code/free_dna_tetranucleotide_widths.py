#!/usr/bin/env python3
"""Find free-DNA X-ray structures and compile tetranucleotide widths."""
from __future__ import annotations
import argparse, csv, json, time
from collections import defaultdict
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
import gemmi
from scipy.interpolate import CubicSpline
from rohs_pdb_pipeline import parse_structure, duplex_runs

def post_json(url, payload):
    req=Request(url, data=json.dumps(payload).encode(), headers={
        "Content-Type":"application/json", "User-Agent":"rohs-free-dna-widths/1.0"})
    return json.loads(urlopen(req, timeout=180).read())

def search_free_dna(cutoff=None):
    nodes=[
        {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.polymer_entity_count_DNA","operator":"greater_or_equal","value":1}},
        {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.polymer_entity_count_protein","operator":"equals","value":0}},
        {"type":"terminal","service":"text","parameters":{"attribute":"exptl.method","operator":"exact_match","value":"X-RAY DIFFRACTION"}},
    ]
    if cutoff:
        nodes.append({"type":"terminal","service":"text","parameters":{"attribute":"rcsb_accession_info.initial_release_date","operator":"less_or_equal","value":cutoff}})
    payload={"query":{"type":"group","logical_operator":"and","nodes":nodes},
             "return_type":"entry","request_options":{"return_all_hits":True,"results_content_type":["experimental"]}}
    data=post_json("https://search.rcsb.org/rcsbsearch/v2/query",payload)
    return sorted(x["identifier"].upper() for x in data.get("result_set",[])), payload

def download_assembly(pdb, cache):
    cache.mkdir(parents=True,exist_ok=True)
    path=cache/f"{pdb}-assembly1.cif.gz"
    if not path.exists():
        url=f"https://files.rcsb.org/download/{pdb}-assembly1.cif.gz"
        with urlopen(Request(url,headers={"User-Agent":"rohs-free-dna-widths/1.0"}),timeout=180) as r:
            path.write_bytes(r.read())
    return path

def tetranucleotide_widths(runs, window=4):
    """Return canonical tetranucleotide windows and mean local width."""
    rows=[]
    comp=str.maketrans("ATGC","TACG")
    for di,run in enumerate(runs):
        valid=[r for r in run if r[2].phosphate is not None and r[3].phosphate is not None]
        if len(valid)<4: continue
        pa=np.asarray([r[2].phosphate for r in valid],float); pb=np.asarray([r[3].phosphate for r in valid],float)
        t=np.arange(len(valid),dtype=float); dense=np.linspace(0,len(valid)-1,max(200,20*len(valid)))
        if len(valid)>=4:
            sa=[CubicSpline(t,pa[:,j]) for j in range(3)]; sb=[CubicSpline(t,pb[:,j]) for j in range(3)]
            qa=np.column_stack([s(dense) for s in sa]); qb=np.column_stack([s(dense) for s in sb])
        else: qa,qb=pa,pb; dense=t
        widths=[]
        for i in range(len(valid)):
            lo=max(0.0,i-window); hi=min(float(len(valid)-1),i+window); mask=(dense>=lo)&(dense<=hi)
            d1=np.min(np.linalg.norm(qb[mask]-pa[i],axis=1)); d2=np.min(np.linalg.norm(qa[mask]-pb[i],axis=1))
            widths.append(max(0.0,float(min(d1,d2)-5.8)))
        seq="".join(r[2].base for r in valid)
        for i in range(len(valid)-3):
            tet=seq[i:i+4]; rc=tet.translate(comp)[::-1]; canonical=min(tet,rc)
            rows.append({"duplex_index":di,"start_index":i,"tetranucleotide":tet,
                         "canonical_tetranucleotide":canonical,
                         "average_minor_groove_width":round(float(np.mean(widths[i:i+4])),4)})
    return rows

def write_csv(path, rows):
    fields=list(rows[0]) if rows else ["pdb_id"]
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",required=True,type=Path)
    ap.add_argument("--cutoff",default="2008-06-01",help="RCSB release cutoff; use --current for no cutoff")
    ap.add_argument("--current",action="store_true",help="Do not apply a release-date cutoff")
    ap.add_argument("--limit",type=int,default=None)
    ap.add_argument("--window",type=int,default=4)
    args=ap.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    ids,query=search_free_dna(None if args.current else args.cutoff)
    if args.limit: ids=ids[:args.limit]
    (args.output/"rcsb_free_dna_query.json").write_text(json.dumps(query,indent=2),encoding="utf-8")
    print(f"Found {len(ids)} free-DNA X-ray entries",flush=True)
    occurrences=[]; status=[]
    for i,pdb in enumerate(ids,1):
        try:
            cif=download_assembly(pdb,args.output/"cache")
            st,proteins,nucs=parse_structure(cif); runs=duplex_runs(nucs,10)
            vals=tetranucleotide_widths(runs,args.window)
            for r in vals: r.update({"pdb_id":pdb,"assembly":"1","dataset":"free_DNA"})
            occurrences.extend(vals); status.append({"pdb_id":pdb,"status":"kept","tetranucleotide_occurrences":len(vals)})
        except Exception as e:
            status.append({"pdb_id":pdb,"status":"failed","error":f"{type(e).__name__}: {e}"})
        if i==1 or i%25==0 or i==len(ids): print(f"[{i}/{len(ids)}] {pdb} (tetranucleotide windows: {len(occurrences)})",flush=True)
    write_csv(args.output/"free_dna_tetranucleotide_occurrences.csv",occurrences)
    summary=[]
    groups=defaultdict(list)
    for r in occurrences: groups[r["canonical_tetranucleotide"]].append(float(r["average_minor_groove_width"]))
    for tet,values in sorted(groups.items(),key=lambda kv:np.mean(kv[1])):
        summary.append({"canonical_tetranucleotide":tet,"mean_width":round(float(np.mean(values)),4),"n_occurrences":len(values),"min_width":round(float(min(values)),4),"max_width":round(float(max(values)),4)})
    write_csv(args.output/"free_dna_tetranucleotide_summary.csv",summary)
    write_csv(args.output/"free_dna_structure_status.csv",status)
    print(f"Wrote {len(occurrences)} tetranucleotide windows and {len(summary)} unique reverse-complement classes",flush=True)

if __name__=="__main__": main()
