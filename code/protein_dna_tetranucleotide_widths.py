#!/usr/bin/env python3
"""Calculate tetranucleotide groove widths for cached protein-DNA assemblies."""
from __future__ import annotations
import argparse, csv
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from rohs_pdb_pipeline import parse_structure, duplex_runs
from free_dna_tetranucleotide_widths import tetranucleotide_widths

def write_csv(path, rows):
    fields=list(rows[0]) if rows else ["pdb_id"]
    with path.open("w", newline="", encoding="utf-8") as f:
        w=csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--results",required=True,type=Path,
                    help="Pipeline output containing contacts.csv and cache/")
    ap.add_argument("--output",required=True,type=Path)
    ap.add_argument("--window",type=int,default=4)
    args=ap.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    contacts=pd.read_csv(args.results/"contacts.csv",dtype=str)
    keys=sorted({(str(p).upper().replace("-",""),str(a))
                 for p,a in zip(contacts.pdb_id,contacts.assembly)})
    occurrences=[]; status=[]
    for i,(pdb,assembly) in enumerate(keys,1):
        path=args.results/"cache"/f"{pdb}-assembly{assembly}.cif.gz"
        try:
            st,proteins,nucs=parse_structure(path)
            runs=duplex_runs(nucs,10)
            vals=tetranucleotide_widths(runs,args.window)
            for r in vals:
                r.update({"pdb_id":pdb,"assembly":assembly,"dataset":"protein_DNA"})
            occurrences.extend(vals)
            status.append({"pdb_id":pdb,"assembly":assembly,"status":"kept",
                           "tetranucleotide_occurrences":len(vals)})
        except Exception as e:
            status.append({"pdb_id":pdb,"assembly":assembly,"status":"failed",
                           "error":f"{type(e).__name__}: {e}"})
        if i==1 or i%25==0 or i==len(keys):
            print(f"[{i}/{len(keys)}] {pdb} (windows: {len(occurrences)})",flush=True)
    write_csv(args.output/"protein_dna_tetranucleotide_occurrences.csv",occurrences)
    groups=defaultdict(list)
    for r in occurrences:
        groups[r["canonical_tetranucleotide"]].append(float(r["average_minor_groove_width"]))
    summary=[]
    for tet,values in sorted(groups.items(),key=lambda kv:np.mean(kv[1])):
        summary.append({"canonical_tetranucleotide":tet,
                        "mean_width":round(float(np.mean(values)),4),
                        "n_occurrences":len(values),
                        "min_width":round(float(min(values)),4),
                        "max_width":round(float(max(values)),4)})
    write_csv(args.output/"protein_dna_tetranucleotide_summary.csv",summary)
    write_csv(args.output/"protein_dna_structure_status.csv",status)
    print(f"Wrote {len(occurrences)} windows and {len(summary)} tetranucleotide classes",flush=True)

if __name__=="__main__": main()
