#!/usr/bin/env python3
"""Reduce Rohs-pipeline contacts by protein sequence redundancy.

Input is a completed pipeline output directory containing contacts.csv and
cache/*-assembly*.cif.gz. Protein chains are greedily clustered against
representatives at a configurable global alignment identity (default 40%) and
minimum coverage (default 80%). Outputs retain the raw rows with cluster IDs,
separate minor/major/narrow-minor tables, representative rows, and
cluster-balanced amino-acid statistics.
"""
from __future__ import annotations
import argparse, csv, gzip, re, time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import gemmi
from Bio.Align import PairwiseAligner

AA = set("ACDEFGHIKLMNPQRSTVWY")
AA_MAP = {"MSE":"M", "SEC":"C", "PYL":"K"}

def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

def residue_code(name):
    name = name.strip().upper()
    if len(name) == 1 and name in AA:
        return name
    if name in AA_MAP:
        return AA_MAP[name]
    # mmCIF residue names are normally three-letter codes (ALA, ARG, ...).
    # Gemmi provides the canonical three-letter-to-one-letter conversion.
    try:
        code = gemmi.one_letter_code([name])
        return code if code in AA else "X"
    except Exception:
        return "X"

def entity_subchains(st):
    out=set()
    for e in st.entities:
        if e.polymer_type == gemmi.PolymerType.PeptideL:
            out.update(e.subchains)
    return out

def compact_pdb_id(pdb_id):
    """RCSB occasionally returns identifiers such as 1-OCT; downloads use 1OCT."""
    return re.sub(r"[-_]", "", pdb_id.upper())

def normalize_pdb_id(value):
    """Undo Excel's scientific-notation conversion of IDs such as 2E42."""
    s=str(value).strip().upper()
    m=re.fullmatch(r"([0-9])\.0+E\+([0-9]{2})",s)
    if m: return f"{m.group(1)}E{m.group(2)}"
    return s

def cached_cif(results_dir, pdb_id, assembly):
    cache=results_dir/"cache"; cache.mkdir(parents=True,exist_ok=True)
    names=[pdb_id, compact_pdb_id(pdb_id)]
    for name in dict.fromkeys(names):
        path=cache/f"{name}-assembly{assembly}.cif.gz"
        if path.exists(): return path
    # Recover a missing cache item without rerunning the full screen.
    for name in dict.fromkeys(names):
        url=f"https://files.rcsb.org/download/{name}-assembly{assembly}.cif.gz"
        try:
            with urlopen(Request(url,headers={"User-Agent":"rohs-pdb-reducer/1.0"}),timeout=120) as response:
                data=response.read()
            path=cache/f"{name}-assembly{assembly}.cif.gz"; path.write_bytes(data); return path
        except (HTTPError,URLError,TimeoutError):
            continue
    raise FileNotFoundError(f"Missing cached structure and download failed for {pdb_id} (tried {', '.join(names)})")

def load_sequences(results_dir, keys, progress_every=25):
    """Return sequences and recoverable structure failures."""
    wanted=defaultdict(set)
    for pdb,assembly,chain,sub in keys: wanted[(pdb,assembly)].add((chain,sub))
    seqs={}; failures=[]; groups=list(wanted.items()); total=len(groups)
    for index,((pdb,assembly), wanted_chains) in enumerate(groups,1):
        error=""
        try:
            cif=cached_cif(results_dir,pdb,assembly)
            st=gemmi.read_structure(str(cif))
            # The pipeline calls setup_entities() before identifying peptide
            # subchains. Without it, st.entities is empty for many mmCIF
            # assemblies and every contacting chain is falsely reported as
            # missing a sequence.
            st.setup_entities()
            psubs=entity_subchains(st)
            for chain in st[0]:
                residues=defaultdict(list)
                for res in chain:
                    if res.subchain in psubs: residues[res.subchain].append(res)
                for sub in residues:
                    if (chain.name,sub) not in wanted_chains: continue
                    seq="".join(residue_code(r.name) for r in residues[sub]).replace("X", "")
                    if seq: seqs[(pdb,assembly,chain.name,sub)]=seq
        except Exception as exc:
            error=f"{type(exc).__name__}: {exc}"
            failures.append({"pdb_id":pdb,"assembly":assembly,"error":error})
        if error or index==1 or index%progress_every==0 or index==total:
            print(f"Loading structures [{index}/{total}] {pdb} assembly {assembly}: {len(seqs)} chains loaded" + (f" ({error})" if error else ""),flush=True)
    return seqs, failures

def identity_and_coverage(a, b, aligner):
    if not a or not b: return 0.0, 0.0
    aln=aligner.align(a,b)[0]
    matches=aligned=0
    for (a0,a1),(b0,b1) in zip(*aln.aligned):
        n=min(a1-a0,b1-b0); aligned += n
        matches += sum(x==y for x,y in zip(a[a0:a0+n],b[b0:b0+n]))
    if not aligned: return 0.0, 0.0
    # Require coverage of the longer sequence as well as the shorter one.
    # Using only aligned/shorter lets a 22-residue fragment cluster with a
    # 1900-residue protein whenever the fragment has 40% identity.
    return matches/aligned, aligned/max(len(a),len(b))

def kmer_index(seq, k=3):
    return {seq[i:i+k] for i in range(max(0,len(seq)-k+1))}

def cluster_sequences(seqs, threshold=0.40, coverage=0.80, k=3, min_shared=2, exhaustive=False, progress_every=100):
    """Greedy representative clustering; representatives are longest first."""
    aligner=PairwiseAligner(); aligner.mode="global"; aligner.match_score=1; aligner.mismatch_score=-1; aligner.open_gap_score=-2; aligner.extend_gap_score=-0.5
    order=sorted(seqs, key=lambda x:(-len(seqs[x]),x)); reps=[]; clusters={}; kmer_to_reps=defaultdict(set)
    total=len(order)
    for i,key in enumerate(order,1):
        seq=seqs[key]; km=kmer_index(seq,k)
        candidate_reps=set(reps) if exhaustive else {r for mer in km for r in kmer_to_reps[mer]}
        candidate_reps={r for r in candidate_reps if len(km & kmer_index(seqs[r],k))>=min_shared}
        assigned=None
        for rep in sorted(candidate_reps, key=lambda r:(-len(seqs[r]),r)):
            ident,cov=identity_and_coverage(seq,seqs[rep],aligner)
            if ident>=threshold and cov>=coverage: assigned=rep; break
        if assigned is None:
            assigned=key; reps.append(key)
        clusters[key]=assigned
        for mer in km: kmer_to_reps[mer].add(assigned)
        if i==1 or i%progress_every==0 or i==total:
            print(f"Clustering sequences [{i}/{total}] ({len(reps)} representatives)",flush=True)
    return clusters, reps

def key_from_row(r):
    return (normalize_pdb_id(r["pdb_id"]),r["assembly"],r["protein_chain"],r["protein_subchain"])

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results",required=True,type=Path,help="Completed pipeline output directory")
    ap.add_argument("--output",required=True,type=Path,help="Directory for reduced outputs")
    ap.add_argument("--identity",type=float,default=0.40)
    ap.add_argument("--coverage",type=float,default=0.80,help="Aligned residues / longer sequence (prevents fragment clustering)")
    ap.add_argument("--kmer-size",type=int,default=3)
    ap.add_argument("--min-shared-kmers",type=int,default=2)
    ap.add_argument("--exhaustive",action="store_true",help="Compare every chain to every representative")
    args=ap.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    contacts=read_csv(args.results/"contacts.csv")
    keys=sorted({key_from_row(r) for r in contacts})
    print(f"Loading sequences for {len(keys)} contacting protein chains...",flush=True)
    seqs, failures=load_sequences(args.results,keys)
    missing=[k for k in keys if k not in seqs]
    # Write one diagnostic row for every contacting chain whose sequence was
    # not recovered.  Older versions only wrote assembly-level load failures,
    # which made this report disappear even when many individual chains were
    # assigned singleton clusters.
    failure_by_assembly={(f["pdb_id"], f["assembly"]): f["error"] for f in failures}
    missing_rows=[]
    for pdb, assembly, chain, sub in missing:
        error=failure_by_assembly.get((pdb, assembly), "No peptide sequence recovered for this chain/subchain")
        missing_rows.append({"pdb_id":pdb, "assembly":assembly,
                             "protein_chain":chain, "protein_subchain":sub,
                             "reason":error})
    write_csv(args.output/"missing_sequences.csv", missing_rows,
              ["pdb_id", "assembly", "protein_chain", "protein_subchain", "reason"])
    if failures:
        print(f"Warning: {len(failures)} assemblies could not be loaded; their chains will remain unclustered.",flush=True)
    if missing:
        print(f"Warning: {len(missing)} contacting chains have no recovered sequence; treating them as singleton clusters.",flush=True)
    print(f"Clustering at {args.identity:.0%} identity...",flush=True)
    cluster, reps=cluster_sequences(seqs,args.identity,args.coverage,args.kmer_size,args.min_shared_kmers,args.exhaustive)
    # Preserve every contact even when its source assembly was unavailable.
    for i,key in enumerate(missing,1):
        cluster[key]=key; reps.append(key)
    rep_to_cluster={r:f"cluster_{i:05d}" for i,r in enumerate(reps,1)}
    rows=[]
    for r in contacts:
        key=key_from_row(r); r=dict(r); r["pdb_id"]=key[0]; r["cluster_id"]=rep_to_cluster[cluster[key]]; r["representative_chain"]=(cluster[key]==key); rows.append(r)
    fields=list(rows[0].keys()) if rows else ["cluster_id"]
    write_csv(args.output/"contacts_with_clusters.csv",rows,fields)
    minor=[r for r in rows if r.get("groove")=="minor"]
    major=[r for r in rows if r.get("groove")!="minor"]
    narrow=[r for r in minor if str(r.get("narrow_minor_groove","")).lower() in {"true","1","yes"} or (r.get("minor_groove_width","") and float(r["minor_groove_width"])<5.0)]
    write_csv(args.output/"contacts_minor.csv",minor,fields); write_csv(args.output/"contacts_major.csv",major,fields); write_csv(args.output/"contacts_narrow_minor.csv",narrow,fields)
    write_csv(args.output/"contacts_representatives.csv",[r for r in rows if r["representative_chain"]],fields)
    cluster_rows=[]
    for key,rep in cluster.items():
        cluster_rows.append({"cluster_id":rep_to_cluster[rep],"pdb_id":key[0],"assembly":key[1],"protein_chain":key[2],"protein_subchain":key[3],"sequence_length":len(seqs.get(key,"")),"sequence_missing":key not in seqs,"representative":key==rep})
    write_csv(args.output/"clusters.csv",cluster_rows,list(cluster_rows[0].keys()) if cluster_rows else ["cluster_id"])
    categories={"minor":minor,"major":major,"narrow_minor":narrow}; stats=[]
    for cat,catrows in categories.items():
        counts=defaultdict(Counter)
        for r in catrows: counts[r["cluster_id"]][r["protein_residue"]]+=1
        for aa in sorted(AA):
            vals=[counts[c][aa] for c in rep_to_cluster.values()]
            mean=sum(vals)/len(vals) if vals else 0.0
            stats.append({"category":cat,"amino_acid":aa,"mean_contacts_per_cluster":round(mean,6),"total_contacts":sum(vals),"clusters_with_contact":sum(v>0 for v in vals),"normalized_fraction":round(mean/(sum(sum(counts[c].values()) for c in rep_to_cluster.values()) or 1),6)})
    write_csv(args.output/"residue_statistics.csv",stats,list(stats[0].keys()) if stats else ["category"])
    print(f"Wrote {len(reps)} sequence clusters from {len(keys)} chains.",flush=True)
    print(f"Minor: {len(minor)}; major/ambiguous: {len(major)}; narrow minor: {len(narrow)}",flush=True)

if __name__=="__main__": main()
