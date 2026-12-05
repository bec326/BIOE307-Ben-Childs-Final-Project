#!/usr/bin/env python3
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--occurrences",required=True,type=Path)
    ap.add_argument("--output",required=True,type=Path)
    args=ap.parse_args()
    df=pd.read_csv(args.occurrences)
    df["width"]=pd.to_numeric(df["average_minor_groove_width"],errors="coerce")
    df=df.dropna(subset=["width"])
    means=(df.groupby("canonical_tetranucleotide")["width"].mean().sort_values())
    order=list(means.index); x={tet:i for i,tet in enumerate(order)}
    rng=np.random.default_rng(7)
    fig,ax=plt.subplots(figsize=(max(12,len(order)*0.28),6))
    for tet in order:
        vals=df.loc[df.canonical_tetranucleotide.eq(tet),"width"].to_numpy()
        ax.scatter(rng.normal(x[tet],0.08,len(vals)),vals,s=7,
                   color="black",alpha=0.35,linewidths=0)
    ax.plot(range(len(order)),means.to_numpy(),color="firebrick",marker="o",
            markersize=3,linewidth=1.5,label="Mean width")
    ax.axhline(5,color="gray",linestyle="--",linewidth=1,
               label="5 Å narrow-groove cutoff")
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order,rotation=90)
    ax.set_xlabel("Canonical tetranucleotide")
    ax.set_ylabel("Average minor-groove width (Å)")
    ax.set_title("Tetranucleotide minor-groove widths in protein–DNA complexes")
    ax.legend(frameon=False)
    fig.tight_layout(); args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=300); print(f"Wrote {args.output}")

if __name__=="__main__": main()
