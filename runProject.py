#!/usr/bin/env python3
"""Run the reproducible Rohs et al. 2009 analyses with no command-line inputs.

Execution order:
  1. Recalculate protein-DNA groove widths using data/rohs_project/cache.
  2. Generate Figure 1 from the recalculated contact table.
  3. Generate free-DNA tetranucleotide results using data/free_dna_widths/cache.
  4. Generate protein-DNA tetranucleotide results using data/rohs_project/cache.
  5. Generate Figure 2 plots and a deterministic Figure 3 structure plot.

The RCSB search/download pipeline and 40% sequence-redundancy reduction are
included in code/ for optional regeneration, but are intentionally not run
here because the required biological-assembly caches are supplied separately.

The output directory is deliberately cleared before each run so deleting
outputs and rerunning this file regenerates the same deliverables.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
CODE = ROOT / "code"
OUTPUTS = ROOT / "outputs"
ROHS = DATA / "rohs_project"
ROHS_CACHE = ROHS / "cache"
FREE = DATA / "free_dna_widths"
FREE_CACHE = FREE / "cache"


def main() -> None:
    required = [ROHS / "contacts.csv", ROHS_CACHE, FREE_CACHE]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError("Required supplied data are missing:\n  " + "\n  ".join(missing))

    OUTPUTS.mkdir(exist_ok=True)
    for child in OUTPUTS.iterdir():
        if child.is_dir():
            shutil.rmtree(child)
        else:
            child.unlink()

    recalculated = OUTPUTS / "contacts_recalculated_v8.csv"
    print("Recalculating protein-DNA groove widths...", flush=True)
    subprocess.run([sys.executable, str(CODE / "recalculate_groove_widths.py"),
                    "--results", str(ROHS), "--output", str(recalculated)],
                   check=True, cwd=ROOT)

    print("Generating Figure 1...", flush=True)
    subprocess.run([sys.executable, str(CODE / "compile_figure1_from_recalculated.py"),
                    str(recalculated), "--output-dir", str(OUTPUTS / "figure1")],
                   check=True, cwd=ROOT)

    print("Generating free-DNA tetranucleotide results...", flush=True)
    free_output = OUTPUTS / "free_dna_widths"
    subprocess.run([sys.executable, str(CODE / "free_dna_tetranucleotide_widths.py"),
                    "--output", str(free_output), "--cache", str(FREE_CACHE)],
                   check=True, cwd=CODE)

    print("Generating protein-DNA tetranucleotide results...", flush=True)
    protein_output = OUTPUTS / "protein_dna_widths"
    subprocess.run([sys.executable, str(CODE / "protein_dna_tetranucleotide_widths.py"),
                    "--results", str(ROHS), "--output", str(protein_output)],
                   check=True, cwd=CODE)

    print("Generating Figure 2 plots...", flush=True)
    subprocess.run([sys.executable, str(CODE / "plot_tetranucleotide_widths.py"),
                    "--occurrences", str(free_output / "free_dna_tetranucleotide_occurrences.csv"),
                    "--output", str(OUTPUTS / "figure2_free_dna.png")], check=True, cwd=ROOT)
    subprocess.run([sys.executable, str(CODE / "plot_protein_dna_tetranucleotide_widths.py"),
                    "--occurrences", str(protein_output / "protein_dna_tetranucleotide_occurrences.csv"),
                    "--output", str(OUTPUTS / "figure2_protein_dna.png")], check=True, cwd=ROOT)

    print("Generating Figure 3 plot...", flush=True)
    subprocess.run([sys.executable, str(CODE / "plot_sequence_minor_groove.py"),
                    str(recalculated), "--cache-dir", str(ROHS_CACHE),
                    "--random-contact", "--seed", "42", "-o",
                    str(OUTPUTS / "figure3_sequence_width.png")], check=True, cwd=ROOT)
    print("Project completed successfully.", flush=True)


if __name__ == "__main__":
    main()
