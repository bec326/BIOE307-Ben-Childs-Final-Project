#!/usr/bin/env python3
"""Run the reproducible Rohs et al. 2009 analyses with no command-line inputs.

Execution order:
  1. Search RCSB and regenerate the protein-DNA biological-assembly cache.
  2. Run 40% protein-sequence redundancy reduction.
  3. Recalculate protein-DNA groove widths.
  4. Generate Figure 1 from the recalculated contact table.
  5. Search RCSB and regenerate the free-DNA cache and tetranucleotide results.
  6. Generate protein-DNA tetranucleotide results.
  7. Generate Figure 2 plots and a deterministic Figure 3 structure plot.

The run requires internet access to the RCSB Search and download services and
may take substantial time for the complete dataset.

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
ROHS = OUTPUTS / "rohs_project"
FREE = OUTPUTS / "free_dna_widths"


def main() -> None:
    OUTPUTS.mkdir(exist_ok=True)
    for child in OUTPUTS.iterdir():
        if child.is_dir():
            shutil.rmtree(child)
        else:
            child.unlink()

    print("Running RCSB protein-DNA pipeline...", flush=True)
    subprocess.run([sys.executable, str(CODE / "rohs_pdb_pipeline.py"),
                    "--output", str(ROHS), "--workers", "4",
                    "--cutoff", "6.0", "--min-base-pairs", "10",
                    "--current-pdb"],
                   check=True, cwd=ROOT)

    reduced = OUTPUTS / "rohs_reduced_clean"
    print("Reducing protein-sequence redundancy at 40% identity...", flush=True)
    subprocess.run([sys.executable, str(CODE / "reduce_rohs_contacts.py"),
                    "--results", str(ROHS), "--output", str(reduced),
                    "--identity", "0.40", "--coverage", "0.80"],
                   check=True, cwd=ROOT)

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
                    "--output", str(free_output)],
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
                    str(recalculated), "--cache-dir", str(ROHS / "cache"),
                    "--random-contact", "--seed", "42", "-o",
                    str(OUTPUTS / "figure3_sequence_width.png")], check=True, cwd=ROOT)
    print("Project completed successfully.", flush=True)


if __name__ == "__main__":
    main()
