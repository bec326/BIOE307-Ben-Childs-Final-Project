"""Recreate Figure 1 amino-acid frequencies from contacts_recalculated_v8.csv.

Classification order:
  1. Keep rows whose ``groove`` value is minor.
  2. Split those rows by ``narrow_minor_groove_recalculated``.
  3. Count the ``protein_residue`` identity in each group.

The script writes a count/frequency table and a grouped bar chart.

Example:
  python compile_figure1_from_recalculated.py contacts_recalculated_v8.csv \
      --output-dir figure1_output
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt


AMINO_ACIDS = [
    "ARG", "LYS", "GLN", "ASN", "PRO", "TYR", "LEU", "MET", "HIS", "GLY",
    "ASP", "VAL", "ALA", "CYS", "GLU", "PHE", "ILE", "SER", "THR", "TRP",
]


def is_true(value: str) -> bool:
    return value.strip().lower() in {"true", "t", "1", "yes", "y"}


def normalize_residue(value: str) -> str:
    value = value.strip().upper()
    aliases = {"R": "ARG", "K": "LYS"}
    return aliases.get(value, value)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("contacts_csv", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("figure1_output"))
    parser.add_argument("--groove-column", default="groove")
    parser.add_argument("--narrow-column", default="narrow_minor_groove_recalculated")
    parser.add_argument("--residue-column", default="protein_residue")
    parser.add_argument("--title", default="Amino-acid frequencies in minor grooves")
    args = parser.parse_args()

    minor_total = 0
    all_minor = Counter()
    narrow = Counter()
    not_narrow = Counter()
    skipped_residue = 0

    with args.contacts_csv.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        required = [args.groove_column, args.narrow_column, args.residue_column]
        missing = [name for name in required if name not in fields]
        if missing:
            raise ValueError(
                f"Missing required column(s): {', '.join(missing)}\n"
                f"Available columns: {', '.join(fields)}"
            )

        for row in reader:
            if row[args.groove_column].strip().lower() != "minor":
                continue
            minor_total += 1
            residue = normalize_residue(row[args.residue_column])
            if residue not in AMINO_ACIDS:
                skipped_residue += 1
                continue
            all_minor[residue] += 1
            target = narrow if is_true(row[args.narrow_column]) else not_narrow
            target[residue] += 1

    narrow_total = sum(narrow.values())
    not_narrow_total = sum(not_narrow.values())
    all_minor_total = sum(all_minor.values())
    if narrow_total == 0 or not_narrow_total == 0:
        print("Warning: one category has zero recognized amino-acid rows.")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    table_path = args.output_dir / "figure1_amino_acid_counts.csv"
    with table_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["protein_residue", "all_minor_count", "all_minor_frequency_percent",
                         "narrow_count", "narrow_frequency_percent",
                         "not_narrow_count", "not_narrow_frequency_percent"])
        for residue in AMINO_ACIDS:
            writer.writerow([
                residue,
                all_minor[residue],
                100.0 * all_minor[residue] / all_minor_total if all_minor_total else 0.0,
                narrow[residue],
                100.0 * narrow[residue] / narrow_total if narrow_total else 0.0,
                not_narrow[residue],
                100.0 * not_narrow[residue] / not_narrow_total if not_narrow_total else 0.0,
            ])

    x = list(range(len(AMINO_ACIDS)))
    width = 0.26
    all_minor_freq = [100.0 * all_minor[a] / all_minor_total if all_minor_total else 0.0 for a in AMINO_ACIDS]
    narrow_freq = [100.0 * narrow[a] / narrow_total if narrow_total else 0.0 for a in AMINO_ACIDS]
    not_narrow_freq = [100.0 * not_narrow[a] / not_narrow_total if not_narrow_total else 0.0 for a in AMINO_ACIDS]

    fig, ax = plt.subplots(figsize=(12, 5.5), dpi=180)
    ax.bar([i - width for i in x], all_minor_freq, width,
           label=f"All minor (n={all_minor_total})", color="#777777")
    ax.bar(x, not_narrow_freq, width,
           label=f"Not narrow (n={not_narrow_total})", color="#4c72b0")
    ax.bar([i + width for i in x], narrow_freq, width,
           label=f"Narrow (n={narrow_total})", color="#dd8452")
    ax.set_xticks(x)
    ax.set_xticklabels([a.title() for a in AMINO_ACIDS])
    ax.set_xlabel("Protein amino acid")
    ax.set_ylabel("Frequency of minor-groove contacts (%)")
    ax.set_title(args.title)
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    figure_path = args.output_dir / "figure1_amino_acid_frequencies.png"
    fig.savefig(figure_path, bbox_inches="tight")
    plt.close(fig)

    print(f"Minor-groove rows: {minor_total}")
    print(f"Recognized all-minor rows: {all_minor_total}")
    print(f"Narrow rows: {narrow_total}")
    print(f"Not-narrow rows: {not_narrow_total}")
    print(f"Skipped unrecognized residues: {skipped_residue}")
    print(f"Wrote {table_path}")
    print(f"Wrote {figure_path}")


if __name__ == "__main__":
    main()
