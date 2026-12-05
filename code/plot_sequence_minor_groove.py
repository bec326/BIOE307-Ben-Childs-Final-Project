"""Plot nucleotide sequence against minor-groove width.

Input CSV must contain one row per base position and a width column. The
default columns are:

    base_index,nucleotide,minor_groove_width
    1,A,5.8
    2,T,6.1

If ``nucleotide`` is absent, provide ``--pdb`` and the script will extract the
DNA sequence from the first model/selected chain using Gemmi. The PDB does not
itself contain a precomputed groove width; widths must be supplied in the CSV.

Examples:
  python plot_sequence_minor_groove.py widths.csv -o groove_width.png
  python plot_sequence_minor_groove.py --search-dir . --pdb-id 1KX5 \
      --pdb 1KX5-assembly1.cif -o 1kx5_groove_width.png
  python plot_sequence_minor_groove.py widths.csv --pdb 1kx5.cif \
      --chain A -o 1kx5_groove_width.png
"""
from __future__ import annotations

import argparse
import csv
import math
import random
import re
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt


DNA_NAMES = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "U",
    "DA": "A", "DC": "C", "DG": "G", "DT": "T", "DU": "U",
}


def find_existing_width_file(search_dir: Path) -> Path:
    preferred = [
        "contacts_recalculated_v8.csv",
        "contacts_recalculated_v6.csv",
        "contacts_recalculated.csv",
    ]
    for name in preferred:
        matches = list(search_dir.rglob(name))
        if matches:
            return matches[0]
    matches = sorted(search_dir.rglob("contacts_recalculated*.csv"),
                     key=lambda p: p.stat().st_mtime, reverse=True)
    if matches:
        return matches[0]
    raise FileNotFoundError(
        f"No contacts_recalculated*.csv file found below {search_dir}. "
        "Pass the CSV path explicitly."
    )


def choose_random_pdb(path: Path, seed: int | None = None, cache_dir: Path | None = None,
                      exclude: set[str] | None = None) -> str:
    """Choose a PDB ID from rows in a contacts/widths CSV."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        pdb_col = next((c for c in ["pdb_id", "pdb", "entry_id"] if c in fields), None)
        if not pdb_col:
            raise ValueError(f"No PDB-ID column found in {path}. Available: {', '.join(fields)}")
        width_col = next((c for c in [
            "minor_groove_width_recalculated", "minor_groove_width", "groove_width", "width"
        ] if c in fields), None)
        if not width_col:
            raise ValueError(f"No recognized groove-width column found. Available: {', '.join(fields)}")
        ids = set()
        for row in reader:
            raw_id = row.get(pdb_col, "").strip()
            raw_width = row.get(width_col, "").strip()
            try:
                float(raw_width)
            except (TypeError, ValueError):
                continue
            if raw_id:
                ids.add(raw_id.upper())
        ids = sorted(ids)
    if not ids:
        raise ValueError(f"No PDB IDs found in {path}.")
    if cache_dir:
        cached_ids = set()
        for candidate in cache_dir.rglob("*.cif*"):
            name = candidate.name.upper()
            for pdb_id in ids:
                if name.startswith(pdb_id.upper() + "-") or name.startswith(pdb_id.upper() + "."):
                    cached_ids.add(pdb_id)
        ids = sorted(set(ids) & cached_ids)
        if not ids:
            raise FileNotFoundError(
                f"None of the {len(cached_ids)} eligible contact IDs has a cached mmCIF below {cache_dir}."
            )
    if exclude:
        ids = [pdb_id for pdb_id in ids if pdb_id not in exclude]
        if not ids:
            raise ValueError("Not enough eligible structures remain for the requested number of plots.")
    rng = random.Random(seed)
    return rng.choice(ids)


def find_cached_structure(cache_dir: Path, pdb_id: str) -> Path:
    wanted = pdb_id.upper()
    matches = sorted(
        p for p in cache_dir.rglob("*.cif*")
        if p.name.upper().startswith(wanted + "-") or p.name.upper().startswith(wanted + ".")
    )
    if not matches:
        raise FileNotFoundError(f"Could not find a cached structure for {pdb_id} below {cache_dir}")
    return matches[0]


def choose_column(fieldnames, requested, candidates, label):
    if requested != "auto":
        if requested not in fieldnames:
            raise ValueError(f"Column '{requested}' not found. Available: {', '.join(fieldnames)}")
        return requested
    for candidate in candidates:
        if candidate in fieldnames:
            return candidate
    raise ValueError(f"Could not detect a {label} column. Available: {', '.join(fieldnames)}")


def read_csv(path: Path, width_col: str, base_col: str, nucleotide_col: str,
             protein_col: str, pdb_id: str | None):
    rows = []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        width_col = choose_column(fieldnames, width_col, [
            "minor_groove_width_recalculated", "minor_groove_width", "groove_width", "width"
        ], "width")
        if base_col == "none":
            base_col = None
        elif base_col == "auto":
            base_col = next((c for c in [
                "base_index", "dna_base_index", "base_pair_index", "dna_residue_number", "position"
            ] if c in fieldnames), None)
        else:
            base_col = choose_column(fieldnames, base_col, [], "base-index")
        if nucleotide_col != "none" and nucleotide_col != "auto":
            if nucleotide_col not in fieldnames:
                raise ValueError(f"Column '{nucleotide_col}' not found. Available: {', '.join(fieldnames)}")
        elif nucleotide_col == "auto":
            nucleotide_col = next((c for c in ["nucleotide", "base", "dna_base"] if c in fieldnames), None)
        if protein_col == "auto":
            protein_col = next((c for c in [
                "protein_residue", "amino_acid", "protein_aa", "protein_resname", "residue_name"
            ] if c in fieldnames), None)
        elif protein_col == "none":
            protein_col = None
        elif protein_col not in fieldnames:
            raise ValueError(f"Column '{protein_col}' not found. Available: {', '.join(fieldnames)}")
        pdb_col = next((c for c in ["pdb_id", "pdb", "entry_id"] if c in fieldnames), None)
        for n, row in enumerate(reader, start=1):
            if pdb_id and pdb_col and row.get(pdb_col, "").strip().upper() != pdb_id.upper():
                continue
            raw_width = row.get(width_col, "").strip()
            if not raw_width or raw_width.lower() in {"na", "nan", "none"}:
                continue
            try:
                width = float(raw_width)
            except ValueError:
                raise ValueError(f"Invalid width on CSV row {n}: {raw_width!r}")
            raw_index = row.get(base_col, "").strip() if base_col else ""
            index = int(raw_index) if raw_index else n
            nucleotide = row.get(nucleotide_col, "").strip().upper() if nucleotide_col else ""
            protein = row.get(protein_col, "").strip().upper() if protein_col else ""
            rows.append((index, nucleotide, width, protein))
    if not rows:
        raise ValueError("No numeric groove widths were found in the CSV.")
    return rows


def pdb_sequence(path: Path, chain_id: str | None):
    try:
        import gemmi
    except ImportError as exc:
        raise SystemExit("Install Gemmi first: python -m pip install gemmi") from exc

    structure = gemmi.read_structure(str(path))
    model = structure[0]
    chains = [model[chain_id]] if chain_id else list(model)
    sequence = []
    for chain in chains:
        seen = set()
        for residue in chain:
            key = (residue.seqid.num, residue.seqid.icode)
            if key in seen:
                continue
            base = DNA_NAMES.get(residue.name.upper())
            if base:
                sequence.append(base)
                seen.add(key)
    if not sequence:
        raise ValueError(f"No DNA residues found in {path} (chain={chain_id!r}).")
    return sequence


def aggregate_positions(rows):
    """Combine repeated base positions by their mean width."""
    grouped = {}
    for index, nucleotide, width, protein in rows:
        grouped.setdefault(index, {"nucleotide": nucleotide, "widths": [], "proteins": set()})
        if nucleotide and not grouped[index]["nucleotide"]:
            grouped[index]["nucleotide"] = nucleotide
        grouped[index]["widths"].append(width)
        if protein in {"ARG", "LYS"}:
            grouped[index]["proteins"].add(protein)
    result = []
    for index in sorted(grouped):
        item = grouped[index]
        result.append((index, item["nucleotide"],
                       sum(item["widths"]) / len(item["widths"]),
                       ", ".join(sorted(item["proteins"]))))
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("widths_csv", type=Path, nargs="?", help="Width CSV; omit to search for recalculated contacts")
    parser.add_argument("-o", "--output", type=Path, default=Path("minor_groove_width.png"))
    parser.add_argument("--pdb", type=Path, help="Optional PDB/mmCIF used to supply nucleotide labels")
    parser.add_argument("--chain", help="PDB chain to plot when --pdb is supplied")
    parser.add_argument("--search-dir", type=Path, default=Path("."), help="Folder to search when widths_csv is omitted")
    parser.add_argument("--pdb-id", help="Filter an existing contacts CSV to one PDB entry")
    parser.add_argument("--random-contact", action="store_true", help="Randomly select a PDB ID represented in the contacts CSV")
    parser.add_argument("--number", type=int, default=1, help="Number of random structures to plot")
    parser.add_argument("--cache-dir", type=Path, help="Cache folder used with --random-contact")
    parser.add_argument("--seed", type=int, help="Optional random seed for reproducibility")
    parser.add_argument("--width-column", default="auto")
    parser.add_argument("--base-column", default="auto")
    parser.add_argument("--nucleotide-column", default="auto")
    parser.add_argument("--protein-column", default="auto", help="Amino-acid column; use none to disable annotations")
    parser.add_argument("--title", default="Minor-groove width along DNA")
    parser.add_argument("--ymin", type=float, default=None)
    parser.add_argument("--ymax", type=float, default=None)
    args = parser.parse_args()

    widths_csv = args.widths_csv or find_existing_width_file(args.search_dir)
    if args.number < 1:
        raise SystemExit("--number must be at least 1")
    if args.number > 1 and not args.random_contact:
        raise SystemExit("--number > 1 requires --random-contact")
    if args.random_contact and args.number > 1:
        if not args.cache_dir:
            raise SystemExit("--number > 1 requires --cache-dir")
        selected = set()
        for i in range(args.number):
            seed = (args.seed + i) if args.seed is not None else None
            pdb_id = choose_random_pdb(widths_csv, seed, args.cache_dir, selected)
            selected.add(pdb_id)
            structure = find_cached_structure(args.cache_dir, pdb_id)
            if args.output.suffix:
                output = args.output.with_name(f"{args.output.stem}_{pdb_id}{args.output.suffix}")
            else:
                output = args.output / f"minor_groove_width_{pdb_id}.png"
            command = [sys.executable, str(Path(__file__).resolve()), str(widths_csv),
                       "--pdb-id", pdb_id, "--pdb", str(structure), "-o", str(output),
                       "--width-column", args.width_column,
                       "--base-column", args.base_column,
                       "--nucleotide-column", args.nucleotide_column,
                       "--protein-column", args.protein_column,
                       "--title", args.title]
            if args.chain:
                command += ["--chain", args.chain]
            if args.ymin is not None:
                command += ["--ymin", str(args.ymin)]
            if args.ymax is not None:
                command += ["--ymax", str(args.ymax)]
            print(f"Generating {i + 1}/{args.number}: {pdb_id} -> {output}")
            subprocess.run(command, check=True)
        print(f"Generated {args.number} plots: {', '.join(sorted(selected))}")
        return
    if args.random_contact:
        args.pdb_id = choose_random_pdb(widths_csv, args.seed, args.cache_dir)
        print(f"Randomly selected PDB: {args.pdb_id}")
        if not args.pdb:
            if not args.cache_dir:
                raise SystemExit("--random-contact requires --cache-dir or an explicit --pdb path")
            args.pdb = find_cached_structure(args.cache_dir, args.pdb_id)
        print(f"Using structure: {args.pdb}")
    print(f"Reading widths from {widths_csv}")
    rows = read_csv(widths_csv, args.width_column, args.base_column, args.nucleotide_column,
                    args.protein_column, args.pdb_id)
    original_count = len(rows)
    rows = aggregate_positions(rows)
    if len(rows) != original_count:
        print(f"Combined {original_count - len(rows)} duplicate contact rows by mean width")
    rows.sort(key=lambda x: x[0])
    indices = [r[0] for r in rows]
    labels = [r[1] for r in rows]
    widths = [r[2] for r in rows]
    proteins = [r[3] for r in rows]

    pdb_label = args.pdb_id
    if not pdb_label and args.pdb:
        match = re.search(r"([0-9A-Za-z]{4})[-.]assembly", args.pdb.name, re.IGNORECASE)
        pdb_label = match.group(1).upper() if match else args.pdb.stem[:4].upper()

    if args.pdb and not any(labels):
        sequence = pdb_sequence(args.pdb, args.chain)
        if max(indices) > len(sequence):
            unique_indices = sorted(set(indices))
            if len(unique_indices) > len(sequence):
                raise ValueError(
                    f"The CSV contains {len(unique_indices)} unique positions, "
                    f"but the selected PDB contains only {len(sequence)} DNA bases."
                )
            ordinal = {old: new for new, old in enumerate(unique_indices, start=1)}
            indices = [ordinal[i] for i in indices]
        labels = [sequence[i - 1] for i in indices]
    elif not any(labels):
        labels = ["?"] * len(rows)

    # Use ordinal positions for plotting so every nucleotide is equally spaced,
    # regardless of the original PDB residue numbering.
    plot_positions = list(range(1, len(rows) + 1))

    fig, ax = plt.subplots(figsize=(10, 4.8), dpi=150)
    ax.plot(plot_positions, widths, color="#d62728", marker="o", markersize=4.5,
            linewidth=1.5, markeredgecolor="white", markeredgewidth=0.5)
    if any(proteins):
        finite_for_labels = [w for w in widths if not math.isnan(w)]
        y_span = (max(finite_for_labels) - min(finite_for_labels)
                  if len(finite_for_labels) > 1 else 1.0)
        offset = max(0.15, 0.05 * y_span)
        for x, y, protein in zip(plot_positions, widths, proteins):
            if protein:
                ax.annotate(protein, (x, y), xytext=(0, 7),
                            textcoords="offset points", ha="center", va="bottom",
                            fontsize=7, rotation=45, color="#222222")
    ax.set_xlabel("Nucleotide")
    ax.set_ylabel("Minor groove width (Å)", color="#3155a4")
    ax.tick_params(axis="y", labelcolor="#3155a4")
    title = args.title if not pdb_label else f"{args.title} — {pdb_label}"
    ax.set_title(title)
    ax.set_xticks(plot_positions)
    ax.set_xticklabels(labels)
    # Reserve headroom for amino-acid annotations so they stay inside the axes.
    finite_widths = [w for w in widths if not math.isnan(w)]
    if not finite_widths:
        raise ValueError("No numeric widths mapped to the selected PDB DNA sequence.")
    width_span = max(finite_widths) - min(finite_widths) if len(finite_widths) > 1 else 1.0
    margin = max(0.25, 0.12 * width_span)
    lower = args.ymin if args.ymin is not None else min(finite_widths) - 0.05 * width_span
    requested_upper = args.ymax if args.ymax is not None else float("-inf")
    upper = max(requested_upper, max(finite_widths) + margin)
    ax.set_ylim(lower, upper)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    fig.savefig(args.output, bbox_inches="tight")
    plt.close(fig)
    print(f"Plotted {len(labels)} nucleotide positions; {len(finite_widths)} have groove widths")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
