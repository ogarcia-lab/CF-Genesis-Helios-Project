#!/usr/bin/env python3
"""
cif_to_pdb.py -- minimal mmCIF -> PDB converter for AF3 model output.

Why this exists: VMD's mmCIF reader mangles chain ids and residue numbering on AF3 output, and
neither gemmi nor biopython is installed in this env. AF3 CIFs are well-formed and contain a single
model, so a direct `atom_site` loop translation is enough and keeps the viz step dependency-free.

Columns are resolved BY NAME from the loop header (never by position) and `auth_*` is preferred over
`label_*`, so chain A stays the antigen and chain B the binder with AF3's own numbering intact --
which is what the epitope residue selections depend on.

Writes only ATOM records plus TER/END. Per-residue AF3 confidence rides in B_iso_or_equiv, so it is
carried through to the PDB B-factor column and can be colored on.

Usage
-----
    python3 cif_to_pdb.py <in.cif> <out.pdb>
"""

from __future__ import annotations

import sys
from pathlib import Path


def parse_atom_site(cif_text: str) -> tuple[list[str], list[list[str]]]:
    """Return (column_names, rows) for the _atom_site loop."""
    lines = cif_text.splitlines()
    cols: list[str] = []
    rows: list[list[str]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j, names = i + 1, []
            while j < len(lines) and lines[j].lstrip().startswith("_"):
                names.append(lines[j].strip())
                j += 1
            if names and names[0].startswith("_atom_site."):
                cols = [n.split(".", 1)[1] for n in names]
                while j < len(lines):
                    s = lines[j].strip()
                    if not s or s.startswith(("#", "loop_", "_", "data_")):
                        break
                    rows.append(s.split())
                    j += 1
                return cols, rows
            i = j
            continue
        i += 1
    return cols, rows


def main() -> None:
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    cols, rows = parse_atom_site(src.read_text())
    if not cols:
        sys.exit(f"{src}: no _atom_site loop found")

    def idx(*names: str) -> int:
        for n in names:
            if n in cols:
                return cols.index(n)
        sys.exit(f"{src}: none of {names} in _atom_site ({cols})")

    i_atom = idx("auth_atom_id", "label_atom_id")
    i_comp = idx("auth_comp_id", "label_comp_id")
    i_asym = idx("auth_asym_id", "label_asym_id")
    i_seq = idx("auth_seq_id", "label_seq_id")
    i_x, i_y, i_z = idx("Cartn_x"), idx("Cartn_y"), idx("Cartn_z")
    i_el = idx("type_symbol")
    i_b = cols.index("B_iso_or_equiv") if "B_iso_or_equiv" in cols else None
    i_occ = cols.index("occupancy") if "occupancy" in cols else None
    i_model = cols.index("pdbx_PDB_model_num") if "pdbx_PDB_model_num" in cols else None

    out, serial, last_chain, n_res = [], 0, None, set()
    for r in rows:
        if i_model is not None and r[i_model] != rows[0][i_model]:
            break                                   # first model only
        chain = r[i_asym][:1]
        if last_chain is not None and chain != last_chain:
            out.append(f"TER   {serial + 1:>5d}")
            serial += 1
        serial += 1
        name = r[i_atom].strip('"')
        # PDB atom-name column: 1-char elements start at col 14, longer names at 13
        nm = f" {name:<3s}" if len(name) < 4 and len(r[i_el]) == 1 else f"{name:<4s}"
        occ = float(r[i_occ]) if i_occ is not None and r[i_occ] not in ".?" else 1.0
        b = float(r[i_b]) if i_b is not None and r[i_b] not in ".?" else 0.0
        out.append(
            f"ATOM  {serial:>5d} {nm}{'':1s}{r[i_comp]:>3s} {chain}"
            f"{int(r[i_seq]):>4d}{'':1s}   "
            f"{float(r[i_x]):>8.3f}{float(r[i_y]):>8.3f}{float(r[i_z]):>8.3f}"
            f"{occ:>6.2f}{b:>6.2f}          {r[i_el]:>2s}"
        )
        last_chain = chain
        n_res.add((chain, r[i_seq]))

    out.append(f"TER   {serial + 1:>5d}")
    out.append("END")
    dst.write_text("\n".join(out) + "\n")

    chains: dict[str, int] = {}
    for c, _ in n_res:
        chains[c] = chains.get(c, 0) + 1
    print(f"{src.name} -> {dst.name}: {serial} atoms, chains "
          + ", ".join(f"{c}={n} res" for c, n in sorted(chains.items())))


if __name__ == "__main__":
    main()
