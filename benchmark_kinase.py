"""Compare the contact grid with exhaustive integer-distance calculations on 1ATP."""

import argparse
import json
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

from interface import contacts


def reference_atoms(lines, chain):
    atoms = []
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if line[:6] != "ATOM  " or line[21] != chain or line[16] not in (" ", "A"):
            continue
        if line[76:78].strip() in ("H", "D", "T"):
            continue
        # PDB xyz fields have three decimal places, in angstroms.
        xyz = [int(Decimal(line[start : start + 8]) * 1000) for start in (30, 38, 46)]
        residue = f"{line[17:20].strip()}:{line[22:27].strip()}"
        atoms.append((residue, *xyz))
    return atoms


def compare(path):
    raw = path.read_bytes()
    lines = raw.decode("ascii").splitlines()
    if lines[0][62:66] != "1ATP":
        raise ValueError("This benchmark expects PDB entry 1ATP")
    enzyme = reference_atoms(lines, "E")
    peptide = reference_atoms(lines, "I")
    if not enzyme or not peptide:
        raise ValueError("Benchmark coordinate chains are missing")
    rows = []
    for cutoff in (3, 4, 6, 8):
        limit = (1000 * cutoff) ** 2
        count = 0
        pairs = set()
        for a, x, y, z in enzyme:
            for b, u, v, w in peptide:
                if (x - u) ** 2 + (y - v) ** 2 + (z - w) ** 2 <= limit:
                    count += 1
                    pairs.add((a, b))
        result = contacts(path, "E", "I", cutoff)
        if (
            result["heavy_atom_contacts"] != count
            or set(result["residue_pairs"]) != pairs
        ):
            raise ValueError(f"Contact disagreement at {cutoff} angstrom")
        rows.append(
            {
                "cutoff_angstrom": cutoff,
                "atom_contacts": count,
                "residue_pairs": len(pairs),
            }
        )
    return {
        "entry": "1ATP",
        "chains": ["E", "I"],
        "sha256": sha256(raw).hexdigest(),
        "comparisons_per_cutoff": len(enzyme) * len(peptide),
        "results": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    print(json.dumps(compare(parser.parse_args().pdb), indent=2))
