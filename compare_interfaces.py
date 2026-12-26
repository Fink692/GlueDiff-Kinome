"""Compare residue contacts in two coordinate revisions with shared author numbering."""

import argparse
import json

from interface import contacts


def compare(before, after, chain_a, chain_b, cutoff):
    first = contacts(before, chain_a, chain_b, cutoff)
    second = contacts(after, chain_a, chain_b, cutoff)
    old = set(first["residue_pairs"])
    new = set(second["residue_pairs"])
    return {
        "chains": [chain_a, chain_b],
        "cutoff_angstrom": cutoff,
        "before_sha256": first["sha256"],
        "after_sha256": second["sha256"],
        "before_heavy_atom_contacts": first["heavy_atom_contacts"],
        "after_heavy_atom_contacts": second["heavy_atom_contacts"],
        "retained_residue_pair_count": len(old & new),
        "lost_residue_pairs": sorted(old - new),
        "gained_residue_pairs": sorted(new - old),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "chain_a", "chain_b"):
        parser.add_argument(name)
    parser.add_argument("--cutoff", type=float, default=6.0)
    args = parser.parse_args()
    print(json.dumps(compare(**vars(args)), indent=2))
