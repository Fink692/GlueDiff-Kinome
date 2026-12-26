"""Replay a saved interface report against local coordinates."""

import argparse
import json
from pathlib import Path

from interface import contacts


def verify(report, coordinate_file):
    chains = report["chains"]
    cutoff = report["cutoff_angstrom"]
    if (
        not isinstance(chains, list)
        or len(chains) != 2
        or any(not isinstance(chain, str) or not chain for chain in chains)
    ):
        raise ValueError("Expected two nonempty chain IDs")
    if type(cutoff) not in (int, float):
        raise ValueError("Expected numeric cutoff_angstrom")
    actual = contacts(coordinate_file, *chains, cutoff)
    actual["residue_pairs"] = [list(pair) for pair in actual["residue_pairs"]]
    fields = [key for key in actual if key not in report or report[key] != actual[key]]
    if (
        type(report.get("heavy_atom_contacts")) is not int
        and "heavy_atom_contacts" not in fields
    ):
        fields.append("heavy_atom_contacts")
    return {"verified": not fields, "mismatched_fields": fields}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("pdb", type=Path)
    args = parser.parse_args()
    try:
        result = verify(
            json.loads(args.report.read_text(encoding="utf-8-sig")), args.pdb
        )
    except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as exc:
        parser.exit(2, f"Cannot replay report: {exc}\n")
    print(json.dumps(result))
    raise SystemExit(0 if result["verified"] else 1)
