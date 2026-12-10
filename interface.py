"""Count interchain heavy-atom contacts in a PDB-format coordinate file."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import product
import json
from math import dist, floor, isfinite
from pathlib import Path


def contacts(path, chain_a, chain_b, cutoff=6.0):
    if chain_a == chain_b or not isfinite(cutoff) or cutoff <= 0:
        raise ValueError("Choose distinct chains and a finite positive cutoff")
    raw = Path(path).read_bytes()
    atoms = {chain_a: [], chain_b: []}
    for line in raw.decode("ascii").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM  ") or line[21] not in atoms:
            continue
        element = line[76:78].strip()
        if not element:
            raise ValueError("Missing PDB element field")
        if element in {"H", "D", "T"} or line[16] not in " A":
            continue
        xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        atoms[line[21]].append((line[17:20].strip() + ":" + line[22:27].strip(), xyz))
    if not all(atoms.values()):
        raise ValueError("Both chains must contain polymer heavy atoms")
    def cell(xyz):
        return tuple(floor(x / cutoff) for x in xyz)
    grid = defaultdict(list)
    for residue, xyz in atoms[chain_b]:
        grid[cell(xyz)].append((residue, xyz))
    pairs = set()
    count = 0
    for residue, xyz in atoms[chain_a]:
        i, j, k = cell(xyz)
        for u, v, w in product((-1, 0, 1), repeat=3):
            for other, position in grid.get((i+u, j+v, k+w), ()):
                if dist(xyz, position) <= cutoff:
                    count += 1
                    pairs.add((residue, other))
    return dict(sha256=sha256(raw).hexdigest(), chains=[chain_a, chain_b],
                cutoff_angstrom=cutoff, heavy_atom_contacts=count,
                residue_pairs=sorted(pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("pdb", "chain_a", "chain_b"):
        parser.add_argument(argument)
    parser.add_argument("--cutoff", type=float, default=6.0)
    args = parser.parse_args()
    print(json.dumps(contacts(args.pdb, args.chain_a, args.chain_b, args.cutoff), indent=2))
