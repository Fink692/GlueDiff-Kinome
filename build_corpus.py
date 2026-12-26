"""Index observed ligand graphs and assign whole Murcko scaffolds to splits."""

import argparse
import json
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import torch
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


def chemical_identity(record):
    elements = record["ligand_element"].tolist()
    charges = record["ligand_charge"].tolist()
    bonds = record["ligand_bonds"]
    if len(charges) != len(elements) or bonds.shape != (len(elements), len(elements)):
        raise ValueError("Ligand dimensions disagree")
    if not torch.equal(bonds, bonds.T) or bonds.diag().any():
        raise ValueError("Invalid bond matrix")
    graph = Chem.RWMol()
    for number, charge in zip(elements, charges):
        atom = Chem.Atom(number)
        atom.SetFormalCharge(charge)
        graph.AddAtom(atom)
    orders = {
        1: Chem.BondType.SINGLE,
        1.5: Chem.BondType.AROMATIC,
        2: Chem.BondType.DOUBLE,
        3: Chem.BondType.TRIPLE,
    }
    for a, b in torch.triu(bonds, diagonal=1).nonzero().tolist():
        graph.AddBond(a, b, orders[bonds[a, b].item()])
    mol = graph.GetMol()
    Chem.SanitizeMol(mol)
    return (
        Chem.MolToSmiles(mol, isomericSmiles=False),
        MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "<acyclic>",
    )


def index_shards(paths):
    rows = []
    seen = set()
    for path in sorted(paths):
        raw = path.read_bytes()
        digest = sha256(raw).hexdigest()
        for index, record in enumerate(
            torch.load(BytesIO(raw), weights_only=True, map_location="cpu")
        ):
            identity = (
                record["entry"],
                record["component"],
                *record["ligand_instance"],
            )
            if identity in seen:
                raise ValueError(f"Repeated ligand instance {identity}")
            seen.add(identity)
            smiles, scaffold = chemical_identity(record)
            bucket = int(sha256(scaffold.encode()).hexdigest(), 16) % 100
            rows.append(
                {
                    "entry": record["entry"],
                    "component": record["component"],
                    "ligand_instance": record["ligand_instance"],
                    "shard": path.as_posix(),
                    "index": index,
                    "shard_sha256": digest,
                    "coordinate_sha256": record["input_sha256"],
                    "connectivity_smiles": smiles,
                    "scaffold": scaffold,
                    "split": "train"
                    if bucket < 80
                    else "val"
                    if bucket < 90
                    else "test",
                }
            )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shards", type=Path, nargs="+")
    print(json.dumps(index_shards(parser.parse_args().shards), indent=2))
