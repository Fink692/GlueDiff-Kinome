"""Observed nucleotide geometry benchmark for bovine F1-ATPase, RCSB entry 2JDI."""
from pathlib import Path
from hashlib import sha256

import gemmi
import torch
from rdkit import Chem
from scipy.spatial import cKDTree


def extract_reference(cif, dictionary):
    raw = Path(cif).read_bytes()
    block = gemmi.cif.read_string(raw).sole_block()
    if block.find_value("_entry.id") != "2JDI":
        raise ValueError("Expected the bovine F1-ATPase reference entry")
    resolution = float(block.find_value("_refine.ls_d_res_high"))
    if not 0 < resolution <= 2.5:
        raise ValueError("Resolution outside benchmark limits")
    model = gemmi.make_structure_from_block(block)[0]
    ccd = gemmi.cif.read_file(str(dictionary)).sole_block()
    if ccd.find_value("_chem_comp.id") != "ANP":
        raise ValueError("Expected the ANP chemical component dictionary")
    weight = float(ccd.find_value("_chem_comp.formula_weight"))
    if not 150 <= weight <= 800:
        raise ValueError("Component outside benchmark mass range")
    polymer = {}
    ligands = []
    for chain in model:
        for res in chain:
            atoms = [a for a in res if not a.element.is_hydrogen and a.occ > 0
                     and a.altloc in ("A", "\0")]
            if res.entity_type == gemmi.EntityType.Polymer:
                polymer.setdefault((chain.name, res.entity_id), []).extend(atoms)
            elif res.name == "ANP":
                ligands.append((chain.name, str(res.seqid), atoms))
    bonds = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
             "TRIP": Chem.BondType.TRIPLE}
    for chain, residue, atoms in ligands:
        positions = {a.name: list(a.pos) for a in atoms}
        mol = Chem.RWMol()
        ids = {}
        for name, element, charge in ccd.find("_chem_comp_atom.", ["atom_id","type_symbol","charge"]):
            if element == "H":
                continue
            atom = Chem.Atom(element.capitalize())
            atom.SetFormalCharge(int(charge))
            ids[gemmi.cif.as_string(name)] = mol.AddAtom(atom)
        if positions.keys() != ids.keys() or len(positions) != len(atoms):
            continue
        for a, b, order in ccd.find("_chem_comp_bond.", ["atom_id_1","atom_id_2","value_order"]):
            a, b = gemmi.cif.as_string(a), gemmi.cif.as_string(b)
            if a in ids and b in ids:
                mol.AddBond(ids[a], ids[b], bonds[order])
        mol = mol.GetMol()
        Chem.SanitizeMol(mol)
        xyz = torch.tensor([positions[name] for name in ids])
        tree = cKDTree([positions[name] for name in ids])
        contacts = []
        for (protein, entity), protein_atoms in polymer.items():
            distances = tree.query([list(a.pos) for a in protein_atoms])[0]
            if distances.min() <= 5:
                pocket = [a for a,d in zip(protein_atoms, distances) if d <= 8]
                contacts.append((protein, entity, pocket, float(distances.min())))
        if len(contacts) != 2 or contacts[0][1] == contacts[1][1]:
            continue
        pocket_atoms = [a for _,_,part,_ in contacts for a in part]
        pocket_xyz = torch.tensor([list(a.pos) for a in pocket_atoms])
        edges = torch.nonzero((torch.cdist(pocket_xyz, pocket_xyz) <= 8)
                              & ~torch.eye(len(pocket_xyz), dtype=torch.bool)).T.contiguous()
        yield dict(entry="2JDI", input_sha256=sha256(raw).hexdigest(), resolution=resolution,
                   component="ANP", ligand_instance=[chain,residue], formula_weight=weight,
                   chains=[p for p,_,_,_ in contacts], entity_ids=[e for _,e,_,_ in contacts],
                   closest_distances=[d for _,_,_,d in contacts], pocket_pos=pocket_xyz,
                   pocket_element=torch.tensor([a.element.atomic_number for a in pocket_atoms]),
                   pocket_edges=edges, pocket_chain=torch.tensor(
                       [i for i,(_,_,part,_) in enumerate(contacts) for _ in part]),
                   ligand_pos=xyz, ligand_atom_ids=list(ids),
                   ligand_element=torch.tensor([a.GetAtomicNum() for a in mol.GetAtoms()]),
                   ligand_charge=torch.tensor([a.GetFormalCharge() for a in mol.GetAtoms()]),
                   ligand_bonds=torch.tensor(Chem.GetAdjacencyMatrix(mol,useBO=True)))

