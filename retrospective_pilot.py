"""Retrospective assessment of deposited ligands in the frozen RCSB pilot."""

import gzip
import json
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import gemmi
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.spatial import cKDTree

EXCLUDE = {
    "HOH",
    "SO4",
    "PO4",
    "GOL",
    "PEG",
    "EDO",
    "ACT",
    "CL",
    "NA",
    "MG",
    "ZN",
    "CA",
    "MN",
    "FE",
    "K",
    "BR",
    "IOD",
    "DMS",
    "MPD",
    "TRS",
    "HEP",
    "MES",
    "CIT",
}


def download(url, path):
    if path.exists():
        return path.read_bytes()
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as stream:
                raw = stream.read()
            path.write_bytes(raw)
            return raw
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


@lru_cache(maxsize=512)
def dictionary(code, cache):
    raw = download(
        f"https://files.rcsb.org/ligands/download/{code}.cif", cache / (code + ".ccd")
    )
    block = gemmi.cif.read_string(raw).sole_block()
    names = {
        gemmi.cif.as_string(name)
        for name, element in block.find("_chem_comp_atom.", ["atom_id", "type_symbol"])
        if element not in {"H", "D"}
    }
    known_charges = all(
        gemmi.cif.as_string(charge).lstrip("+-").isdigit()
        for element, charge in block.find("_chem_comp_atom.", ["type_symbol", "charge"])
        if element not in {"H", "D"}
    )
    for kind, value in block.find(
        "_pdbx_chem_comp_descriptor.", ["type", "descriptor"]
    ):
        if kind.startswith("SMILES"):
            mol = Chem.MolFromSmiles(gemmi.cif.as_string(value))
            if mol:
                return (
                    names,
                    MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "<acyclic>",
                    known_charges,
                )
    return names, None, known_charges


def assess(entry, cache):
    raw = gzip.decompress(
        download(
            "https://files.rcsb.org/download/" + entry + ".cif.gz",
            cache / (entry + ".gz"),
        )
    )
    b = gemmi.cif.read_string(raw).sole_block()
    proteins = {
        e
        for e, t in b.find("_entity_poly.", ["entity_id", "type"])
        if "polypeptide" in t
    }
    sources = defaultdict(set)
    for cat, field in [
        ("_entity_src_nat.", "pdbx_ncbi_taxonomy_id"),
        ("_entity_src_gen.", "pdbx_gene_src_ncbi_taxonomy_id"),
        ("_pdbx_entity_src_syn.", "ncbi_taxonomy_id"),
    ]:
        for e, t in b.find(cat, ["entity_id", field]):
            sources[e].add(gemmi.cif.as_string(t))
    out = {"entry": entry, "sha256": sha256(raw).hexdigest(), "instances": []}
    if any("9606" in t.replace(",", " ").split() for e in proteins for t in sources[e]):
        return dict(out, status="human_source")
    if any(
        not sources[e] or any(not t.isdigit() for t in sources[e]) for e in proteins
    ):
        return dict(out, status="unresolved_source")
    model = gemmi.make_structure_from_block(b)[0]
    chains = defaultdict(list)
    ligands = []
    for ch in model:
        for res in ch:
            heavy = [a for a in res if not a.element.is_hydrogen and a.occ > 0]
            if res.entity_id in proteins:
                chains[ch.name, res.entity_id].extend(
                    list(a.pos) for a in heavy if a.altloc in ("\0", "A")
                )
            elif res.entity_type in (
                gemmi.EntityType.NonPolymer,
                gemmi.EntityType.Water,
            ):
                ligands.append((ch.name, res, heavy))
    trees = {key: cKDTree(x) for key, x in chains.items() if x}
    for chain, res, atoms in ligands:
        row = {"chain": chain, "residue": str(res.seqid), "code": res.name}
        out["instances"].append(row)
        if res.name in EXCLUDE:
            row["status"] = "excluded_component"
            continue
        if any(a.altloc != "\0" for a in atoms) or len({a.name for a in atoms}) != len(
            atoms
        ):
            row["status"] = "ambiguous_ligand"
            continue
        names, scaffold, known_charges = dictionary(res.name, cache)
        if not 10 <= len(names) <= 65:
            row["status"] = "component_size"
            continue
        if {a.name for a in atoms} != names:
            row["status"] = "incomplete_ligand"
            continue
        if scaffold is None:
            row["status"] = "unresolved_chemistry"
            continue
        xyz = [list(a.pos) for a in atoms]
        contacts = [
            list(key) for key, tree in trees.items() if tree.query(xyz)[0].min() <= 5
        ]
        if len({e for _, e in contacts}) < 2:
            row["status"] = "insufficient_distinct_entities"
            continue
        if not known_charges:
            row["status"] = "unknown_CCD_charge"
            continue
        row.update(status="retained", contacts=contacts, scaffold=scaffold)
    return dict(out, status="assessed")


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    cache.mkdir(parents=True, exist_ok=True)
    root = Path(__file__).parent / "benchmarks"
    ids = json.loads((root / "rcsb50.json").read_text())["ids"]

    # Parallelize unique entry downloads; assessment and shared CCD writes are sequential.
    def fetch(entry):
        download(
            "https://files.rcsb.org/download/" + entry + ".cif.gz",
            cache / (entry + ".gz"),
        )

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch, ids))
    results = [assess(entry, cache) for entry in ids]
    (root / "rcsb50_results.json").write_text(json.dumps(results, indent=2) + "\n")
