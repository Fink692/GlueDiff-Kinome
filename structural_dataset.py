"""Build residue-level graphs of deposited experimental protein chains."""

import hashlib
import re
from itertools import combinations
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

import gemmi
import torch


def fetch_cif(entry, cache):
    entry = entry.upper()
    if not re.fullmatch(r"[0-9][A-Z0-9]{3}", entry):
        raise ValueError("Expected a four-character PDB entry ID")
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    dest = cache / (entry + ".cif")
    if dest.exists():
        return dest
    with urlopen(
        f"https://files.rcsb.org/download/{entry}.cif", timeout=60
    ) as response:
        raw = response.read()
    block = gemmi.cif.read_string(raw).sole_block()
    if block.find_value("_entry.id").upper() != entry:
        raise ValueError("Downloaded entry ID mismatch")
    with NamedTemporaryFile(dir=cache, delete=False) as temporary:
        temporary.write(raw)
    Path(temporary.name).replace(dest)
    return dest


def experimental_graphs(path, max_resolution=2.5):
    """Yield contacting, distinct protein entities from the first deposited model."""
    raw = Path(path).read_bytes()
    block = gemmi.cif.read_string(raw).sole_block()
    resolution = gemmi.cif.as_number(block.find_value("_refine.ls_d_res_high") or "?")
    if not 0 < resolution <= max_resolution:
        return
    entity_types = block.find("_entity_poly.", ["entity_id", "type"])
    proteins = {
        entity
        for entity, kind in entity_types
        if "polypeptide(L)" == gemmi.cif.as_string(kind)
    }
    columns = (
        "group_PDB label_asym_id label_entity_id label_seq_id label_comp_id "
        "label_atom_id label_alt_id Cartn_x Cartn_y Cartn_z pdbx_PDB_model_num"
    )
    table = block.find("_atom_site.", columns.split())
    if not table:
        return
    first_model = table[0][-1]
    chains = {}
    for group, chain, entity, seq, aa, atom, alt, x, y, z, model in table:
        if (
            model != first_model
            or entity not in proteins
            or atom != "CA"
            or alt not in {".", "A"}
        ):
            continue
        if group != "ATOM" or seq in {"?", "."}:
            continue
        chains.setdefault((chain, entity), {})[int(seq)] = (
            aa,
            [float(x), float(y), float(z)],
        )
    digest = hashlib.sha256(raw).hexdigest()
    for a, b in combinations(chains, 2):
        if a[1] == b[1]:
            continue
        residues = [sorted(chains[key].items()) for key in (a, b)]
        flat = residues[0] + residues[1]
        pos = torch.tensor([value[1] for _, value in flat], dtype=torch.float64)
        # Process row blocks to avoid materializing a full square distance matrix.
        edges = []
        for start in range(0, len(pos), 256):
            distances = torch.cdist(
                pos[start : start + 256],
                pos,
                compute_mode="donot_use_mm_for_euclid_dist",
            )
            src, dst = torch.where(distances <= 8.0)
            src += start
            keep = src != dst
            edges.append(torch.stack((src[keep], dst[keep])))
        edge_index = torch.cat(edges, dim=1)
        chain_index = (torch.arange(len(pos)) >= len(residues[0])).long()
        inter = chain_index[edge_index[0]] != chain_index[edge_index[1]]
        if inter.any():
            yield {
                "entry": block.find_value("_entry.id"),
                "sha256": digest,
                "resolution": resolution,
                "label_chains": [a[0], b[0]],
                "entity_ids": [a[1], b[1]],
                "residue_names": [value[0] for _, value in flat],
                "label_seq_id": torch.tensor([seq for seq, _ in flat]),
                "pos": pos.float(),
                "chain_index": chain_index,
                "edge_index": edge_index,
                "interchain_edge": inter,
            }
