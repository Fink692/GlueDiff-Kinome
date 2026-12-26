"""Fixed retrospective two-chain ablation on the published nonhuman pilot."""

import gzip
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

import gemmi
import numpy as np
from openbabel import pybel
from rdkit import Chem
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).parent / "benchmarks"


def validation(entry, cache):
    path = cache / (entry + ".xml.gz")
    if not path.exists():
        i = entry.lower()
        url = f"https://files.rcsb.org/pub/pdb/validation_reports/{i[1:3]}/{i}/{i}_validation.xml.gz"
        path.write_bytes(urlopen(url, timeout=45).read())
    root = ET.fromstring(gzip.decompress(path.read_bytes()))
    return {
        (
            s.get("chain"),
            s.get("resnum") + s.get("icode", "").strip(),
            s.get("resname"),
        ): s.attrib
        for s in root.iter("ModelledSubgroup")
        if s.get("model") == "1" and not s.get("altcode", "").strip()
    }


def atom_positions(res):
    return [
        a
        for a in res
        if not a.element.is_hydrogen and a.altloc in ("\0", "A") and a.occ > 0
    ]


def typed_ligand(dictionary, atoms):
    b = gemmi.cif.read_file(str(dictionary)).sole_block()
    lookup = {a.name: list(a.pos) for a in atoms}
    m = Chem.RWMol()
    ids = {}
    for name, element, charge in b.find(
        "_chem_comp_atom.", ["atom_id", "type_symbol", "charge"]
    ):
        if element in ("H", "D"):
            continue
        atom = Chem.Atom(element.capitalize())
        atom.SetFormalCharge(int(charge))
        ids[gemmi.cif.as_string(name)] = m.AddAtom(atom)
    for a, bonded, order in b.find(
        "_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]
    ):
        a, bonded = gemmi.cif.as_string(a), gemmi.cif.as_string(bonded)
        if a in ids and bonded in ids:
            m.AddBond(
                ids[a],
                ids[bonded],
                {
                    "SING": Chem.BondType.SINGLE,
                    "DOUB": Chem.BondType.DOUBLE,
                    "TRIP": Chem.BondType.TRIPLE,
                }[order],
            )
    mol = m.GetMol()
    Chem.SanitizeMol(mol)
    conf = Chem.Conformer(len(ids))
    for name, index in ids.items():
        conf.SetAtomPosition(index, lookup[name])
    mol.AddConformer(conf)
    return mol


def pdbqt(mol, fmt):
    obj = pybel.readstring(fmt, mol)
    obj.OBMol.AddHydrogens()
    return [
        line
        for line in obj.write("pdbqt", opt={"r": None}).splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]


def vina_scores(exe, receptor, ligand, poses, center, tmp):
    (tmp / "rec.pdbqt").write_text("\n".join(receptor) + "\n")
    values = []
    for rot, shift in poses:
        lines = []
        for line in ligand:
            xyz = np.array([float(line[i : i + 8]) for i in (30, 38, 46)])
            xyz = (xyz - center) @ rot.T + center + shift
            lines.append(line[:30] + "".join(f"{v:8.3f}" for v in xyz) + line[54:])
        (tmp / "lig.pdbqt").write_text(
            "ROOT\n" + "\n".join(lines) + "\nENDROOT\nTORSDOF 0\n"
        )
        args = [
            exe,
            "--receptor",
            "rec.pdbqt",
            "--ligand",
            "lig.pdbqt",
            "--score_only",
            "--cpu",
            "1",
        ]
        for axis, value in zip("xyz", center):
            args.extend(["--center_" + axis, str(value), "--size_" + axis, "60"])
        p = subprocess.run(
            args, check=False, cwd=tmp, capture_output=True, text=True, timeout=90
        )
        match = re.search(
            r"Estimated Free Energy of Binding\s*:\s*([-+.\d]+)", p.stdout
        )
        if not match:
            raise RuntimeError((p.stderr + p.stdout)[-1500:])
        values.append(-float(match.group(1)))
    return values


def collect(entry, rows, cache, exe, tmp):
    block = gemmi.cif.read_string(
        gzip.decompress((cache / (entry + ".gz")).read_bytes())
    ).sole_block()
    vals = validation(entry, cache)
    assemblies = [
        set(gemmi.cif.as_string(ids).split(","))
        for op, ids in block.find(
            "_pdbx_struct_assembly_gen.", ["oper_expression", "asym_id_list"]
        )
        if op == "1"
    ]
    st = gemmi.make_structure_from_block(block)
    model = st[0]
    output = []
    for row in rows:
        site = (row["chain"], row["residue"], row["code"])
        record = {"entry": entry, "site": site}
        output.append(record)
        if len(row["contacts"]) != 2:
            record["status"] = "more_than_two_chains"
            continue
        val = vals.get(site, {})
        record["rscc"] = float(val.get("rscc", "nan")) if "rscc" in val else None
        if record["rscc"] is None or record["rscc"] < 0.8:
            record["status"] = "low_or_missing_RSCC"
            continue
        res = next(
            r
            for chain in model
            if chain.name == site[0]
            for r in chain
            if str(r.seqid) == site[1] and r.name == site[2]
        )
        contacts = sorted(row["contacts"])
        parts = [
            [
                r
                for chain in model
                if chain.name == ch
                for r in chain
                if r.entity_id == e
            ]
            for ch, e in contacts
        ]
        if not any(
            {res.subchain} | {r.subchain for part in parts for r in part} <= assembly
            for assembly in assemblies
        ):
            record["status"] = "assembly_unverified"
            continue
        mol = typed_ligand(cache / (site[2] + ".ccd"), atom_positions(res))
        xyz = mol.GetConformer().GetPositions()
        center = xyz.mean(0)
        ligand_tree = cKDTree(xyz)
        nearby = [
            [
                r
                for r in part
                if ligand_tree.query([list(a.pos) for a in r])[0].min() <= 16
            ]
            for part in parts
        ]
        trees = [
            cKDTree([list(a.pos) for r in part for a in atom_positions(r)])
            for part in nearby
        ]
        rng = np.random.default_rng(
            int.from_bytes(
                hashlib.sha256(repr((entry, site)).encode()).digest()[:8], "big"
            )
        )
        poses = [(np.eye(3), np.zeros(3))]
        for _ in range(200):
            direction = rng.normal(size=3)
            rot = Rotation.from_rotvec(
                direction / np.linalg.norm(direction) * rng.uniform(0.15, 1.3)
            ).as_matrix()
            shift = rng.uniform(-1.8, 1.8, 3)
            moved = (xyz - center) @ rot.T + center + shift
            if np.sqrt(((moved - xyz) ** 2).sum(1).mean()) < 2.5:
                continue
            if min(t.query(moved)[0].min() for t in trees) < 2:
                continue
            poses.append((rot, shift))
            if len(poses) == 4:
                break
        if len(poses) < 4:
            record["status"] = "insufficient_clash_screened_alternatives"
            continue
        features = []
        for rot, shift in poses:
            d = np.stack(
                [t.query((xyz - center) @ rot.T + center + shift)[0] for t in trees]
            )
            views = []
            for ds in (d[:1], d[1:], d):
                n = ds.min(0)
                views.append(
                    [
                        (n < 2).mean(),
                        (n <= 4).mean(),
                        n.clip(max=10).mean(),
                        (ds <= 5).mean(1).min(),
                    ]
                )
            features.append(views)
        receptor = gemmi.Structure()
        receptor.add_model(gemmi.Model("1"))
        for (ch, _), part in zip(contacts, nearby):
            chain = gemmi.Chain(ch)
            for r in part:
                copy = r.clone()
                copy.remove_alternative_conformations() if hasattr(
                    copy, "remove_alternative_conformations"
                ) else None
                chain.add_residue(copy)
            receptor[0].add_chain(chain)
        receptor.remove_alternative_conformations()
        try:
            v = vina_scores(
                exe,
                pdbqt(receptor.make_pdb_string(), "pdb"),
                pdbqt(Chem.MolToMolBlock(mol), "mol"),
                poses,
                center,
                tmp,
            )
        except RuntimeError as err:
            record.update(status="vina_failed", error=str(err))
            continue
        record.update(
            status="scored",
            chains=contacts,
            features=np.asarray(features).tolist(),
            vina=v,
        )
    return output


def run(cache, exe):
    frozen = json.loads((ROOT / "rcsb50_results.json").read_text())
    groups = json.loads((ROOT / "rcsb50_pose.json").read_text())["groups"]
    sites = []
    with tempfile.TemporaryDirectory() as tmp:
        for item in frozen:
            rows = [r for r in item["instances"] if r["status"] == "retained"]
            if rows:
                sites.extend(collect(item["entry"], rows, cache, exe, Path(tmp)))
    folds = []
    for group in groups:
        train = [
            s for s in sites if s["status"] == "scored" and s["entry"] not in group
        ]
        test = [s for s in sites if s["status"] == "scored" and s["entry"] in group]
        if not train or not test:
            continue
        x = np.array([s["features"] for s in train])
        y = np.tile([1, 0, 0, 0], len(train))
        for view in range(3):
            model = make_pipeline(
                StandardScaler(), LogisticRegression(class_weight="balanced")
            )
            model.fit(x[:, :, view, :].reshape(-1, 4), y)
            for s in test:
                scores = model.decision_function(np.array(s["features"])[:, view, :])
                s.setdefault("top1", {})[("first", "second", "both")[view]] = float(
                    (scores[0] == scores.max()) / (scores == scores.max()).sum()
                )
        for s in test:
            v = np.array(s["vina"])
            s["top1"]["vina"] = float((v[0] == v.max()) / (v == v.max()).sum())
        folds.append(
            {
                "group": group,
                "sites": len(test),
                "scores": {
                    k: np.mean([s["top1"][k] for s in test]) for k in test[0]["top1"]
                },
            }
        )
    report = {
        "status_counts": dict(Counter(s["status"] for s in sites)),
        "folds": folds,
        "sites": sites,
    }
    (ROOT / "ablation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report["status_counts"], folds)


if __name__ == "__main__":
    run(Path(sys.argv[1]), str(Path(sys.argv[2]).resolve()))
