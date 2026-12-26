"""Leave connected scaffold/protein groups out of a retrospective pose discrimination test."""

import gzip
import json
import sys
from itertools import combinations
from pathlib import Path

import gemmi
import numpy as np
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def sequences(block):
    rows = block.find("_entity_poly.", ["type", "pdbx_seq_one_letter_code_can"])
    return [
        gemmi.cif.as_string(seq).replace("\n", "").replace(" ", "")
        for kind, seq in rows
        if "polypeptide" in kind
    ]


def related(left, right, aligner):
    for a in left:
        for b in right:
            if min(len(a), len(b)) < 0.8 * max(len(a), len(b)):
                continue
            if a == b:
                return True
            alignment = aligner.align(a, b)[0]
            counts = alignment.counts()
            if (
                counts.aligned >= 0.8 * max(len(a), len(b))
                and counts.identities >= 0.3 * counts.aligned
            ):
                return True
    return False


def pose_features(block, rows):
    model = gemmi.make_structure_from_block(block)[0]
    keys = {tuple(c) for row in rows for c in row["contacts"]}
    sites = {(r["chain"], r["residue"], r["code"]): r for r in rows}
    atoms = {key: [] for key in keys}
    ligands = {}
    for chain in model:
        for res in chain:
            coords = [
                list(a.pos)
                for a in res
                if a.occ > 0 and not a.element.is_hydrogen and a.altloc in ("A", "\0")
            ]
            key = (chain.name, res.entity_id)
            if key in atoms and res.entity_type == gemmi.EntityType.Polymer:
                atoms[key].extend(coords)
            site = (chain.name, str(res.seqid), res.name)
            if site in sites:
                ligands[site] = np.asarray(coords)
    trees = {k: cKDTree(v) for k, v in atoms.items()}
    shifts = np.vstack([np.zeros(3), 2 * np.eye(3), -2 * np.eye(3)])
    output = []
    for site, row in sites.items():
        features = []
        for shift in shifts:
            distances = np.stack(
                [
                    trees[tuple(c)].query(ligands[site] + shift)[0]
                    for c in row["contacts"]
                ]
            )
            nearest = distances.min(axis=0)
            features.append(
                [
                    (nearest < 2).mean(),
                    (nearest <= 4).mean(),
                    np.minimum(nearest, 10).mean(),
                    (distances <= 5).mean(axis=1).min(),
                ]
            )
        output.append(np.array(features))
    return output


def run(root, cache):
    results = json.loads((root / "rcsb50_results.json").read_text())
    aligner = PairwiseAligner(
        mode="global",
        match_score=2,
        mismatch_score=-1,
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )
    entries = {}
    for item in results:
        rows = [r for r in item["instances"] if r["status"] == "retained"]
        if rows:
            entry = item["entry"]
            block = gemmi.cif.read_string(
                gzip.decompress((cache / (entry + ".gz")).read_bytes())
            ).sole_block()
            entries[entry] = (
                sequences(block),
                {r["scaffold"] for r in rows},
                pose_features(block, rows),
            )
    groups = [{e} for e in entries]
    for a, b in combinations(entries, 2):
        if entries[a][1] & entries[b][1] or related(
            entries[a][0], entries[b][0], aligner
        ):
            merged = set.union(*(g for g in groups if a in g or b in g))
            groups = [g for g in groups if not g & merged] + [merged]
    folds = []
    if len(groups) < 2:
        return {"groups": [sorted(g) for g in groups], "folds": []}
    for group in groups:
        train = np.stack(
            [site for e in entries if e not in group for site in entries[e][2]]
        )
        labels = np.tile([1, 0, 0, 0, 0, 0, 0], len(train))
        model = make_pipeline(
            StandardScaler(), LogisticRegression(class_weight="balanced", max_iter=500)
        )
        model.fit(train.reshape(-1, 4), labels)
        for e in sorted(group):
            x = np.stack(entries[e][2])
            scores = model.decision_function(x.reshape(-1, 4)).reshape(-1, 7)

            # Pairwise success with half credit for ties; six translated poses per site.
            def success(v):
                delta = v[:, 0, None] - v[:, 1:]
                return float(((delta > 0) + 0.5 * (delta == 0)).mean())

            folds.append(
                {
                    "held_out": sorted(group),
                    "entry": e,
                    "sites": len(x),
                    "geometry_contact_fraction": success(x[:, :, 1]),
                    "clash_fraction": success(-x[:, :, 0]),
                    "fitted_geometry": success(scores),
                }
            )
    return {"groups": [sorted(g) for g in groups], "folds": folds}


if __name__ == "__main__":
    root = Path(__file__).parent / "benchmarks"
    report = run(root, Path(sys.argv[1]))
    (root / "rcsb50_pose.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)
