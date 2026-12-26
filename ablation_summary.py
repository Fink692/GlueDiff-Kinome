"""Describe paired decisions at the family-group level for the chain ablation."""

import json
from pathlib import Path
from statistics import mean


def summarize(report):
    keys = ("first", "second", "both", "vina")
    folds = report["folds"]
    if not folds:
        scored = [s for s in report["sites"] if s["status"] == "scored"]

        def credit(site):
            scores = site["vina"]
            return float(scores[0] == max(scores)) / scores.count(max(scores))

        entries = sorted({s["entry"] for s in scored})
        return {
            "group_count": 0,
            "reason": "No fold has eligible training and test sites",
            "scored_by_entry": {
                e: sum(s["entry"] == e for s in scored) for e in entries
            },
            "vina_top1_by_entry": {
                e: mean(credit(s) for s in scored if s["entry"] == e) for e in entries
            },
        }
    macro = {k: mean(f["scores"][k] for f in folds) for k in keys}
    contrasts = {}
    for key in ("first", "second", "vina"):
        gaps = [f["scores"]["both"] - f["scores"][key] for f in folds]
        contrasts[key] = {
            "mean": mean(gaps),
            "smallest_group_gain": min(gaps),
            "largest_group_gain": max(gaps),
        }
    reversals = []
    for s in report["sites"]:
        v = s.get("top1")
        if v and any(v[k] > v["both"] for k in ("first", "second")):
            reversals.append({"entry": s["entry"], "site": s["site"], "scores": v})
    return {
        "group_count": len(folds),
        "equal_group_top1": macro,
        "dual_chain_paired_differences": contrasts,
        "lost_credit_sites": reversals,
    }


if __name__ == "__main__":
    root = Path(__file__).parent / "benchmarks"
    result = summarize(json.loads((root / "ablation.json").read_text()))
    (root / "ablation_summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
