"""Recompute the paper and supplementary summaries without running native code."""

import sys
import subprocess
from layout import BASE, out
import records
import supporting
import summarize
import paper_tables
from verify import verify


def published():
    """Map offline outputs to their frozen copies. No path points to a build product."""
    mapping = {}
    for f in (
        "per_trial",
        "statistics",
        "paired_trials",
        "paired_statistics",
        "summary",
        "parameters_by_cell",
        "chain_stages",
        "components",
    ):
        mapping[f"C3/{f}.csv"] = f"data/primary/{f}.csv"
    for f in ("accuracy", "chain_checks", "chain_rms_comparison"):
        mapping[f"C3/{f}.csv"] = f"data/accuracy/{f}.csv"
    mapping["accuracy/diagnostic.csv"] = "data/accuracy/diagnostic.csv"
    for f in ("C2.csv", "summary.json", "chain_conditions.csv", "chain_bounds.csv", "GL_bases.csv"):
        mapping["math/" + f] = "data/accuracy/" + f
    for label in ("1", "5a", "5b", "6", "7"):
        for ext in ("csv", "tex"):
            f = f"table{label}.{ext}"
            mapping["tables/" + f] = "tables/" + f
    for f in ("findings.json", "paired_comparisons.csv"):
        mapping["tables/" + f] = "tables/" + f
    for series in ("C3", "C1", "ParkA", "ParkB", "ParkC"):
        mapping[series + "/resources.csv"] = "supplementary/resources/" + series + ".csv"
    for f in ("per_trial", "summary", "statistics", "paired_statistics"):
        mapping[f"C1/{f}.csv"] = f"supplementary/right_alignment/{f}.csv"
    for series in ("ParkA", "ParkB", "ParkC"):
        mapping[series + "/per_trial.csv"] = (
            f"supplementary/park25_feasibility/data/{series}/per_trial.csv"
        )
    for f, relative in {
        "alignment": "right_alignment/comparison",
        "shared_ks": "shared_ks_ablation/comparison",
        "shared_trials": "shared_ks_ablation/per_trial",
        "park25": "park25_feasibility/comparison",
        "matched_paths": "resources/matched_paths",
        "sensitivity": "resources/sensitivity",
    }.items():
        mapping[f"controls/{f}.csv"] = f"supplementary/{relative}.csv"
    return mapping


def compare():
    for source, relative in published().items():
        a, b = out / source, BASE / relative
        norm = lambda p: p.read_bytes().replace(b"\r\n", b"\n")
        if norm(a) != norm(b):
            raise ValueError(
                f"Generated file differs from {relative}. Inspect {a.relative_to(BASE)}."
            )
    print(f"Replay   all {len(published())} distributed tables and related files match")


def compute():
    if not __debug__:
        raise RuntimeError("Use Python without -O for the assertions.")
    for script in ("check_math", "short_axis", "chain_checks"):
        subprocess.run(
            [sys.executable, "-B", str(BASE / "scripts" / (script + ".py"))], cwd=BASE, check=True
        )
    records.diagnostic()
    obs = {}
    for s in ("C3", "C1", "ParkA", "ParkB", "ParkC"):
        rows = records.inspect(s)
        obs[s] = rows
        result = summarize.summary(s, rows)
        supporting.resources(s, rows, result)
        if s == "C3":
            paper_tables.generate(result)
    supporting.control_checks(obs["C3"], obs["C1"])
    supporting.sensitivity(obs["C3"])
    supporting.park(obs["ParkA"] + obs["ParkB"] + obs["ParkC"])


if __name__ == "__main__":
    verify()
    compute()
    compare()
    print("Done. See build/replay/ for all derived outputs.")
