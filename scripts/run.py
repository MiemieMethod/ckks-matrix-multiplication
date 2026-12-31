"""Inspect or remeasure the 20-block schedule. Offline table replay uses rebuild.py."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from statistics import median
from runtime import ROOT, available_cpu, environment

BINS = {"build/" + name for name in ("c3", "mon_chain", "mon_lhj", "mon_stage", "mon_gl")}
PLAN = ROOT / "data/primary/plan.json"


def schedule():
    doc = json.loads(PLAN.read_text(encoding="utf8"))
    jobs = doc["jobs"]
    if doc["series"] != "C3" or len(jobs) != 2060 or doc["worker_cpu"] != 2:
        raise ValueError("not the 20-block plan")
    sizes = Counter()
    for i, j in enumerate(jobs):
        if (
            j["order"] != i
            or j["cmd"][0] not in BINS
            or not all(isinstance(x, str) for x in j["cmd"])
        ):
            raise ValueError(f"unsupported command {i}")
        if not re.fullmatch(r"[A-Za-z0-9_-]+", j["point"]) or j["block"] != i // 103:
            raise ValueError(f"incorrect order at {i}")
        if j["checked"] != j["h"] * j["d"] ** 2:
            raise ValueError("entry count")
        sizes[j["point"], j["method"], j["block"]] += 1
    if len(sizes) != 2060 or len({(p, m) for p, m, b in sizes}) != 103:
        raise ValueError("duplicate or missing jobs")
    return jobs


def validate(j, raw, cpu):
    warm, r = map(json.loads, raw.splitlines())
    for idx, row in enumerate((warm, r)):
        if (
            row["warmup"] != (idx == 0)
            or row["cpu"] != cpu
            or any(row[k] != j[k] for k in ("block", "N", "d", "h"))
        ):
            raise ValueError("worker returned unexpected identity or order")
        if (
            row["entries_checked"] != j["checked"]
            or not row["gate_pass"]
            or row["nonfinite_count"] != 0
        ):
            raise ValueError("incomplete or nonfinite output")
        if (
            not 0
            <= row["rms_abs_err"]
            <= row["max_abs_err"]
            <= j["limit"]
            == row["max_abs_err_limit"]
        ):
            raise ValueError("accuracy requirement")
        if not all(math.isfinite(row[k]) and row[k] > 0 for k in ("server_ms", "client_ms")):
            raise ValueError("invalid interval")
        expected = (
            202612190101
            + j["block"]
            + ((1000000 if j["point"] == "chain16" else -1000) if idx == 0 else 0)
        )
        if row["seed"] != expected:
            raise ValueError("seed")
    if r["evk_sha256"] != warm["evk_sha256"] or warm["input_sha256"] == r["input_sha256"]:
        raise ValueError("warm-up identity")
    return r


def export(folder, rows):
    with (folder / "per_trial.csv").open("x", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    # Deliberately separate machine-local summaries from all distributed measurements.
    by = {}
    for r in rows:
        by.setdefault((r["point"], r["method"]), []).append(r)
    with (folder / "medians.csv").open("x", newline="", encoding="utf8") as f:
        w = csv.writer(f)
        w.writerow(
            ["point", "method", "n", "server_ms", "client_ms", "local_total_ms", "maximum_error"]
        )
        for key, g in by.items():
            w.writerow(
                [
                    *key,
                    len(g),
                    *(
                        median(z[k] for z in g)
                        for k in ("server_ms", "client_ms", "local_total_ms")
                    ),
                    max(z["max_abs_err"] for z in g),
                ]
            )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--execute", action="store_true", help="run fresh workers (hours for a complete run)"
    )
    ap.add_argument("--name", help="new subfolder under build/runs, required for execution")
    ap.add_argument(
        "--block", type=int, choices=range(20), help="restrict the run to a single zero-based block"
    )
    ap.add_argument("--point", help="restrict to one point ID, such as c8 or chain16")
    ap.add_argument("--cpu", type=int, help="logical CPU, default 2 when allowed")
    ap.add_argument(
        "--timeout-factor",
        type=float,
        default=1,
        help="multiply per-process timeouts on a slower host",
    )
    args = ap.parse_args()
    jobs = [
        j
        for j in schedule()
        if (args.point is None or args.point == j["point"])
        and (args.block is None or args.block == j["block"])
    ]
    if not jobs:
        ap.error("no matching workloads")
    print(f"{len(jobs)} jobs, one warm-up and one timed request per job.")
    if not args.execute:
        print("Preview only. First worker:", *jobs[0]["cmd"])
        return
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", args.name or ""):
        ap.error("set --name using letters, digits, _ or -")
    if not math.isfinite(args.timeout_factor) or args.timeout_factor <= 0:
        ap.error("use a finite positive timeout factor")
    env = environment()
    cpu = available_cpu(args.cpu)
    binaries = sorted({j["cmd"][0] for j in jobs})
    for binary in binaries:
        if not (ROOT / binary).is_file():
            ap.error("missing " + binary + " (run make primary)")
    folder = ROOT / "build/runs" / args.name
    if not folder.resolve().is_relative_to(ROOT) or folder.exists():
        ap.error("choose a new output name")
    folder.mkdir(parents=True)
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    config = {
        "cpu": cpu,
        "args": vars(args),
        "commands": [j["order"] for j in jobs],
        "plan_sha256": digest(PLAN),
        "binaries": {p: digest(ROOT / p) for p in binaries},
        "flint_sha256": digest(Path(env["R2_FLINT"])),
    }
    (folder / "run.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf8")
    rows = []
    inputs = {}
    for n, j in enumerate(jobs, 1):
        print(f"{n}/{len(jobs)}  block {j['block']}  {j['point']}  {j['method']}", flush=True)
        cmd = ["taskset", "-c", str(cpu), *j["cmd"]]
        log = folder / f"{j['order']:04d}.jsonl"
        with log.open("xb") as out, log.with_suffix(".stderr").open("xb") as err:
            subprocess.run(
                cmd,
                cwd=ROOT,
                env=env,
                stdout=out,
                stderr=err,
                timeout=j["timeout_s"] * args.timeout_factor,
                check=True,
            )
        r = validate(j, log.read_bytes(), cpu)
        key = j["block"], j["point"]
        data = (r["input_sha256"], r["Q"], r["P"], r["scale_in"])
        if inputs.setdefault(key, data) != data:
            raise ValueError(f"unmatched inputs at {key}")
        rows.append(
            dict(
                order=j["order"],
                point=j["point"],
                method=j["method"],
                block=j["block"],
                server_ms=r["server_ms"],
                client_ms=r["client_ms"],
                local_total_ms=r["server_ms"] + r["client_ms"],
                max_abs_err=r["max_abs_err"],
                rms_abs_err=r["rms_abs_err"],
                seed=r["seed"],
                entries=r["entries_checked"],
                input_sha256=r["input_sha256"],
                record=log.name,
                sha256=digest(log),
            )
        )
    export(folder, rows)
    print("Local measurements written to", folder.relative_to(ROOT))


if __name__ == "__main__":
    main()
