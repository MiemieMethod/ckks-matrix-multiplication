"""Check indexed, verbatim worker output and reconstruct complete paired blocks."""

from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache
from hashlib import sha256
import json
from layout import BASE, out, check, load, lines, normalize, parse, save, table

PARK = "supplementary/park25_feasibility/data"
PATHS = {
    "C3": "data/primary",
    "diag1": "data/accuracy/diagnostic",
    "C1": "supplementary/right_alignment/data",
    **{s: f"{PARK}/{s}" for s in ("ParkA", "ParkB", "ParkC")},
}
SIZES = {"C3": 2060, "diag1": 2, "C1": 60, "ParkA": 20, "ParkB": 35, "ParkC": 25}


@lru_cache(maxsize=30)
def block_lines(path):
    f = (BASE / path).resolve()
    check(f.is_relative_to(BASE) and f.suffix == ".jsonl", "invalid data path")
    return f.read_bytes().splitlines(keepends=True)


def record(ref, decimal=False):
    name, idx = ref.rsplit("#L", 1)
    row = block_lines(name)[int(idx) - 1]
    return json.loads(row, parse_float=Decimal if decimal else float)


def processes(series):
    """Yield a job, its process index row and both observations in original order."""
    folder = BASE / PATHS[series]
    plan = load(folder / "plan.json")
    index = lines(folder / "index.jsonl")
    check(
        plan["series"] == series and len(index) == len(plan["jobs"]) == SIZES[series],
        f"{series} coverage",
    )
    end = parse(plan["registered_utc"])
    used = Counter()
    for i, (job, meta) in enumerate(zip(plan["jobs"], index, strict=True)):
        check(job["order"] == meta["order"] == i and meta["series"] == series, "order")
        check(
            meta["plan"] == plan["original_plan_sha256"]
            and meta["exe"] == plan["executables"][job["cmd"][0]],
            "original identifiers",
        )
        check(
            meta["observed_threads"] == [1] and meta["attempt"] == 1 and meta["rc"] == 0,
            "worker status",
        )
        name = meta["path"]
        expected = f"{PATHS[series]}/records/block-{job['block']:02d}.jsonl"
        check(name == expected and used[name] == meta["first_line"] - 1, "index continuity")
        rows = block_lines(name)[used[name] : used[name] + 2]
        check(
            len(rows) == 2 and sha256(b"".join(rows)).hexdigest() == meta["stdout_sha"],
            f"changed worker output {name}:{used[name]+1}",
        )
        used[name] += 2
        warm, run = map(json.loads, rows)
        check(warm["warmup"] is True and run["warmup"] is False, "order of observations")
        check(
            warm["input_sha256"] != run["input_sha256"] and warm["evk_sha256"] == run["evk_sha256"],
            "fresh data and common keys",
        )
        check(
            end
            <= parse(meta["before"]["utc"])
            <= parse(warm["begin_utc"])
            < parse(warm["end_utc"])
            <= parse(run["begin_utc"])
            < parse(run["end_utc"])
            <= parse(meta["end"]),
            "overlap",
        )
        end = parse(meta["end"])
        for r in (warm, run):
            check(r["pid"] == meta["pid"] and r["cpu"] == plan["worker_cpu"], "worker identity")
            check(all(r[k] == job[k] for k in ("N", "d", "h", "block")), "workload")
        yield job, meta, (warm, run)
    check(
        set(used) == {f.relative_to(BASE).as_posix() for f in (folder / "records").glob("*.jsonl")},
        "indexed files",
    )
    check(all(len(block_lines(f)) == n for f, n in used.items()), "unindexed lines")


def inspect(series):
    check(series != "diag1", "use diagnostic() for the separate scale study")
    groups = defaultdict(dict)
    formal = []
    warmups = []
    cells = defaultdict(set)
    for job, meta, pair in processes(series):
        p, m, b = job["point"], job["method"], job["block"]
        check(b not in cells[p, m], "duplicate trial")
        cells[p, m].add(b)
        for r in pair:
            z = normalize(job, r, meta)
            groups[p, b, r["warmup"]][m] = z
            (warmups if r["warmup"] else formal).append(z)
    if series in ("C3", "C1"):
        rounds = 20 if series == "C3" else 5
        check(len(cells) == (103 if series == "C3" else 12), "number of cells")
        check(all(v == set(range(rounds)) for v in cells.values()), "round coverage")
    seen = set()
    for (p, b, w), g in groups.items():
        check(set(g) == {k for (q, k) in cells if q == p}, "complete method set")
        for field in ("input_sha256", "Q", "P", "scale_in", "contract", "entries_checked"):
            check(len({str(z[field]) for z in g.values()}) == 1, f"unpaired {field} in {p}/{b}")
        k = (p, w, next(iter(g.values()))["input_sha256"])
        check(k not in seen, "input repetition across blocks")
        seen.add(k)
        if p == "stage8":
            for field in ("encrypted_input_sha256", "evk_sha256", "group_ppmm_sha256"):
                check(g["early"][field] == g["late"][field], "switching ablation " + field)
        if series == "C1":
            for method in "UXY":
                a, c = g[method + "-client"], g[method + "-server"]
                check(
                    all(
                        a[k] == c[k]
                        for k in (
                            "evk_sha256",
                            "left_ciphertext_sha256",
                            "product_ledger",
                            "evk_bytes",
                            "out_ct_count",
                            "scale_out",
                        )
                    )
                    and a["right_ciphertext_sha256"] != c["right_ciphertext_sha256"],
                    "alignment control",
                )
        if series.startswith("Park"):
            check(len(g) == 5 and "Park25" in g and g["Park25"]["N"] == 8192, "coefficient control")
        if series == "C3" and p in ("c48", "c64", "z64"):
            for name in (
                "encrypted_input_sha256",
                "ciphertext_sha256",
                "ks_evkmac",
                "ppmm_ops",
                "max_abs_err",
                "rms_abs_err",
            ):
                check(g["U"][name] == g["X"][name], "full-width agreement " + name)
        for z in g.values():
            z["whole_block_complete"] = True
    checked = sum(r["entries_checked"] for r in formal)
    check(len(formal) == len(warmups) == SIZES[series], "paired process counts")
    if series == "C3":
        check(checked == 691404800, "C3 output count")
    path = out / series
    table(path / "per_trial.csv", formal)
    table(path / "warmups.csv", warmups)
    save(
        path / "audit.json",
        {
            "series": series,
            "cells": len(cells),
            "workload_blocks": len(groups) // 2,
            "timed": len(formal),
            "warmups": len(warmups),
            "timed_entries_checked": checked,
        },
    )
    print(f"{series}   {len(formal)} timed + {len(warmups)} warm-ups, {checked:,} timed outputs")
    return formal


def diagnostic():
    values = []
    for j, meta, pair in processes("diag1"):
        bits = int(j["method"][-2:])
        for idx, r in enumerate(pair):
            check(
                r["diagnostic_only"]
                and r["seed"] == (202612130099, 202612190101)[idx]
                and r["scale_in"] == 2**bits,
                "diagnostic parameters",
            )
            check(
                r["entries_checked"] == 64 * 256**2 and r["nonfinite_count"] == 0,
                "diagnostic coverage",
            )
            check(
                r["max_abs_err_limit"] == 1e-6
                and (r["max_abs_err"] <= 1e-6) == r["gate_pass"] == (bits == 44),
                "diagnostic gate",
            )
            values.append(
                dict(
                    case=idx + 1,
                    seed=r["seed"],
                    scale_bits=bits,
                    input_sha256=r["input_sha256"],
                    evk_sha256=r["evk_sha256"],
                    Q=r["Q"],
                    P=r["P"],
                    entries=r["entries_checked"],
                    maximum=r["max_abs_err"],
                    rms=r["rms_abs_err"],
                    threshold=1e-6,
                    passed=r["gate_pass"],
                    in_primary=False,
                    source=meta["path"] + "#L" + str(meta["first_line"] + idx),
                )
            )
    for i in (1, 2):
        x, y = (v for v in values if v["case"] == i)
        check(
            (x["scale_bits"], y["scale_bits"]) == (40, 44)
            and all(x[k] == y[k] for k in ("input_sha256", "seed", "evk_sha256", "Q", "P")),
            "paired diagnostic",
        )
    table(out / "accuracy/diagnostic.csv", values)
    print("diag1   two failures at 40 bits, two passes at 44 bits, kept separate")
