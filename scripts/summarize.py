"""Unrounded within-block ratios, sample spread and output-weighted errors."""

from layout import check, cell, table, save, out
from statistics import median, mean, stdev
from collections import defaultdict
from decimal import Decimal, localcontext
from records import record
import math


def pooled_rms(rows):
    # Preserve the RMS literal in the timed JSONL, including every recorded digit.
    # Binary libm pow(x,2) varied in the last bit on the two replay platforms.
    with localcontext() as ctx:
        ctx.prec = 80
        total = Decimal(0)
        n = 0
        for r in rows:
            z = record(r["raw_path"], decimal=True)
            check(not z["warmup"], "warmup in error calculation")
            rms = Decimal(z["rms_abs_err"])
            size = z["entries_checked"]
            check(
                float(rms) == r["rms_abs_err"]
                and z["gate_pass"]
                and size == r["entries_checked"]
                and z["input_sha256"] == r["input_sha256"],
                "pooled RMS source",
            )
            total += size * rms * rms
            n += size
        return float((total / n).sqrt())


def describe(x):
    x = sorted(x)
    n = len(x)
    check(n > 0 and all(math.isfinite(v) for v in x), "empty or non-finite sample")
    # Median of each half, omitting the central observation for other odd n.
    # Five follows the prespecified Tukey hinges, order stats 2 and 4.
    q1, q3 = (
        (x[1], x[3])
        if n == 5
        else (median(x[: n // 2]), median(x[-(n // 2) :])) if n > 1 else (None, None)
    )
    return dict(
        n=n,
        median=median(x),
        q1=q1,
        q3=q3,
        iqr=q3 - q1 if n > 1 else None,
        mean=mean(x),
        sd=stdev(x) if n > 1 else None,
        minimum=x[0],
        maximum=x[-1],
    )


def multistat(data, fields=None):
    fields = fields or sorted(set().union(*[r.keys() for r in data]))
    results = {}
    for k in fields:
        values = [r[k] for r in data if type(r.get(k)) in (int, float)]
        if values:
            results[k] = describe(values)
    return results


def summary(series, rows):
    """Summarize timed calls and their within-block comparisons at full precision."""
    path = out / series
    path.mkdir(parents=True, exist_ok=True)
    per = defaultdict(list)
    by = defaultdict(dict)
    for r in rows:
        check(not r["warmup"] and r["gate_pass"], "warmup leakage")
        p, m, b = r["point"], r["method_id"], r["block_index"]
        per[p, m].append(r)
        by[p, b][m] = r
    cells = []
    stats = []
    terms = []
    stages = []
    for (p, m), rs in per.items():
        rs.sort(key=lambda z: z["block_index"])
        r = rs[0]
        header = dict(series=series, point=p, method=m)
        statkeys = sorted(
            {
                k
                for a in rs
                for k in a
                if k.endswith(("_ms", "_mib", "_kib", "_bytes", "_s", "_err", "_ops"))
                or k
                in (
                    "ks_evkmac",
                    "peak_RSS_MiB",
                    "entries_checked",
                    "stage1_evkmac",
                    "stage2_evkmac",
                    "scale_reset_max_relative",
                    "max_complex_residual",
                )
            }
        )
        s = multistat(rs, statkeys)
        for metric, z in s.items():
            stats.append(dict(**header, metric=metric, **z))
        fields = [
            "contract",
            "N",
            "d",
            "h",
            "m",
            "d2",
            "k",
            "K",
            "r_pack",
            "B",
            "C_native",
            "pack_schedule",
            "scale_bits",
            "primes_bits",
            "Q",
            "P",
            "key_residency",
            "evk_bytes",
            "evk_mib",
            "ct_left",
            "ct_right",
            "ct_out",
            "input_bytes",
            "output_bytes",
            "wire_payload_bytes",
            "ks_evkmac",
            "rank_N_equiv_switches",
            "stage1_mac_derived",
            "stage2_mac_derived",
            "ppmm_ops",
            "entries_checked",
        ]
        for k in fields:
            check(
                all(cell(q.get(k)) == cell(r.get(k)) for q in rs),
                "within-method layout changed " + k,
            )
        worst = max(rs, key=lambda z: z["max_abs_err"])
        c = {
            **header,
            **{k: r.get(k) for k in fields},
            "n": len(rs),
            "blocks": [q["block_index"] for q in rs],
            "max_abs_err": worst["max_abs_err"],
            "worst_block": worst["block_index"],
            "worst_bij": worst["worst_index_bij"],
            "max_rms": s["rms_abs_err"]["maximum"],
            "pooled_rms": pooled_rms(rs),
            "peak_rss_mib": s["peak_rss_mib"]["maximum"],
        }
        for t in ["server_ms", "client_ms", "local_total_ms"]:
            for f, v in s[t].items():
                if f != "n":
                    c[t + "_" + f] = v
        for t in (
            "encode_ms",
            "decode_ms",
            "ks_ms",
            "ppmm_ms",
            "alignment_ms",
            "edge_ks_ms",
            "product_ks_ms",
            "mask_ms",
            "broadcast_ms",
            "conversion_ms",
            "stage1_merge_ms",
            "stage2_tail_ms",
        ):
            if t in s:
                c[t + "_median"] = s[t]["median"]
        cells.append(c)
        server = c["server_ms_median"]
        pp = c["ppmm_ms_median"]
        ks = c["ks_ms_median"]
        if p != "chain16":
            terms.append(
                dict(
                    **header,
                    n=len(rs),
                    packs=r["pack_schedule"],
                    server_med_ms=server,
                    ppmm_med_ms=pp,
                    switch_med_ms=ks,
                    ppmm_percent=100 * pp / server,
                    switch_percent=100 * ks / server,
                    other_percent=100 * (server - pp - ks) / server,
                    median_of_per_call_residual_ms=median(q["residual_ms"] for q in rs),
                    medians_residual_ms=server - pp - ks,
                )
            )
        else:
            stages.append(
                {
                    **header,
                    **{
                        k: c.get(k)
                        for k in (
                            "n",
                            "server_ms_median",
                            "client_ms_median",
                            "local_total_ms_median",
                            "ppmm_ms_median",
                            "product_ks_ms_median",
                            "conversion_ms_median",
                            "edge_ks_ms_median",
                            "mask_ms_median",
                            "broadcast_ms_median",
                            "max_abs_err",
                            "max_rms",
                            "evk_bytes",
                            "ks_evkmac",
                        )
                    },
                    "masks": r["mask_products"],
                    "rotations": r["edge_rotations"],
                    "counts_per_pack": r["pack_schedule"],
                    "other_ex_edges_median_ms": median(x["other_ex_edge_ms"] for x in rs),
                }
            )
    pairs = []
    pairgroups = defaultdict(list)
    for (p, b), group in by.items():
        base = "2" if p == "chain16" else "early" if p == "stage8" else "U"
        if series.startswith("C1"):
            contrasts = [(m + "-client", m + "-server") for m in "UXY"]
        else:
            contrasts = [(base, m) for m in group if m != base]
            if p == "c8":
                contrasts += [("joint", "pair")]
            if p == "c48":
                contrasts += [("B", "A"), ("B", "C"), ("B", "U")]
        for label, other in contrasts:
            if label not in group or other not in group:
                continue
            a, v = group[label], group[other]
            for k in [
                "N",
                "d",
                "h",
                "block_index",
                "input_sha256",
                "Q",
                "P",
                "scale_in",
                "contract",
                "entries_checked",
            ]:
                check(a[k] == v[k], f"invalid comparison {series} {p} {b} {label} {other} {k}")
            one = dict(
                series=series,
                point=p,
                reference=label,
                comparator=other,
                block=b,
                input_sha256=a["input_sha256"],
                all_methods_available=a["whole_block_complete"],
                ref_order=a["order"],
                other_order=v["order"],
                reference_record=a["raw_path"],
                other_record=v["raw_path"],
            )
            for metric in ("server_ms", "local_total_ms", "client_ms"):
                one[metric + "_ref"] = a[metric]
                one[metric + "_other"] = v[metric]
                one[metric + "_ratio"] = v[metric] / a[metric]
                one[metric + "_delta"] = v[metric] - a[metric]
                one[metric + "_saved_percent"] = 100 * (1 - a[metric] / v[metric])
            pairs.append(one)
            pairgroups[p, label, other].append(one)
    ratios = []
    for (p, ref, compare), ps in pairgroups.items():
        for metric in ("server_ms", "local_total_ms", "client_ms"):
            for typ in ["ratio", "delta", "saved_percent"]:
                values = [v[metric + "_" + typ] for v in ps]
                ratios.append(
                    dict(
                        series=series,
                        point=p,
                        reference=ref,
                        comparator=compare,
                        metric=metric,
                        stat=typ,
                        **describe(values),
                        blocks=[v["block"] for v in ps],
                    )
                )
    table(path / "statistics.csv", stats)
    table(path / "paired_trials.csv", pairs)
    table(path / "paired_statistics.csv", ratios)
    table(path / "summary.csv", cells)
    table(path / "components.csv", terms)
    if stages:
        table(path / "chain_stages.csv", stages)
    save(
        path / "reduced.json",
        dict(cells=cells, stats=stats, ratios=ratios, components=terms, chains=stages),
    )
    return cells, ratios, terms, stages
