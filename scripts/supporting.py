"""Resource accounting, accuracy summaries and three supplementary comparisons."""

from collections import defaultdict
from statistics import median
from layout import out, table, check
from paper_tables import COMPLEX, REAL, METRICS, gl
from records import record


def resources(series, rows, results):
    cells = results[0]
    groups = defaultdict(list)
    for row in rows:
        groups[row["point"], row["method_id"]].append(row)
    parms, errors, rss = [], [], []
    for r in cells:
        p, m = r["point"], r["method"]
        group = groups[p, m]
        z = group[0]
        fields = "series point method N d h contract C_native m k K r_pack B pack_schedule Q P primes_bits scale_bits".split()
        item = {k: r[k] for k in fields}
        event = record(z["raw_path"])
        for key in (
            "scale_in",
            "scale_out",
            "mask_scale",
            "ppmm_kernel",
            "right_mapping",
            "right_preordered",
            "key_residency",
            "ct_left",
            "ct_right",
            "ct_out",
            "evk_bytes",
            "input_bytes",
            "output_bytes",
            "ks_evkmac",
            "ppmm_ops",
        ):
            item[key] = z.get(key)
        item["example"] = z["raw_path"]
        item["physical_ring_rank"] = z.get("poly_rank", z.get("ks_ring_rank", z["N"]))
        item["input_level"] = len(event["Q"])
        if "level_out" in event:
            item["output_level"] = event["level_out"]
            item["output_level_origin"] = "logged"
        else:
            check(p != "chain16" and len(event["Q"]) == 3, "single rescale expected")
            item["output_level"] = len(event["Q"]) - 1
            item["output_level_origin"] = "derived after single rescale"
        for key in ("right_mapping", "scale_in", "scale_out", "mask_scale"):
            check(len({str(q.get(key)) for q in group}) == 1, "unstable layout " + key)
        parms.append(item)
        identity = {"series": series, "point": p, "method": m, "n": len(group)}
        errors.append(
            dict(
                **identity,
                scale_bits=r["scale_bits"],
                observations=sum(d["entries_checked"] for d in group),
                maximum=r["max_abs_err"],
                max_run_rms=r["max_rms"],
                pooled_rms=r["pooled_rms"],
                worst_block=r["worst_block"],
                worst_index=r["worst_bij"],
                threshold=event["max_abs_err_limit"],
                passed=all(d["gate_pass"] for d in group)
            )
        )
        rss.append(
            dict(
                **identity,
                evk_bytes=r["evk_bytes"],
                ct_left=r["ct_left"],
                ct_right=r["ct_right"],
                ct_out=r["ct_out"],
                input_bytes=r["input_bytes"],
                output_bytes=r["output_bytes"],
                wire_bytes=r["wire_payload_bytes"],
                max_worker_rss_mib=r["peak_rss_mib"],
                max_monitored_rss_kib=max(x["process_peak_kib"] for x in group)
            )
        )
    table(out / series / "parameters_by_cell.csv", parms)
    table(out / series / "accuracy.csv", errors)
    table(out / series / "resources.csv", rss)


def control_checks(primary, entry):
    by = {(r["point"], r["method_id"], r["block_index"]): r for r in primary}
    observed = []
    for p, other in [
        ("c48", "X"),
        ("c64", "X"),
        ("z64", "X"),
        ("c4", "fixed"),
        ("c8", "joint"),
        ("r4", "fixed"),
    ]:
        for i in range(20):
            a, b = by[p, "U", i], by[p, other, i]
            fields = [
                "input_sha256",
                "encrypted_input_sha256",
                "ciphertext_sha256",
                "max_abs_err",
                "rms_abs_err",
                "ppmm_ops",
                "ks_evkmac",
            ]
            check(all(a[k] == b[k] for k in fields), "same-kernel control")
            observed.append(
                dict(
                    point=p,
                    block=i,
                    reference="U",
                    control=other,
                    reference_evk_bytes=a["evk_bytes"],
                    control_evk_bytes=b["evk_bytes"],
                    fields_equal=True,
                    reference_source=a["raw_path"],
                    control_source=b["raw_path"],
                )
            )
    table(out / "controls/matched_paths.csv", observed)
    ablation = []
    for m in ("late", "early"):
        g = [by["stage8", m, i] for i in range(20)]
        first, second = (92 if m == "late" else 46), 16
        check(
            all(
                (r["stage1_evkmac"], r["stage2_evkmac"]) == (first, second)
                and "classical" in r["ppmm_kernel"]
                for r in g
            ),
            "classical control",
        )
        ablation.append(
            dict(
                schedule=m,
                blocks=len(g),
                kernel=g[0]["ppmm_kernel"],
                stage1=first,
                stage2=second,
                total=first + second,
                median_server_ms=median(r["server_ms"] for r in g),
                median_product_ms=median(r["ppmm_ms"] for r in g),
                median_switch_ms=median(r["ks_ms"] for r in g),
                median_paired_late_over_early=median(
                    by["stage8", "late", i]["server_ms"] / by["stage8", "early", i]["server_ms"]
                    for i in range(20)
                ),
            )
        )
    table(out / "controls/shared_ks.csv", ablation)
    table(out / "controls/shared_trials.csv", [r for r in primary if r["point"] == "stage8"])
    by = {(r["point"], r["method_id"], r["block_index"]): r for r in entry}
    alignment = []
    for p in ("c8", "c64"):
        for m in "UXY":
            a = [by[p, m + "-client", i] for i in range(5)]
            b = [by[p, m + "-server", i] for i in range(5)]
            row = dict(
                point=p,
                method=m,
                n=5,
                client_entry_MAC=a[0]["ks_evkmac"],
                server_entry_MAC=b[0]["ks_evkmac"],
                alignment_ms=median(t["alignment_ms"] for t in b),
            )
            for k in (
                "prealignment_rotations",
                "prealignment_CMT",
                "additional_keys_vs_product",
                "additional_levels",
                "out_ct_count",
                "evk_bytes",
                "right_mapping",
            ):
                row[k] = b[0].get(k)
            for metric in METRICS:
                row[metric + "_client_entry"] = median(t[metric] for t in a)
                row[metric + "_server_entry"] = median(t[metric] for t in b)
                row[metric + "_server_over_client"] = median(
                    t[metric] / s[metric] for s, t in zip(a, b, strict=True)
                )
            alignment.append(row)
    table(out / "controls/alignment.csv", alignment)


def park(rows):
    by = defaultdict(dict)
    for r in rows:
        p = r["point"]
        check(r["N"] == 8192 and r["method_id"] not in by[p], "one five-way block only")
        by[p][r["method_id"]] = r
    results = []
    for p in COMPLEX + REAL:
        if p not in by:
            continue
        methods = by[p]
        check(set(methods) == {"U", "X", "Y", gl(p), "Park25"}, "complete Park25 panel")
        z = methods["Park25"]
        results.append(
            dict(
                series=z["series"],
                block=z["block_index"],
                point=p,
                N=z["N"],
                d=z["d"],
                h=z["h"],
                contract=z["contract"],
                **{
                    label + "_server_s": methods[name]["server_ms"] / 1000
                    for label, name in [
                        ("ours", "U"),
                        ("LHJ26", "X"),
                        ("SinC", "Y"),
                        ("GL26", gl(p)),
                        ("Park25", "Park25"),
                    ]
                },
                GL_variant=gl(p),
                park25_evk_bytes=z["evk_bytes"],
                park25_peak_gib=z["process_peak_kib"] / 2**20,
                park25_max_error=z["max_abs_err"],
                park25_worker_cap_s=z["limit_s"],
                source=z["raw_path"]
            )
        )
    check(len(results) == 16 and len(rows) == 80, "Park25 scope")
    table(out / "controls/park25.csv", results)


def sensitivity(primary):
    z = {(r["point"], r["method_id"], r["block_index"]): r for r in primary}
    records = []
    for p in COMPLEX + REAL:
        for m in ("X", "Y", gl(p)):
            for k in ("server_ms", "local_total_ms"):
                a = [z[p, m, i][k] / z[p, "U", i][k] for i in range(20)]
                values = [median(a[j : j + 5]) for j in range(0, 20, 5)]
                records.append(
                    dict(
                        point=p,
                        comparator=m,
                        metric=k,
                        all_twenty=median(a),
                        first_five=values[0],
                        absolute_shift_percent=abs(100 * (median(a) / values[0] - 1)),
                        changed_side=(median(a) - 1) * (values[0] - 1) < 0,
                        four_windows=values,
                        window_crossing=min(values) < 1 < max(values),
                    )
                )
    table(out / "controls/sensitivity.csv", records)
    for k in ("server_ms", "local_total_ms"):
        sub = [r for r in records if r["metric"] == k]
        check(len(sub) == 57, "sensitivity coverage")
        print(
            k,
            "first five to all blocks, median and max absolute shift (%)",
            round(median(r["absolute_shift_percent"] for r in sub), 2),
            round(max(r["absolute_shift_percent"] for r in sub), 2),
        )
