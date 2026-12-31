"""Arithmetic and consistency checks for the measured layouts."""

import json, datetime, csv, math
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
out = BASE / "build/replay"


def load(f):
    return json.loads(Path(f).read_text(encoding="utf-8-sig"))


def lines(f):
    return [
        json.loads(l) for l in Path(f).read_text(encoding="utf-8-sig").splitlines() if l.strip()
    ]


def save(f, obj):
    Path(f).parent.mkdir(parents=True, exist_ok=True)
    Path(f).write_text(
        json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )


def cell(v):
    return (
        json.dumps(v, separators=(",", ":"), ensure_ascii=False) if type(v) in (list, dict) else v
    )


def table(f, rows, headers=None):
    Path(f).parent.mkdir(parents=True, exist_ok=True)
    headers = headers or list(dict.fromkeys(k for r in rows for k in r))
    with Path(f).open("w", newline="", encoding="utf8") as fp:
        wr = csv.DictWriter(fp, headers, lineterminator="\n")
        wr.writeheader()
        for r in rows:
            wr.writerow({k: cell(v) for k, v in r.items()})


def same(x, y):
    return math.isclose(float(x), float(y), rel_tol=1e-10, abs_tol=1e-7)


def check(x, why):
    if not x:
        raise ValueError(why)


def parse(t):
    return datetime.datetime.fromisoformat(t.replace("Z", "+00:00"))


def digests(x):
    if type(x) == dict:
        return len(x) > 0 and all(digests(v) for v in x.values())
    if type(x) == list:
        return len(x) > 0 and all(digests(v) for v in x)
    return isinstance(x, str) and len(x) == 64 and set(x) <= set("0123456789abcdef")


def F(d):
    return d**3 if d <= 16 else 7 * F(d // 2)


def Fclassic(m, K):
    return K * 4 * m**3


def Fpair(m, K):
    return (K // 2) * F(2 * m) + (K % 2) * 4 * F(m)


layout = {
    "c1": (8, 8, 1),
    "c2": (8, 4, 2),
    "c4": (16, 4, 1),
    "c8": (16, 2, 2),
    "c12": (32, 2, 1),
    "c16": (32, 2, 1),
    "c32": (32, 1, 2),
    "c48": (64, 1, 1),
    "c64": (64, 1, 1),
    "r4": (32, 4, 1),
    "r8": (32, 2, 2),
    "r16": (64, 2, 1),
    "b3": (32, 2, 2),
    "z8": (64, 2, 2),
    "z64": (256, 1, 1),
    "gl1": (32, 4, 2),
    "gl4": (64, 2, 2),
    "gl16": (128, 1, 2),
    "gpt12": (16, 4, 1),
}


def summary_layout(j, r):
    """Validate the pack geometry, payload counts and ledger for one request."""
    p, method = j["point"], j["method"]
    base = method.removesuffix("-client").removesuffix("-server")
    rc = base in ["X-RC", "Y-RC"]
    gl = base in ("GL26", "GL26-Std", "GLStd40", "GLStd44")
    chain = p == "chain16"
    stage = p == "stage8"
    park = base == "Park25"
    N, d, h, L = r["N"], r["d"], r["h"], len(r["Q"])
    m, k, K = (r.get(x) for x in ["m", "k", "K"])
    rp = r.get("r_pack", 1)
    rank = N * d if gl else N
    detail = []
    s1 = s2 = None
    if chain:
        check(
            (m, k, K) == {"1": (16, 4, 1), "2": (16, 2, 2), "LHJ-chain": (64, 1, 1)}[method],
            "chain geometry",
        )
        count = (h + r["B"] - 1) // r["B"]
        B = r["B"]
        for i in range(count):
            detail.append(dict(m=m, k=k, K=K, h=min(B, h - i * B), B=B, inner=K * m))
        left = right = 2 * count * K * m
        output = count * m
        check(
            r["entries_checked"] == 65536
            and r["mask_products"] == count * 2 * K * m
            and r["edge_rotations"] == (0 if m == 64 else 128),
            "chain conversion counts",
        )
        s1 = 3 * count * (3 * m - 2)
        s2 = 3 * count * (k - 1) * m
        mac = s1 + s2 + r["edge_rotations"]
        mult = count * 10 * (N // m) * Fpair(m, K)
        check(
            [r["states"][tag]["level"] for tag in ("leaf", "AB", "CD", "pre", "b0", "root")]
            == [4, 3, 3, 3, 2, 1],
            "chain levels",
        )
        check(
            r["states"]["b0"]["scale"] == 2**56
            and same(r["mask_scale"], r["Q"][2] * r["Q"][3] / 2**56),
            "chain scales",
        )
        check(
            r["evk_bytes"] == 16 * N * (20 * r["keys_level4"] + 6 * r["keys_level2"]), "chain keys"
        )
        check(
            len(r["evk_sha256"]["4"]) == r["keys_level4"]
            and len(r["evk_sha256"]["2"]) == r["keys_level2"],
            "chain key counts",
        )
        check(
            r["edge_ks_ms"] <= r["conversion_ms"]
            and r["mask_ms"] + r["broadcast_ms"] <= r["conversion_ms"] + 0.0001,
            "nested edge",
        )
        check(same(r["ks_ms"], r["product_ks_ms"] + r["edge_ks_ms"]), "nested switching")
        # The two traversals sum squares in different orders.
        dense_rms = r["rms_abs_err"]
        slot_rms = r["errors"]["root"]["rms_abs_error"]
        check(
            r["errors"]["root"]["max_abs_error"] == r["max_abs_err"]
            and math.isclose(dense_rms, slot_rms, rel_tol=1e-13, abs_tol=0),
            "chain error reconciliation",
        )
        for label, info in r["errors"].items():
            check(
                info["count"] > 0 and 0 <= info["rms_abs_error"] <= info["max_abs_error"] <= 2**-13,
                "bad intermediate " + label,
            )
        for node in ("AB", "CD", "root"):
            check(r["errors"][node]["count"] == 65536, "node denominator")
            check(r["errors"][node + "_full"]["count"] == count * m * N // 2, "full physical scope")
        for side in ["left", "right"]:
            for tag in ["pre", "b0"] if m == 64 else ["pre", "b0", "b1", "b2"]:
                check(
                    r["errors"][side + "_" + tag]["count"] == count * K * m * N // 2,
                    "edge coverage",
                )
        if m == 64:
            check("b1" not in r["states"] and "b2" not in r["states"], "spurious replication")
        else:
            check(r["states"]["b1"]["level"] == r["states"]["b2"]["level"] == 2, "edge level")
        mapping = (
            "cyclic_rows_columns_full_width"
            if m == 64
            else "digit_permutation_left_row_right_column"
        )
    elif gl:
        B = N // (2 * d)
        left = right = output = 1
        mac = 2 if base == "GL26" else 3
        mult = 24 * B * F(d)
        detail = [dict(h=h, B=B, inner=d)]
        check(
            r["evk_bytes"] == 16 * L * (L + 1) * (2 * rank if mac == 2 else rank + N),
            "GL key payload",
        )
        check(r["poly_rank"] == rank and r["ks_big"] == 2, "GL ranks")
        if mac == 3:
            check(
                r["ks_small"] == 1 and r["M"] == {32: 51, 64: 85, 128: 255}[B], "GL-Std capacities"
            )
        M = 17 if mac == 2 else r["M"]
        check(all((q - 1) % (2 * N * M) == 0 for q in r["Q"] + [r["P"]]), "GL splitting")
        mapping = "adjoint_Bstar"
    elif park:
        w = d * (1 if j["real"] else 2)
        B = N // w
        left = right = h * w
        output = N
        mac = 3 * N - 2
        t = min(512, left & -left)
        mult = L * (N // t) ** 2 * (left // t) * 4 * F(t)
        check(r["views_checked"] == (1 if j["real"] else 2), "Park complex reconstruction")
        check(r["evk_bytes"] == 16 * L * (L + 1) * N * N and r["tile"] == t, "Park dimensions")
        detail = [dict(h=h, B=B, inner=t)]
        mapping = "real_diagonal_blocks" if j["real"] else "realified_diagonal_blocks"
    else:
        if base == "U":
            want = layout[p]
        elif base == "U1":
            want = (64, 4, 1)
        elif base in ["pair", "fixed"]:
            want = (32 if p == "r4" else 16, 4, 1)
        elif base in ["joint", "early", "late"]:
            want = (16, 2, 2)
        elif base == "A":
            want = (32, 2, 1)
        elif base in ["B", "C"]:
            want = (32, 1, 2)
        elif rc:
            want = (d // 2, 1, 2)
        else:
            want = (d, 1, 1)
        check((m, k, K) == want, "layout violation " + str((p, base, m, k, K, want)))
        check(rp == (2 if rc or (j["real"] and base in ["U", "fixed"]) else 1), "row packing")
        packs = r.get("g3_packs") or [dict(k=k, K=K, h=h)]
        check(sum(f["h"] for f in packs) == h and len(packs) == r["packs"], "demand")
        if p == "c48" and base in ["A", "B", "C"]:
            check(
                [(f["h"], f["K"]) for f in packs]
                == {"A": [(16, 1)] * 3, "B": [(32, 2), (16, 1)], "C": [(32, 2), (16, 2)]}[base],
                "c48 schedule",
            )
        left = right = output = mult = mac = 0
        if base not in ("Y", "Y-RC"):
            s1 = s2 = 0
        for q in packs:
            ki, Ki = q["k"], q["K"]
            cap = N // (2 * m) if rc else (N // (2 * m)) // ((d // m) ** 2 * ki // rp)
            check(q["h"] <= cap and Ki == (d // m + ki - 1) // ki, "layout capacity")
            detail.append(dict(m=m, h=q["h"], k=ki, K=Ki, B=cap, inner=m * Ki))
            left += m * Ki
            right += m * Ki * (2 if rc else 1)
            output += m * (2 if rc else 1)
            if base == "Y-RC":
                mult += 4 * L * N * F(d) // d
            elif stage:
                mult += L * (N // m) * Fclassic(m, Ki)
            else:
                mult += L * (N // m) * Fpair(m, Ki) * (2 if rc else 1)
            if base == "Y-RC":
                mac += 3 * d - 4
            elif base == "Y":
                mac += 3 * d - 2
            else:
                outer = (3 * m - 2) * (2 if rc or base == "late" else 1)
                inner = (ki - 1) * m
                s1 += outer
                s2 += inner
                mac += outer + inner
        B = detail[0]["B"]
        if stage:
            check(
                r["stage1_evkmac"] == s1
                and r["stage2_evkmac"] == s2
                and (s1, s2) == ((46, 16) if base == "early" else (92, 16)),
                "stage counts",
            )
        if "alignment_ledger" in r:
            add = (m - 1) * K if method.endswith("-server") else 0
            check(
                r["alignment_ledger"]["MAC"] == add
                and r["product_ledger"]["MAC"] == mac
                and r["additional_levels"] == 0,
                "C1 conversion",
            )
            mac += add
        check(
            r["evk_bytes"]
            == 16 * N * L * (L + 1) * sum(r[z] for z in ("keys_G", "keys_P", "keys_R")),
            "key bytes",
        )
        mapping = "interleaved_rows" if base in ["Y", "Y-RC"] else "cyclic_preordered"
        if rc:
            mapping += ";paired_left_rows_split_right_columns"
        if "right_mapping" in r:
            mapping = r["right_mapping"]
    check(r["B"] == B and sum(x["h"] for x in detail) == h, "capacity or demand")
    check(
        mac == r["ks_evkmac"] and mult == r["ppmm_ops"],
        f'operation ledger {p}/{method} expected {mac}/{mult}, got {r["ks_evkmac"]}/{r["ppmm_ops"]}',
    )
    check(r["in_ct_count"] == left + right and r["out_ct_count"] == output, "ct count")
    for x in detail:
        x.update(
            underfill=x["B"] - x["h"],
            padded_terms=0 if x.get("m") is None else x["m"] * x["k"] * x["K"] - d,
        )
    tx_in = (left + right) * 16 * rank * L
    tx_out = output * 16 * rank * (1 if chain else L - 1)
    for key, v in [("input_bytes", tx_in), ("output_bytes", tx_out)]:
        if key in r:
            check(r[key] == v, "payload " + key)
    norm = (
        "coefficient_scaling"
        if park
        else (
            "normalized_trace_folded_into_PPMM"
            if gl
            else "CMT_inverse_width" if base in ["Y", "Y-RC"] else "CKKS_standard"
        )
    )
    return dict(
        pack_schedule=detail,
        d1=m,
        d2=d // m if m else None,
        r_pack=rp if not (gl or park) else None,
        ct_left=left,
        ct_right=right,
        ct_out=output,
        capacity_total=sum(x["B"] for x in detail),
        unused_pairs=sum(x["underfill"] for x in detail),
        C_native=N // (2 * d),
        physical_slots_per_small_ct=N // 2 if not park else None,
        physical_rank=rank,
        physical_slots_per_ct=rank // 2 if not park else None,
        stage1_mac_derived=s1,
        stage2_mac_derived=s2,
        normalization=norm,
        layout_mapping=mapping,
        input_bytes=tx_in,
        output_bytes=tx_out,
        wire_payload_bytes=tx_in + tx_out,
        protocol_switches=mac,
        rank_N_equiv_switches=mac * d if gl else mac,
    )


def normalize(j, r, meta):
    """Reconcile an individual worker event with its scheduled invocation."""
    p = j["point"]
    check(r["pid"] == meta["pid"] and r["cpu"] == 2, "pinning")
    for k in ("N", "d", "h", "block"):
        check(r[k] == j[k], "job mismatch " + k)
    check(r["entries_checked"] == j["checked"] == j["h"] * j["d"] ** 2, "error coverage")
    check(
        r.get("nonfinite_count") == 0
        and r["gate_pass"]
        and 0 <= r["rms_abs_err"] <= r["max_abs_err"] <= j["limit"] == r["max_abs_err_limit"],
        "numerical gate",
    )
    check(
        r["seed"]
        == 202612190101
        + j["block"]
        + ((1000000 if p == "chain16" else -1000) if r["warmup"] else 0),
        "seed",
    )
    for k in ("input_sha256", "ciphertext_sha256", "evk_sha256", "encrypted_input_sha256"):
        check(digests(r.get(k)), "digest " + k)
    check(
        all(
            0 <= idx < n
            for idx, n in zip(r["worst_index_bij"], (j["h"], j["d"], j["d"]), strict=True)
        ),
        "worst element",
    )
    check(
        same(r["client_ms"], r["encode_ms"] + r["decode_ms"])
        and same(r["e2e_ms"], r["server_ms"] + r["client_ms"]),
        "time sum",
    )
    check(r["server_ms"] > 0 and r["client_ms"] > 0 and r["server_cpu_ms"] > 0, "times")
    if "preorder_pack_ms" in r:
        check(
            same(r["decode_ms"], r["from_coeff_ms"] + r["decryption_ms"] + r["output_recon_ms"]),
            "decode phase sum",
        )
        if r["route"] != "GL26-Std":
            check(
                same(r["encode_ms"], r["encryption_ms"] + r["to_coeff_ms"] + r["preorder_pack_ms"]),
                "encode phase sum",
            )
    if p == "gl4" and j["method"] == "GL26" and j["block"] == 0 and not r["warmup"]:
        check(r.get("coefficient_path_equal"), "GL coefficient parity")
    if j["method"] == "GL26":
        check(r.get("max_complex_residual", 0) < 1e-6, "complex residual")
    if p != "chain16":
        check(same(r["scale_out"], r["scale_in"] ** 2 / r["Q"][-1]), "scale")
    if p != "chain16":
        check(
            same(r["server_ms"], r["server_other_ms"] + r["ppmm_ms"] + r["ks_ms"]),
            "server breakdown",
        )
    check(
        parse(meta["before"]["utc"])
        <= parse(r["begin_utc"])
        < parse(r["end_utc"])
        <= parse(meta["end"]),
        "timestamps",
    )
    z = dict(
        machine="W9-WSL2",
        series=meta["series"],
        point=p,
        method_id=j["method"],
        block_index=j["block"],
        warmup=r["warmup"],
        order=j["order"],
        attempt=meta["attempt"],
        raw_path=meta["path"] + "#L" + str(meta["first_line"] + int(not r["warmup"])),
        plan_sha=meta["plan"],
        exe_sha=meta["exe"],
        proc_wall_s=meta["wall_s"],
        rc=meta["rc"],
        threads=meta["observed_threads"][0],
        process_peak_kib=meta["peak_kib"],
        limit_s=meta["timeout_s"],
    )
    z.update(
        {k: v for k, v in r.items() if k not in ["errors", "evk_sha256", "counters", "states"]}
    )
    z["evk_sha256"] = (
        r["evk_sha256"] if isinstance(r["evk_sha256"], str) else "per-level and per-id in raw"
    )
    z.update(summary_layout(j, r))
    z["contract"] = "real" if j["real"] else "complex"
    z.setdefault("L", len(r["Q"]))
    z.setdefault("right_preordered", True)
    z.setdefault("reconstruction_location", "client")
    z.setdefault("key_residency", "per-level" if p == "chain16" else "layout")
    z["local_total_ms"] = r["client_ms"] + r["server_ms"]
    z["direct_difference_ms"] = r["e2e_ms"] - z["local_total_ms"]
    z["direct_wall_difference_ms"] = (
        r["e2e_wall_ms"] - z["local_total_ms"] if "e2e_wall_ms" in r else None
    )
    z["residual_ms"] = r["server_ms"] - r["ks_ms"] - r["ppmm_ms"]
    z["other_ex_edge_ms"] = (
        r["server_ms"]
        - r["ppmm_ms"]
        - r.get("product_ks_ms", r["ks_ms"])
        - r.get("conversion_ms", 0)
    )
    z["peak_less_keys_mib"] = meta["peak_kib"] / 1024 - r["evk_bytes"] / 2**20
    z.setdefault("ppmm_kernel", "classical" if p == "stage8" else "r2_fmm")
    z["primes_bits"] = [q.bit_length() for q in r["Q"] + [r["P"]]]
    z["scale_bits"] = int(math.log2(r["scale_in"]))
    if "counters" in r:
        for k in ("MU", "MD", "NTT", "iNTT", "Fused", "Partial", "RS", "FMM", "MAC"):
            if k in r["counters"]:
                z["count_" + k] = r["counters"][k]
    if p == "chain16":
        z["orbit_rows"] = z["orbit_cols"] = 2 * r["m"]
        z["orbit_inner"] = r["m"] * r["K"]
        z["orbit_limb_count"] = 10 * (r["N"] // r["m"]) * r["packs"]
    return z
