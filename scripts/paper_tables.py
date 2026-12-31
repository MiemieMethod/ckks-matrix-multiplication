"""Build machine-readable tables and matching TeX rows from the raw observations."""

from layout import check, save, table, out

COMPLEX = ("c1", "c2", "c4", "c8", "c12", "c16", "c32", "c48", "c64", "b3", "z8", "z64")
REAL = ("gpt12", "r4", "r8", "r16", "gl1", "gl4", "gl16")
METRICS = ("server_ms", "client_ms", "local_total_ms")


def gl(point):
    return "GL26" if point.startswith("gl") else "GL26-Std"


def seconds(ms):
    return f"{ms/1000:.3f}"


def bold(text, enabled):
    return r"\textbf{" + text + "}" if enabled else text


def best(times):
    return [bold(seconds(x), x == min(times)) for x in times]


def emit(label, fields, printed):
    folder = out / "tables"

    def clean(value):
        s = str(value)
        if s == r"$\mathbb{C}$":
            return "C"
        if s == r"$\mathbb{R}$":
            return "R"
        if s == "---":
            return ""
        if s.startswith(r"\textbf{"):
            s = s[8:-1]
        return (
            s.strip("$")
            .replace(r"\times 10^{-12}", "e-12")
            .replace(r"~\cite{lhj26}", "")
            .replace(r"\%", "%")
        )

    table(
        folder / f"table{label}.csv",
        [dict(zip(fields, map(clean, row), strict=True)) for row in printed],
    )
    lines = [" & ".join(map(str, row)) + r" \\" for row in printed]
    (folder / f"table{label}.tex").write_text(
        "\n".join(lines) + "\n", encoding="utf8", newline="\n"
    )
    return len(printed)


def generate(results):
    cells, ratios, components, chains = results
    index = {(r["point"], r["method"]): r for r in cells}
    paired = {
        (r["point"], r["reference"], r["comparator"], r["metric"]): r["median"]
        for r in ratios
        if r["stat"] == "ratio"
    }

    def server(p, m):
        return index[p, m]["server_ms_median"]

    def ratio(p, m):
        return paired[p, "U", m, "server_ms"]

    rows = {"1": [], "5a": [], "5b": [], "6": [], "7": []}
    comparisons = []
    partial = []
    narrow = []
    boundary = []
    for p in COMPLEX + REAL:
        u = index[p, "U"]
        N, d, h = u["N"], u["d"], u["h"]
        capacity = N // (2 * d)
        check(capacity == u["C_native"], "capacity")
        ours = u["m"], u["k"], u["K"]
        primaries = ["X", "Y", gl(p), "U"]
        ratios = [ratio(p, m) for m in primaries[:-1]]
        s = [server(p, m) for m in primaries]
        t = [index[p, m]["local_total_ms_median"] for m in primaries]
        if h < capacity:
            partial.append((s[-1] == min(s), t[-1] == min(t)))
            if u["m"] < d:
                narrow.extend(ratios)
        if u["m"] == d:
            boundary.append([p, ratios[0]])
        for m in primaries:
            comparisons.append(
                dict(
                    point=p,
                    N=N,
                    d=d,
                    h=h,
                    method=m,
                    partial=h < capacity,
                    outer_width=u["m"],
                    n=index[p, m]["n"],
                    median_server_ms=server(p, m),
                    median_local_total_ms=index[p, m]["local_total_ms_median"],
                    server_ratio=ratio(p, m) if m != "U" else 1,
                    local_total_ratio=paired[p, "U", m, "local_total_ms"] if m != "U" else 1,
                )
            )
        field = r"$\mathbb{C}$" if p in COMPLEX else r"$\mathbb{R}$"
        rows["1"].append([field, N, d, h, *best(s), *[f"{x:.3f}" for x in ratios]])
        others = primaries if p in COMPLEX else ["X", "X-RC", "Y", "Y-RC", gl(p), "U"]
        rows["5a" if p in COMPLEX else "5b"].append(
            [N, d, h, capacity, "$({},{},{})$".format(*ours), *best([server(p, m) for m in others])]
        )
    check(len(partial) == 16 and all(x and y for x, y in partial), "partial workload ranking")
    check(len(narrow) == 45 and len(boundary) == 3, "outer width classification")
    table(out / "tables/paired_comparisons.csv", comparisons)
    terms = {(r["point"], r["method"]): r for r in components}
    for p, m in [("c48", m) for m in ("A", "B", "C", "U", "X")] + [
        ("gl1", "U1"),
        ("gl1", "U"),
        ("gl4", "U"),
        ("gl16", "U"),
    ]:
        r = terms[p, m]
        packs = r["packs"]
        c = index[p, m]
        values = [f"{z['h']} of {z['B']}" for z in packs] + ["---"] * (3 - len(packs))
        check(sum(z["h"] for z in packs) == c["h"] and len(values) == 3, "pack coverage")
        label = (
            (r"LHJ26~\cite{lhj26}" if m == "X" else "Ours")
            if p == "c48"
            else ("Ours (one channel)" if m == "U1" else "Ours (two channels)")
        )
        rivals = ("A", "B", "C", "U", "X") if p == "c48" else ("U1", "U") if p == "gl1" else (m,)
        fastest = len(rivals) > 1 and server(p, m) == min(server(p, x) for x in rivals)
        rows["6"].append(
            [
                label,
                c["h"],
                packs[0]["m"],
                *values,
                bold(seconds(r["server_med_ms"]), fastest),
                f"{r['ppmm_percent']:.1f}" + r"\%",
                f"{r['switch_percent']:.1f}" + r"\%",
            ]
        )
    labels = {
        "1": "Ours (two packs of 8)",
        "2": "Ours (one pack of 16)",
        "LHJ-chain": r"Full-width LHJ26~\cite{lhj26}",
    }
    times = [best([index["chain16", m][metric + "_median"] for m in labels]) for metric in METRICS]
    for i, m in enumerate(labels):
        c = index["chain16", m]
        digits, exp = f"{c['max_abs_err']:.2e}".split("e")
        rows["7"].append(
            [
                labels[m],
                c["m"],
                *[col[i] for col in times],
                "$" + digits + r"\times 10^{" + str(int(exp)) + "}$",
            ]
        )
    headers = {
        "1": "field N d h LHJ26_s SinC_s GL26_s ours_s LHJ26_paired SinC_paired GL26_paired",
        "5a": "N d h capacity layout LHJ26_s SinC_s GL26-Std_s ours_s",
        "5b": "N d h capacity layout LHJ26_s L-RC_s SinC_s S-RC_s GL26_s ours_s",
        "6": "method pairs m pack_1 pack_2 pack_3 server_s PPMM_percent switching_percent",
        "7": "method m server_s client_s local_total_s maximum_output_error",
    }
    counts = {k: emit(k, headers[k].split(), v) for k, v in rows.items()}
    check(list(counts.values()) == [19, 12, 7, 9, 3], "paper row counts")
    report = dict(
        rows=counts,
        workloads=len(rows["1"]),
        partial=len(partial),
        lowest_partial_server=sum(pair[0] for pair in partial),
        lowest_partial_local_total=sum(pair[1] for pair in partial),
        narrower_workloads=len(narrow) // 3,
        paired_server_ratio_range=[min(narrow), max(narrow)],
        full_width_LHJ26_ratio=boundary,
        maximum_single_error=max(c["max_abs_err"] for c in cells if c["point"] != "chain16"),
        maximum_chain_error=max(c["max_abs_err"] for c in cells if c["point"] == "chain16"),
    )
    save(out / "tables/findings.json", report)
    print(
        f"Paper tables   {sum(counts.values())} rows, {len(partial)} partial workloads, {len(narrow)} paired estimates in [{min(narrow):.3f}, {max(narrow):.3f}]"
    )
    return rows
