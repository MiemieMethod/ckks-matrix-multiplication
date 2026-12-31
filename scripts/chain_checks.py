"""Reproduce the finite-precision checks with exact rational arithmetic.
The constants describe the measured four-factor tree. These bounds are
conditional on the recorded scales, input ranges and coefficient limits.
"""

from fractions import Fraction as Rat
import math
from layout import check, table, out
from records import processes

N = 16384
D = 2**56
q = [2**60 + 1 - 32768 * c for c in (5, 8, 248, 440)]
P = 2**60 + 1 - 32768 * 3
C = N * (N + 1) // 2
mask = Rat(q[2] * q[3], D)
child = Rat(D * D, q[3])
root = Rat(D * D, q[1])
qin = lambda l: math.prod(q[:l])


def mu(l):
    return Rat(48 * N * N * sum(q[:l]), 2 * P)


def sw(l, k):
    z = k * ((N + 2) * mu(l) + (N**3 + N**2) // 2) + (k - 1) * mu(l) + (q[l - 1] + 1) * C
    return z / (D * D)


def model(meth):
    k, jmax, n4, n2, leaf_ct = {
        "1": (4, 2, 22, 23, 128),
        "2": (2, 2, 18, 23, 128),
        "LHJ-chain": (1, 0, 64, 64, 256),
    }[meth]
    e0 = Rat(97 * N, 2 * D)
    e1 = 64 * (e0 / 4 + e0**2) + sw(4, k)
    # In the full-width case the encoding is exactly a rounded scalar polynomial.
    md = (N if jmax else 1) / (2 * mask)
    x = md * (1 + e1) + Rat(C, D)
    eps = (mu(2) + C) / D
    b = [e1 + 2**j * x + (2**j - 1) * eps for j in range(jmax + 1)]
    e2 = 64 * (2 * b[-1] + b[-1] ** 2) + sw(2, k)
    check(e2 < Rat(1, 8192), "root error bound")
    if jmax:
        check(e2 < Rat(743, 10**7), "grouped chain bound")
    vals = {
        "leaf": (4, Rat(D), Rat(1, 8), e0),
        "child": (3, child, 1, e1),
        "pre": (3, child * mask, 1, e1 + md * (1 + e1)),
        **{"b" + str(i): (2, Rat(D), 1, v) for i, v in enumerate(b)},
        "root": (1, root, 64, e2),
    }
    stages = []
    for name, (l, scale, limit, error) in vals.items():
        before = 2 * scale * (limit + error)
        check(before < qin(l), "finite precision/no wrap")
        stages.append(
            dict(
                method=meth,
                stage=name,
                level=l,
                scale_exact=str(scale),
                scale=float(scale),
                modulus_product=qin(l),
                magnitude=float(limit),
                conditional_error=float(error),
                error_exact=str(error),
                twice_scaled_bound_over_modulus=float(before / qin(l)),
                no_wrap=True,
            )
        )
    return stages, dict(
        method=meth,
        k=k,
        keys_L4=n4,
        keys_L2=n2,
        input_count=leaf_ct,
        mask_scale_exact=str(mask),
        mask_scale_logged=round(mask),
        mask_encoding_bound=float(md),
        switching_child_bound=float(sw(4, k)),
        switching_root_bound=float(sw(2, k)),
        mask_level=3,
        root_bound=float(e2),
        threshold=2**-13,
        assumption="each key and encryption error coefficient has absolute value <=48, exact rounding, |inputs|<=1/8",
    )


def check_runs(series):
    rootdir = out / series
    seen = []
    reconciled = []
    for j, meta, pair in processes(series):
        if j["point"] != "chain16":
            continue
        meth = j["method"]
        stages, params = model(meth)
        for idx, r in enumerate(pair):
            ref = meta["path"] + "#L" + str(meta["first_line"] + idx)
            a, b = r["rms_abs_err"], r["errors"]["root"]["rms_abs_error"]
            mx, ms = r["max_abs_err"], r["errors"]["root"]["max_abs_error"]
            check(
                all(math.isfinite(v) and v >= 0 for v in (a, b, mx, ms))
                and mx == ms
                and math.isclose(a, b, rel_tol=1e-13, abs_tol=0.0),
                "root reconciliation",
            )
            # The bit patterns of nonnegative finite binary64 values are monotonically ordered.
            import struct

            bits = lambda v: struct.unpack(">Q", struct.pack(">d", v or 0.0))[0]
            reconciled.append(
                dict(
                    raw_file=ref,
                    series=series,
                    method=meth,
                    block=r["block"],
                    warmup=r["warmup"],
                    dense_max=mx,
                    slot_max=ms,
                    exact_max=mx == ms,
                    dense_rms=a,
                    slot_rms=b,
                    absolute_difference=abs(a - b),
                    ulp_distance=abs(bits(a) - bits(b)),
                    relative_difference=abs(a - b) / max(a, b) if max(a, b) else 0.0,
                    rms_relative_tolerance=1e-13,
                    passed=True,
                )
            )
            check(r["Q"] == q and r["P"] == P and r["mask_scale"] == round(mask), "prime or scale")
            check(
                r["input_max_modulus"] <= 1 / 8
                and r["encryption_error_max"] <= 48
                and r["key_error_max"] <= 48,
                "conditional inputs",
            )
            check(
                (r["keys_level4"], r["keys_level2"], r["in_ct_count"])
                == (params["keys_L4"], params["keys_L2"], params["input_count"]),
                "payload",
            )
            check(
                r["scale_reset_max_relative"] < 8 * 2**-63 and r["min_encoding_margin"] > 0,
                "encoding margin",
            )
            for stage in stages:
                name = stage["stage"]
                aliases = {"child": ["AB", "CD"], "root": ["root"], "leaf": ["leaf"]}.get(
                    name, [name]
                )
                for tag in aliases:
                    state = r["states"][tag]
                    check(
                        state["level"] == stage["level"]
                        and math.isclose(state["scale"], stage["scale"], rel_tol=1e-15),
                        "scale mismatch",
                    )
                scope = {"child": ["AB", "CD"], "leaf": ["A", "B", "C", "D"], "root": ["root"]}.get(
                    name, ["left_" + name, "right_" + name]
                )
                observed = max(r["errors"][s]["max_abs_error"] for s in scope)
                if name in ("child", "root"):
                    scope_type = "designated"
                else:
                    scope_type = "physical"
                check(observed <= stage["conditional_error"], "conditional bound " + name)
                state0 = r["states"][aliases[0]]
                seen.append(
                    dict(
                        series=series,
                        method=meth,
                        block=r["block"],
                        warmup=r["warmup"],
                        stage=name,
                        level=stage["level"],
                        raw_file=ref,
                        raw_row=meta["first_line"] + idx,
                        state_names=aliases,
                        error_scopes=scope,
                        active_primes=q[: stage["level"]],
                        auxiliary_prime=P,
                        observed_scale=state0["scale"],
                        target_scale_exact=stage["scale_exact"],
                        modulus_product=stage["modulus_product"],
                        twice_scaled_bound_over_modulus=stage["twice_scaled_bound_over_modulus"],
                        scope=scope_type,
                        max_abs=observed,
                        conditional_bound=stage["conditional_error"],
                        ratio=observed / stage["conditional_error"],
                        key_coefficient_max=r["key_error_max"],
                        encryption_coefficient_max=r["encryption_error_max"],
                        min_encoding_margin=r["min_encoding_margin"],
                        scale_reset_max_relative=r["scale_reset_max_relative"],
                        passed=True,
                    )
                )
    if seen:
        rootdir.mkdir(parents=True, exist_ok=True)
        table(rootdir / "chain_checks.csv", seen)
        table(rootdir / "chain_rms_comparison.csv", reconciled)
        print(
            series,
            "root reconciliations",
            len(reconciled),
            "different RMS",
            sum(r["ulp_distance"] != 0 for r in reconciled),
            "largest ULP distance",
            max(r["ulp_distance"] for r in reconciled),
            "largest relative difference",
            max(r["relative_difference"] for r in reconciled),
        )
        print(series, len(seen), "stage checks incl. warmup")


if __name__ == "__main__":
    p = out / "math"
    p.mkdir(parents=True, exist_ok=True)
    a = []
    b = []
    for m in ("1", "2", "LHJ-chain"):
        series, details = model(m)
        a += series
        b.append(details)
        print(m, details["root_bound"], max(x["twice_scaled_bound_over_modulus"] for x in series))
    table(p / "chain_bounds.csv", a)
    table(p / "chain_conditions.csv", b)
    check_runs("C3")
