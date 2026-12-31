"""Independent exact small-slot checks of (3)-(7) and optimization DP.
Only integral real and imaginary components below 2**53 occur here.
No ciphertext or performance observation is generated.
"""

import itertools as it, csv, json
from pathlib import Path

out = Path(__file__).resolve().parents[1] / "build/replay/math"
out.mkdir(exist_ok=True, parents=True)


def save(name, rows):
    with open(out / name, "w", encoding="utf8", newline="") as fp:
        w = csv.DictWriter(fp, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def make(kind, d, b, left, real):
    def entry(i, j):
        a = 1 + i * d + j + b * d * d
        if kind == "numbered":
            re = a
            im = 0 if real or b == 0 else (1 if left else -1) * (a % 7 - 3)
        if kind == "identity_asymmetric":
            if left:
                return int(i == j)
            re = 3 + 2 * i - 7 * j + 2 * b
            im = 0 if real else i - 4 * j + b
        if kind == "sparse":
            y = (2 * i + j + b + int(left)) % 3
            if y == 2:
                return 0
            re = (-1) ** (i + j + b + int(left)) * (i + 3 * j + 1)
            im = 0 if real else (i + 2 * j - 1) * (-1) ** (j + int(left))
        return complex(re, im)

    return [[entry(i, j) for j in range(d)] for i in range(d)]


def test(params, real, kind):
    N, m, u, k = params
    n = N // 2
    d = m * u
    r = u // (2 if real else 1)
    S = n // m
    V = r * u * k
    K = (u + k - 1) // k
    B = S // V
    assert B >= 1
    # Numbered and sparse cases use full capacity, identity keeps a spare block where possible.
    h = max(1, B - 1) if kind == "identity_asymmetric" else B
    a, b = ([make(kind, d, x, l, real) for x in range(h)] for l in [True, False])
    C = [
        [[sum(a[s][i][p] * b[s][p][j] for p in range(d)) for j in range(d)] for i in range(d)]
        for s in range(h)
    ]

    def pos(I, s, w, i, j):
        return I * S + s * V + w + k * i + k * r * j

    def inv(x):
        I, y = divmod(x, S)
        s, z = divmod(y, V)
        t, w = divmod(z, k)
        j, i = divmod(t, r)
        return I, s, w, i, j

    used = set()
    for tup in it.product(range(m), range(h), range(k), range(r), range(u)):
        x = pos(*tup)
        assert 0 <= x < n and x not in used and inv(x) == tup
        used.add(x)
    assert used == {x for x in range(n) if x % S < h * V}
    left = {}
    right = {}
    padding = 0
    empty = 0
    for g, t in it.product(range(K), range(m)):
        L = [0] * n
        R = [0] * n
        for I, s, w, i, j in it.product(range(m), range(h), range(k), range(r), range(u)):
            x = pos(I, s, w, i, j)
            p = g * m * k + ((I + t) % m) * k + w
            q = g * m * k + ((I - t) % m) * k + w
            if p < d:
                L[x] = a[s][I * u + i][p]
                if real:
                    L[x] += 1j * a[s][I * u + i + r][p]
            if q < d:
                R[x] = b[s][q][I * u + j]
        left[g, t] = L
        right[g, t] = R
        for x in range(n):
            I, s, w, i, j = inv(x)
            if x not in used:
                assert L[x] == R[x] == 0
                empty += 2
                continue
            for l, y in [(True, L[x]), (False, R[x])]:
                p = (m * g + (I + (t if l else -t)) % m) * k + w
                if p >= d:
                    assert y == 0
                    padding += 1
                elif l:
                    assert y == (a[s][I * u + i][p] + (1j * a[s][I * u + i + r][p] if real else 0))
                else:
                    assert y == b[s][p][I * u + j] and (not real or y.imag == 0)
    checked = set()
    anchors = 0
    maxcomponent = 0
    for t in range(m):
        # Construct physical Z first, then rotate it. Only designated outputs are prescribed.
        Z = [
            sum(
                left[g, l][x] * right[g, (t - l) % m][(x + t * S) % n]
                for g in range(K)
                for l in range(m)
            )
            for x in range(n)
        ]
        Ct = [sum(Z[(x + w) % n] for w in range(k)) for x in range(n)]
        for I, s, i, j in it.product(range(m), range(h), range(r), range(u)):
            x = pos(I, s, 0, i, j)
            J = (I + t) % m
            row = I * u + i
            col = J * u + j
            pset = []
            anchors += 1
            for w in range(k):
                assert inv(x + w) == (I, s, w, i, j) and inv((x + w + t * S) % n) == (J, s, w, i, j)
                for g, l in it.product(range(K), range(m)):
                    right_id = (t - l) % m
                    p = g * m * k + ((I + l) % m) * k + w
                    assert p == g * m * k + ((J - right_id) % m) * k + w
                    if p < d:
                        pset.append(p)
                    else:
                        assert left[g, l][x + w] == right[g, right_id][(x + w + t * S) % n] == 0
            assert sorted(pset) == list(range(d))
            want = C[s][row][col] + (1j * C[s][row + r][col] if real else 0)
            assert Ct[x] == want and Ct[x].real == want.real and Ct[x].imag == want.imag
            maxcomponent = max(maxcomponent, abs(want.real), abs(want.imag))
            for y in [row, row + r] if real else [row]:
                assert (s, y, col) not in checked
                checked.add((s, y, col))
    assert len(checked) == h * d * d and maxcomponent < 2**53
    assert padding == 2 * m * h * r * u * (K * m * k - d)
    if d == 4 and kind == "numbered":
        assert C[0][0][2] == 110 and C[0][1][2] == 254
    return dict(
        N=N,
        d=d,
        m=m,
        d2=u,
        k=k,
        K=K,
        real_pair=real,
        case=kind,
        capacity=B,
        occupancy=h,
        physical_slots=n,
        active=len(used),
        padded_input_entries=padding,
        unused_input_entries=empty,
        anchors=anchors,
        verified_scalars=len(checked),
        max_component=int(maxcomponent),
        max_error=0,
        passed=True,
    )


def allslots():
    shapes = [(32, 2, 2, 1), (32, 2, 2, 2), (256, 2, 4, 3), (64, 2, 2, 3)]
    rows = [
        test(p, real, k)
        for real in (False, True)
        for p in (shapes[:2] if real else shapes)
        for k in ["numbered", "identity_asymmetric", "sparse"]
    ]
    assert len(rows) == 18
    save("C2.csv", rows)
    return dict(
        cases=len(rows),
        checked=sum(r["verified_scalars"] for r in rows),
        anchors=sum(r["anchors"] for r in rows),
        padding=sum(r["padded_input_entries"] for r in rows),
        unused=sum(r["unused_input_entries"] for r in rows),
        max_error=max(r["max_error"] for r in rows),
    )


def dp():
    # Two independent recurrences over residual demand. One considers all nonempty
    # partial occupancies through the monotone lower envelope. No recourse to the
    # binary rule in producing either optimum. Costs normalized by F(m).
    rows = []
    for u, H in it.product([2**i for i in range(1, 8)], [2**i for i in range(8)]):
        feasible = [(u // k, H // k) for k in range(1, min(u, H) + 1) if u % k == 0]
        for ratio in (4, 5, 7, 8):

            def cost(z):
                return (z // 2) * ratio + (z % 2) * 4

            D = [0]
            E = [0]
            for h in range(1, 201):
                D.append(min(z + min(D[max(0, h - cap) : h]) for z, cap in feasible))
                E.append(min(cost(z) + min(E[max(0, h - cap) : h]) for z, cap in feasible))
                x = (h * u + H - 1) // H
                full, r = divmod(x, u)
                packs = [u] * full + [1 << i for i in range(r.bit_length()) if r & (1 << i)]
                assert all((z, H * z // u) in feasible for z in packs)
                assert sum(H * z // u for z in packs) >= h and sum(z % 2 for z in packs) == x % 2
                assert D[-1] == sum(packs) == x and E[-1] == sum(map(cost, packs)) == cost(x)
                rows.append(
                    dict(
                        d2=u,
                        H=H,
                        h=h,
                        F2_over_F=ratio,
                        binary_groups=x,
                        dp_groups=D[-1],
                        binary_cost=cost(x),
                        dp_cost=E[-1],
                        pack_count=len(packs),
                        passed=True,
                    )
                )
    assert len(rows) == 44800
    save("theorem4.csv", rows)
    return dict(cases=len(rows), comparisons=2 * len(rows), mismatches=0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain mathematical assertions.")
    result = dict(C2=allslots(), theorem4=dp())
    print(json.dumps(result))
    (out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
