"""Independent encoding identity checks for the short GL26-Std axis.
This uses polynomial division by all proper factors of x^M-1, separately
from the generating code's truncated divisor series. Matrices contain small
integers. No encryption, performance measurement or security claim.
"""

import collections, math, itertools
from layout import check, table, out
from functools import lru_cache


def trim(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def divmod1(a, b):
    a = a[:]
    c = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b):
        j = len(a) - len(b)
        v = a[-1]
        c[j] = v
        for i, z in enumerate(b):
            a[j + i] -= v * z
        trim(a)
    return trim(c), a


@lru_cache(None)
def phi(M):
    a = [-1] + [0] * (M - 1) + [1]
    for d in range(1, M):
        if M % d == 0:
            a, rem = divmod1(a, phi(d))
            check(rem == [0], "monic division")
    return a


def rem(M, e):
    return divmod1([0] * e + [1], phi(M))[1]


def products(ax):
    return itertools.product(*(range(t - 1) for t in ax))


def axis(ax):
    M = math.prod(ax)
    C = math.prod(t - 1 for t in ax)
    check(len(phi(M)) == C + 1, "degree")
    indices = list(products(ax))

    def tensor_col(e):
        polys = [rem(r, e % r) for r in ax]
        return {
            j: math.prod(p[u] for p, u in zip(polys, y))
            for j, y in enumerate(indices)
            if all(u < len(p) and p[u] for p, u in zip(polys, y))
        }

    # Reverse by direct enumeration of exponent residues, then reduce powers mod Phi_M.
    def power_col(y):
        e = next(x for x in range(M) if tuple(x % r for r in ax) == y)
        return {i: d for i, d in enumerate(rem(M, e)) if d}

    fwd = [tensor_col(j) for j in range(C)]
    back = [power_col(u) for u in indices]

    def compose(x, y):
        a = collections.defaultdict(int)
        for i, v in x.items():
            for j, w in y[i].items():
                a[j] += v * w
        return {k: v for k, v in a.items() if v}

    for j in range(C):
        check(
            compose(fwd[j], back) == {j: 1} and compose(back[j], fwd) == {j: 1}, "basis round trip"
        )
    for j in range(M):
        check(
            compose(tensor_col(j), back) == {i: t for i, t in enumerate(rem(M, j)) if t},
            "polynomial evaluation",
        )
    for y, z in zip(indices, reversed(indices)):
        check(all(2 + a + b == r for a, b, r in zip(y, z, ax)), "conjugate order")
    return dict(
        M=M,
        axes=ax,
        capacity=C,
        phi=phi(M),
        basis_vectors_each_way=C,
        identities=2 * C + M,
        all_exponents=M,
        conjugate_lanes=C,
        abs_max_fwd=max(abs(n) for z in fwd for n in z.values()),
        abs_max_back=max(abs(n) for z in back for n in z.values()),
        passed=True,
    )


if __name__ == "__main__":
    rows = [axis(ax) for ax in [(3, 17), (5, 17), (3, 5, 17)]]
    where = out / "math"
    where.mkdir(parents=True, exist_ok=True)
    table(where / "GL_bases.csv", rows)
    print([(v["M"], v["capacity"], v["identities"], v["passed"]) for v in rows])
