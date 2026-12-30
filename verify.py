#!/usr/bin/env python3
"""Exact tests for affine actions on solvable Lie groups.

The mathematical tests require only Python 3.8 or later and its standard
library. If main.tex is present, its reference structure is checked too.

All calculations are exact. The examples test the algebra used in the proof.
They cannot establish a general geometric, topological or density assertion.
"""

import re
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random


def require(test, description):
    if not test:
        raise AssertionError(description)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mv(A, v):
    return tuple(dot(row, v) for row in A)


def mm(A, B):
    columns = tuple(zip(*B))
    return tuple(tuple(dot(row, c) for c in columns) for row in A)


I = ((1, 0), (0, 1))
L = ((2, 1), (1, 1))
Li = ((1, -1), (-1, 2))


def power(n):
    a, b = I, L if n >= 0 else Li
    for _ in range(abs(n)):
        a = mm(a, b)
    return a


# A pair (a,b) represents a+b sqrt(2). A dictionary entry (a,b):c
# represents c exp(a+b sqrt(2)). Multiplication is convolution.
def quadratic(u, v):
    a, b = u
    c, d = v
    return (a * c + 2 * b * d, a * d + b * c)


def monomial(c):
    return {(0, 0): c} if c else {}


def plus(f, g):
    h = Counter(f)
    h.update(g)
    return {e: c for e, c in h.items() if c}


def times(f, g):
    h = Counter()
    for (a, x), (b, y) in product(f.items(), g.items()):
        h[add(a, b)] += x * y
    return {e: c for e, c in h.items() if c}


def dilate(t, h):
    return tuple(
        {add(e, quadratic(t, weight)): c for e, c in f.items()}
        for f, weight in zip(h, ((1, 0), (0, 1), (1, 1)))
    )


def heis(h, k):
    x, y, z = h
    a, b, c = k
    return plus(x, a), plus(y, b), plus(plus(z, c), times(x, b))


def coords(g):
    m, n, p, q, w = g
    return (m, n), tuple(map(monomial, (m, p, q))), w, power(m)


def group_product(g, h):
    m, n, p, q, w = g
    a, b, r, s, u = h
    return m + a, n + b, p + r, q + s + m * r, add(w, mv(power(m), u))


def group_inverse(g):
    m, n, p, q, w = g
    return -m, -n, -p, m * p - q, scale(-1, mv(power(-m), w))


def left_chart(g, point):
    """Section coordinates of (B1) using u=t+v in the function f_g(u)."""
    t, h, z = point
    v, a, w, M = coords(g)
    u = add(t, v)
    return u, heis(dilate(scale(-1, u), a), dilate(scale(-1, v), h)), add(w, mv(M, z))


def semidirect_chart(g, point):
    t, h, z = point
    v, a, w, M = coords(g)
    return add(t, v), heis(a, h), add(w, mv(M, z))


def convert(point):
    t, h, z = point
    return t, dilate(scale(-1, t), h), z


def dense_test():
    """Compare the two coordinate descriptions of the dense-period action in B.7."""
    rng = Random(271828)

    def vector(n):
        return tuple(rng.randrange(-5, 6) for _ in range(n))

    def element():
        return (*vector(4), vector(2))

    unit = (0, 0, 0, 0, (0, 0))
    require(mm(L, Li) == I and mm(Li, L) == I, "integral inverse")
    shifted, ordered, split = False, False, False
    for _ in range(800):
        g, h = element(), element()
        p = (vector(2), tuple(map(monomial, vector(3))), vector(2))
        gh = group_product(g, h)
        require(
            group_product(g, group_inverse(g)) == unit == group_product(group_inverse(g), g),
            "two-sided inverse",
        )
        require(
            semidirect_chart(gh, p) == semidirect_chart(g, semidirect_chart(h, p)),
            "E1 composition",
        )
        require(
            left_chart(g, convert(p)) == convert(semidirect_chart(g, p)),
            "change of fiber coordinates",
        )
        require(
            left_chart(gh, convert(p)) == left_chart(g, left_chart(h, convert(p))), "B1 cocycle"
        )
        # Check (B2) as a separate output-coordinate identity at u.
        u = vector(2)
        v, a, _, _ = coords(g)
        b = coords(h)[1]
        neg = scale(-1, u)
        require(
            dilate(neg, coords(gh)[1])
            == heis(dilate(neg, a), dilate(scale(-1, v), dilate(add(neg, v), b))),
            "B2 translated function product",
        )
        shifted |= dilate(neg, coords(gh)[1]) != heis(
            dilate(neg, a), dilate(scale(-1, v), dilate(neg, b))
        )
        comm = group_product(group_product(gh, group_inverse(g)), group_inverse(h))
        require(comm[:2] == (0, 0), "commutator in the vertical lattice")
        # Vertical element (x=s,p,q,w) acting with L^s. Replace by an
        # ordinary translation taking this point to exactly the same point.
        s, _, _, _, w = g
        shift = add(w, add(mv(power(s), p[2]), scale(-1, p[2])))
        require(add(shift, p[2]) == add(w, mv(power(s), p[2])), "equal C and F orbits")
        split |= shift != w
        # c^{-1} = k d in the graph group. The order matters on H and R^2.
        k = group_inverse(gh)
        d = h
        c = group_inverse(group_product(k, d))
        x1 = semidirect_chart(group_inverse(g), semidirect_chart(c, p))
        require(
            semidirect_chart(group_product(d, g), x1) == semidirect_chart(group_inverse(k), p),
            "compact correction order",
        )
        ordered |= semidirect_chart(group_product(g, d), x1) != semidirect_chart(
            group_inverse(k), p
        )
    require(
        shifted and ordered and split,
        "detect missing shift, reversed correction and split part",
    )
    # In V with coordinates (m,n), T(m,n)=m+sqrt(2)n.
    w = ((0, -1), (1, 0))
    require(
        add(w[0], quadratic((0, 1), w[1])) == (0, 0) and w[0] != (0, 0),
        "zero period direction has nonzero x translation",
    )
    # Successive Pell approximants have alternating norms.
    a, b = 1, 1
    for j in range(50):
        require(a * a - 2 * b * b == (-1) ** (j + 1), "Pell norm")
        a, b = a + 2 * b, a + b
    # The rate in n is i sqrt(2)+2j. Once that is fixed the ratio
    # of the rates exponentiated in m is a power of (3+sqrt(5))/2.
    n_rates = {quadratic((0, 1), (i, j)) for i, j in product(range(-4, 5), repeat=2)}
    require(
        len(n_rates) == 9**2 and len({power(l) for l in range(-4, 5)}) == 9,
        "distinct exponential characters",
    )
    print("PASS  800 dense-period pairs on the nonalgebraic Heisenberg example")


# The nonnormal stabilizer model R acting on R^2[t]/(t^3).
zero = (0, 0)


def shift(s, v):
    x, y, z = v
    return x, add(y, scale(s, x)), add(add(z, scale(s, y)), scale(s * (s - 1) * Q(1, 2), x))


def poly_add(a, b):
    return tuple(add(x, y) for x, y in zip(a, b))


def poly_action(g, point):
    s, X, A = g
    t, tail = point
    corrections = shift(-s - t, X)[1 : 1 + len(tail)]
    return s + t, poly_add(corrections, tuple(mv(A, v) for v in tail))


def poly_compose(g, h):
    s, X, A = g
    t, Y, B = h
    return s + t, poly_add(X, shift(s, tuple(mv(A, v) for v in Y))), mm(A, B)


def poly_test():
    """Test a unipotent coset with a nonnormal stabilizer and its quotient."""
    rng = Random(9103)

    def v():
        return (rng.randrange(-7, 8), rng.randrange(-7, 8))

    def element():
        a, b = v()
        return Q(sum(v()), 5), (v(), v(), v()), ((1 + a * b, a), (b, 1))

    for _ in range(800):
        g, h = element(), element()
        s, X, _ = g
        t, Y, _ = h
        require(shift(s, shift(t, X)) == shift(s + t, X), "truncated binomial law")
        p = (t, shift(-t, Y)[1:])
        z = poly_add(Y, shift(t, (v(), zero, zero)))
        require(shift(-t, z)[1:] == p[1], "right coset")
        st, Z, _ = poly_compose(g, h)
        require(poly_action(g, p) == (st, shift(-st, Z)[1:]), "full coset formula")
        for size in (1, 2):
            point = s, tuple(v() for _ in range(size))
            require(
                poly_action(poly_compose(g, h), point) == poly_action(g, poly_action(h, point)),
                "non-normal quotient composition",
            )
    X = ((1, 2), zero, zero)
    for expected in ((zero, (1, 2), zero), (zero, zero, (1, 2)), (zero, zero, zero)):
        X = poly_add(shift(1, X), tuple(scale(-1, w) for w in X))
        require(X == expected, "class-three commutators")
    print("PASS  800 polynomial coset pairs, nonnormal stabilizer, class 3, dimensions 5 and 3")


def moving_junction():
    """Compare (11.21) for c=3 with an exact triangular product."""
    count = 0
    for gamma, nu in ((Q(1, 2), Q(1)), (Q(1, 2), Q(3, 2)), (Q(1, 2), Q(2))):
        shift_step = ((nu, 0, 0), (nu, nu, 0), (0, nu, nu))
        v = (1, 0, 0)
        accum = (0, 0, 0)
        partial = 0
        for j in range(13):
            accum = add(accum, v)
            term = gamma**j * sum(accum)
            expected = gamma**j * sum(
                nu**i * sum(comb(i, a) for a in range(3)) for i in range(j + 1)
            )
            require(term == expected, "triangular matrix interval expansion")
            partial += term
            t = gamma * nu
            if t < 1:
                # The remaining triangular double sum has columns i<=j
                # plus the shifted binomial series starting at i=j+1.
                frozen = gamma ** (j + 1) * sum(accum)
                new = t ** (j + 1) * sum(
                    comb(j + 1, a - b) * t**b / (1 - t) ** (b + 1)
                    for a in range(3)
                    for b in range(a + 1)
                )
                total = sum(t**a / (1 - t) ** (a + 1) for a in range(3)) / (1 - gamma)
                require(partial + (frozen + new) / (1 - gamma) == total, "exact summable tail")
            else:
                require(t == 1 and term >= 1, "non-decay of the majorant at equality")
            v = mv(shift_step, v)
            count += 1
    print("PASS ", count, "class-3 moving-junction sums including the boundary")


def clifford_product(a, b):
    # Ordered basis blades are encoded by their bit masks, with e_i^2=-1.
    out = Counter()
    for (i, x), (j, y) in product(a.items(), b.items()):
        parity = sum((j >> k & 1) * bin(i >> k).count("1") for k in range(j.bit_length()))
        out[i ^ j] += (-1) ** parity * x * y
    return {k: v for k, v in out.items() if v}


def bivector(A):
    return {(1 << i) | (1 << j): A[i][j] for i, j in combinations(range(len(A)), 2) if A[i][j]}


def skew_test():
    """Check the two Clifford products and the norm identity of Section 5.6."""
    rng = Random(314159)

    def skew(m):
        a = [[rng.randrange(-4, 5) for _ in range(m)] for _ in range(m)]
        return tuple(tuple(a[i][j] - a[j][i] for j in range(m)) for i in range(m))

    def norm(f):
        return sum(v * v for v in f.values())

    count = 0
    for m in range(2, 10):
        for _ in range(30):
            X, Y = skew(m), skew(m)
            x, y = bivector(X), bivector(Y)
            p = sum(t * x.get(k, 0) for k, t in y.items())
            col = {}
            for j in range(m):
                a = {1 << i: Y[i][j] for i in range(m)}
                b = {1 << i: X[i][j] for i in range(m)}
                col = plus(col, clifford_product(a, b))
            whole = clifford_product(y, x)
            wedge = {k: v for k, v in whole.items() if bin(k).count("1") == 4}
            xy, yx = mm(X, Y), mm(Y, X)
            bracket = tuple(add(r, scale(-1, s)) for r, s in zip(xy, yx))
            require(col == plus({0: -2 * p}, bivector(bracket)), "column commutator sign")
            require(whole == plus(plus(col, {0: p}), wedge), "second Clifford product")
            require(
                norm(wedge) == norm(y) * norm(x) + p * p - sum(dot(row, row) for row in yx),
                "wedge norm",
            )
            count += 1
    for m in range(1, 501):
        rho = 1 + Q(1, 3 * m)
        kappa = 1 / (1 + rho)
        require(rho * rho / (1 + 2 * rho) > Q(1, 3), "strict complex saving")
        require(Q(2, 3) - kappa >= (1 - kappa) ** 2 / (2 - kappa), "large compression case")
    print("PASS ", count, "skew and Clifford identities, 500 scalar thresholds")


def det(A):
    if not A:
        return 1
    return sum(
        (-1) ** j * c * det(tuple(r[:j] + r[j + 1 :] for r in A[1:]))
        for j, c in enumerate(A[0])
    )


def potential(M, subset, rank):
    top = max(1, max(abs(M[i][j]) for i in subset for j in subset))
    minor = 1
    for k in range(1, min(len(subset), rank) + 1):
        choices = list(combinations(subset, k))
        for r, c in product(choices, repeat=2):
            d = det(tuple(tuple(M[i][j] for j in c) for i in r))
            minor = max(minor, abs(d))
    return top, minor


def minors_test():
    """Test both orders of the comparison used in Section 6.1."""
    # The same array uses a linear and a quadratic feature plus constants.
    # It is the corner of the ratio of two unit upper triangular matrices.
    require(det(((0, 1), (1, 0))) == -1, "signed minor")
    for K in (16, 25, 64):
        b, rank = 8 * K, 3
        pts = [
            (
                2 * sum(bit * b**i for i, bit in enumerate(word, 1)),
                2 * sum(bit * b ** (2 * i) for i, bit in enumerate(word, 1)),
            )
            for word in product((0, 1), repeat=3)
        ]
        M = [[(a - x) ** 2 // 2 + c - z for a, c in pts] for x, z in pts]

        def failure(i, j, matrix=M, threshold=K):
            return abs(matrix[i][j]) > threshold * max(1, abs(matrix[j][i]))

        S = tuple(range(len(pts)))
        require(
            all(failure(i, j) or failure(j, i) for i, j in combinations(S, 2)),
            "binary-word reverse corners",
        )
        while len(S) > 1:
            u, delta = potential(M, S, rank)
            cols = tuple(j for j in S if 8 * sum(failure(i, j) for i in S) >= len(S))
            require(8 * len(cols) >= len(S), "many bad columns")
            pivot = next(
                (j for j in cols if max(M[j][i] ** 2 for i in S) * K > u * u * (rank + 1)), None
            )
            new = cols if pivot is None else tuple(i for i in S if failure(i, pivot))
            v, d = potential(M, new, rank)
            require(
                len(new) * 8 >= len(S) and (v * d) ** 2 * K <= (u * delta) ** 2 * (rank + 1),
                "maximal-minor potential drop",
            )
            S = new
    print("PASS  maximal-minor selection and reversed corners")


def rotation_test():
    """Check the two translation actions on a rational subgroup of the time axis."""
    # The integer j stands for j*theta, up to an integral multiple of 2*pi.
    r = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))
    inverse = tuple(zip(*r))
    require(mm(r, inverse) == I and mm(inverse, r) == I, "inverse rotation")
    rotations = {0: I}
    for n in range(1, 33):
        rotations[n] = mm(r, rotations[n - 1])
        rotations[-n] = mm(inverse, rotations[1 - n])

    def multiply(p, q):
        t, x, w = p
        s, y, z = q
        return t + s, add(x, mv(rotations[t], y)), w + z

    def invert(p):
        t, x, w = p
        return -t, scale(-1, mv(rotations[-t], x)), -w

    def translate(j, u, p):
        t, x, w = p
        return t + j, add(x, u), w + j

    count = 0
    for t, j, u in product(range(-9, 10), range(-4, 5), ((1, 0), (2, -3))):
        p = t, (j + 1, 2 * t - 1), 2 * j
        a = 0, u, 0
        phi_p = t, mv(rotations[-j], p[1]), p[2]
        require(
            multiply((j, u, j), phi_p) == translate(j, u, p), "ordinary translations are affine"
        )
        left, right = multiply(a, p), multiply(p, a)
        require(left == translate(0, u, p), "left translation")
        require(
            right == invert(translate(0, scale(-1, u), invert(p))),
            "conjugating by inversion gives right translation",
        )
        require((left == right) == (t == 0), "coincidence set on the tested times")
        count += 1
    print("PASS ", count, "rational rotation and inversion tests")


def document_test():
    """Check internal links as well when the source accompanies this program."""
    source = Path(__file__).resolve().with_name("main.tex")
    if not source.is_file():
        return
    doc = source.read_text(encoding="utf-8")
    labels = re.findall(r"\\label\{([^{}]+)\}", doc)
    refs = set(re.findall(r"\\(?:eqref|ref)\{([^{}]+)\}", doc))
    require(len(labels) == len(set(labels)), "duplicate label")
    require(refs <= set(labels), "unresolved reference")
    citations = {
        key.strip()
        for group in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^{}]+)\}", doc)
        for key in group.split(",")
    }
    bibliography = re.findall(r"\\bibitem\{([^{}]+)\}", doc)
    require(len(bibliography) == len(set(bibliography)), "duplicate bibliography key")
    require(citations == set(bibliography), "citation and bibliography mismatch")
    require(not re.search(r"\\(?:input|include|bibliography)\s*\{", doc), "external source")
    sections = re.findall(r"\\section\{[^{}]+\}\\label\{ch:([^{}]+)\}", doc)
    require(sections == ["A", "B"] + list(map(str, range(1, 15))), "chapter sequence")
    formulae = [key[3:] for key in labels if key.startswith("eq:")]
    expected = ["A1"] + ["B" + str(i) for i in range(1, 10)] + ["E1"]
    counts = (4, 7, 10, 16, 14, 11, 6, 6, 11, 17, 21, 9, 5, 2)
    expected.extend(
        f"{chapter}.{number}"
        for chapter, end in enumerate(counts, 1)
        for number in range(1, end + 1)
    )
    require(formulae == expected, "equation labels or order")
    require(
        {
            "sec:" + tag
            for tag in (
                "A.1",
                "B.3",
                "B.5",
                "B.7",
                "B.8",
                "1.4",
                "5.6",
                "6.1",
                "11.6",
                "13.3",
                "13.4",
                "13.5",
                "14.6",
            )
        }
        <= set(labels),
        "missing proof section",
    )
    print("PASS ", len(formulae), "equation labels and internal references")


if __name__ == "__main__":
    dense_test()
    rotation_test()
    poly_test()
    moving_junction()
    skew_test()
    minors_test()
    document_test()
    print("All finite checks passed. They do not certify the general proof.")
