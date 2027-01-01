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
from itertools import combinations, permutations, product
from math import comb, factorial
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


def finite_base_test():
    """Compare (B1) and (B2) for quarter turns on the base and an additive fiber."""
    turn = ((0, -1), (1, 0))
    rotations = (I, turn, mm(turn, turn), tuple(zip(*turn)))
    letters = list(product(rotations, ((1, 2), (-2, 1)), (-1, 1)))

    def f(g, point):
        _, (a, b), sign = g
        x, y = point
        return a*x + b*y + sign*x*y

    def act(g, point, n):
        R, v, sign = g
        u = add(mv(R, point), v)
        return u, f(g, u) + sign*n

    detect_order = False
    for g, h in product(letters, repeat=2):
        R, v, sign = g
        S, w, other = h
        inverse = tuple(zip(*R))
        for point in ((0, 0), (2, -1), (-1, 4)):
            u = add(mv(mm(R, S), point), add(v, mv(R, w)))
            prev = mv(inverse, add(u, scale(-1, v)))
            total = f(g, u) + sign*f(h, prev) + sign*other*3
            require(act(g, *act(h, point, 3)) == (u, total), "finite base pullback")
            wrong = add(mv(inverse, u), scale(-1, v))
            detect_order |= f(h, prev) != f(h, wrong)
    require(detect_order, "noncommuting base shift and rotation")
    print("PASS ", len(letters)**2, "pairs with finite linear parts on the base")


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
    """Compare (11.16) for c=3 with an exact triangular product."""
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
    """Check the two Clifford products and the norm identity of Section 5.4."""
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
            averaged = {}
            for j in range(m):
                conjugate = clifford_product({1 << j: -1}, clifford_product(x, {1 << j: 1}))
                averaged = plus(averaged, conjugate)
            require(averaged == {k: (m-4)*v for k, v in x.items() if m != 4},
                    "bivector conjugation")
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
        # Positive root of (2m-1) rho^2 - m rho - m, with rho=2a.
        require(m*m + 4*(2*m-1)*m == 9*m*m-4*m, "threshold discriminant")
        require((2*m-1)*rho**2-m*rho-m < 0 and rho/2 == Q(1, 2)+Q(1, 6*m),
                "admissible complex exponent")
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
        require(K >= (rank + 1)**2, "minor threshold")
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


def bruhat_leq(x, y):
    """Sorted prefix comparison, with slots numbered from zero."""
    for h in range(1, len(x)):
        if any(a > b for a, b in zip(sorted(x[:h]), sorted(y[:h]))):
            return False
    return True


def decreasing_product(x, y):
    """Apply adjacent increasing sorts along a reduced word for y."""
    work = list(y)
    word = []
    for last in reversed(range(len(work))):
        for i in range(work.index(last), last):
            work[i], work[i + 1] = work[i + 1], work[i]
            word.append(i)
    out = list(x)
    for i in reversed(word):
        if out[i] > out[i + 1]:
            out[i], out[i + 1] = out[i + 1], out[i]
    return tuple(out)


def bruhat_test():
    crossings = intervals = 0
    for n in range(2, 9):
        identity = tuple(range(n))
        for u in permutations(identity):
            pairs = [(i, j) for i, j in enumerate(u) if i < j and u[j] == i]
            if not pairs:
                continue
            result = decreasing_product(u, u)
            for i, j in pairs:
                t, ut = list(identity), list(u)
                t[i], t[j] = j, i
                ut[i], ut[j] = i, j
                require(bruhat_leq(t, u) and bruhat_leq(result, ut), "crossing transposition")
                for h in range(i + 1, j + 1):
                    require(sum(x < h for x in ut[:h]) == 1 + sum(x < h for x in u[:h]),
                            "strict prefix obstruction")
                crossings += 1
    for n in range(2, 7):
        for w in permutations(range(n)):
            if any(w[w[i]] != i for i in range(n)):
                continue
            for p in permutations(range(n)):
                if not bruhat_leq(p, w):
                    continue
                d = decreasing_product(w, p)
                # A cut is compulsory at a descent of p, and allowed only
                # at a boundary preserved by the decreasing product.
                cuts = [h for h in range(1, n) if max(d[:h]) < h]
                if any(p[h - 1] > p[h] and h not in cuts for h in range(1, n)):
                    continue
                require(all(set(p[:h]) == set(w[:h]) for h in cuts), "parabolic interval")
                optional = sum(p[h - 1] < p[h] for h in cuts)
                intervals += 2**optional
    require((crossings, intervals) == (23116, 2948), "enumeration counts")
    print("PASS ", crossings, "crossings through size 8 and", intervals, "intervals through size 6")


def dimension_test():
    """Arithmetic of the fiber, radius, allocation and individual comparison tables."""
    def vertical(m, k, b, a):
        require(0 <= b <= min(k, a), "rank of the period map")
        return (m, k, b, k - b, m + k - b, m + k - b)

    require(vertical(4, 2, 1, 1) == (4, 2, 1, 1, 5, 5), "dense fiber dimensions")
    require(vertical(0, 0, 0, 0) == (0,) * 6, "point model")
    for m, k, b in product(range(8), repeat=3):
        if b <= k:
            a = b + 1
            f = vertical(m, k, b, a)[-1]
            for n in (f, f + 1, f + 3):
                require(m + k + (n - f) - 1 == n + b - 1 <= n + a - 1, "vertical budget")

    for m in range(2, 65):
        # The identity includes the constant empty and full minors.
        sizes = [comb(m, k) for k in range(m + 1)]
        require(sum(x*x for x in sizes) == comb(2*m, m), "minor count")
        require(max(sizes) == comb(m, m // 2), "minor rank bound")
        sl_margin, equal_margin = Q(1, 2*(m-1)), Q(1, 4*m)
        require((2 + sl_margin)*(m-1) == 2*(m-1) + Q(1, 2), "odd middle margin")
        require((2 + 2*equal_margin)*m == 2*m + Q(1, 2), "equal signature margin")
        require(Q(1, 24*m) < Q(1, 6*m), "complex margin")
        for n in range(1, m):
            eta = Q((m-n)**2, 8*m*n)
            bound = (2 + 2*eta)*Q(2*m*n, m+n)
            require(bound == m+n-Q((m-n)**2, 2*(m+n)) < m+n, "unequal signature")
        cost = (m-1)*(m+2)//2
        for k in range(2, m+1):
            f = (k-1)*(k+2)//2
            require(m*k >= m+f and (m*k == m+f) == (m == k == 2), "tensor equality")
        if m >= 3:
            require(m*(m-1) > cost and 2*m+1+2**m > m*(m+1), "A and B orbit bounds")
            require(2*m > 2*(m-1) and 2*m+1 > 2*m, "strict comparison rows")
            for k in range(1, m):
                require(Q(comb(m, k)*comb(m+1, k), k+1) >= m*(m+1)//2, "double fundamental")
        if m >= 4:
            require(cost - comb(m, 2) == m-1, "outside pair allocation")
        if m >= 5:
            require(2**(m-1)+2*m > m*m, "odd D coexistence")
            require(min(2**k*comb(m, k) for k in range(2, m)) > m*m, "D support")
        if m >= 6:
            require(6*(comb(m, 3)-cost) == (m-6)*(m*m-1), "third exterior boundary")
    print("PASS  fiber dimensions, packing margins and representation bounds through size 64")


def exceptional_test():
    """Check the G2 parity count and E6 data in the stated node order."""
    positives = ((1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (3, 2))
    for signs in ((1, 0), (0, 1), (1, 1)):
        require(sum(dot(signs, a) % 2 for a in positives) == 4, "G2 negative roots")

    edges = {(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)}
    A = tuple(tuple(2 if i == j else -int((min(i,j), max(i,j)) in edges)
                    for j in range(6)) for i in range(6))
    highest = (1, 2, 3, 2, 1, 2)
    require(mv(A, highest) == (0, 0, 0, 0, 0, 1), "E6 highest root")
    require(sum(highest)+1 == 12 and 6*12 == 72 and 6+36 == 42, "E6 parameters")
    order = 72 * factorial(6)
    require(order // (2**4 * factorial(5)) == 27 and 27*2 > 42, "E6 end nodes")
    require(2**3 * factorial(4) <= factorial(6) and order // factorial(6) > 42,
            "E6 smaller stabilizers")
    rows = ((4, 5, 6, 4, 2, 3), (5, 10, 12, 8, 4, 6))
    for i, row in enumerate(rows):
        require(mv(A, row) == tuple(3*int(i == j) for j in range(6)), "E6 inverse")
    # Generate both Weyl orbits by simple reflections on Dynkin labels.
    def orbit(start):
        seen, todo = {start}, [start]
        while todo:
            v = todo.pop()
            for i in range(6):
                w = add(v, scale(-v[i], A[i]))
                if w not in seen:
                    seen.add(w)
                    todo.append(w)
        return seen

    weights = orbit((1, 0, 0, 0, 0, 0))
    require(len(orbit(mv(A, highest))) == 72 and len(weights) == 27, "E6 orbits")
    fixed = {(x, y) for x, y, z, u, v, t in weights if (z, u, v, t) == (0, -y, -x, 0)}
    require(fixed == {(-1, 0), (0, 1), (1, -1)}, "E6 fixed labels")
    require(all(x*x+x*y+y*y == 1 and (2*x+y) % 3 == 1 for x, y in fixed), "E6 coset")
    require(tuple(map(sum, zip(*fixed))) == (0, 0), "common torus character product")
    print("PASS  G2 parity and E6 orbits, inverse rows and three fixed labels")


def normalization_test():
    """Exact scalar estimates on the two coefficient spaces and the normalized simplex."""
    for b in range(9):
        for i in range(b+1):
            for j in range(b+1-i):
                for kappa, M in product((Q(1, 32), Q(1, 2), Q(1)), (1, 2, 5)):
                    inputs = kappa**i * M**j
                    bound = kappa * M**(b+1)
                    require(kappa * inputs <= bound, "contracting output")
                    if i:
                        require(M * inputs <= bound, "contracting dual input")
    for n, s in product(range(1, 9), repeat=2):
        d, ell = n*n, s*s  # square dimensions give rational radii
        radius = Q(1, d+n)
        require((1-d*radius)/n == radius, "simplex inradius")
        alpha, beta = Q(2, 3), Q(5, 2)
        least = alpha/(2*d*s)
        require(4*ell*d*d*least**2 == alpha**2, "normalized singular value bound")
        star = alpha/(2*d*s*(d+n))
        require(star == least*radius, "normalized inradius")
        tolerance = star/(4*(beta+1))
        require(star/2 - tolerance*(beta+1) == star/4, "ordinary correction budget")
    print("PASS  vertical coefficient bounds and normalized radius margins")


def tex_balance(doc):
    """Tokenize the manuscript's TeX subset, respecting escapes and comments."""
    tokens = re.compile(r"\\(?:begin|end)\{[^{}]+\}|\\[a-zA-Z@]+|\\.|%[^\n]*|[{}$]")
    stack = []
    pairs = {"{": "}", r"\[": r"\]", r"\(": r"\)", r"\left": r"\right", r"\ifdim": r"\fi"}
    envs = 0
    for match in tokens.finditer(doc):
        t = match[0]
        if t.startswith(r"\begin{"):
            stack.append((t.replace("begin", "end", 1), match.start()))
            envs += 1
        elif t in pairs:
            stack.append((pairs[t], match.start()))
        elif t == "$" and (not stack or stack[-1][0] != "$"):
            stack.append(("$", match.start()))
        elif t in pairs.values() or t.startswith(r"\end{") or t == "$":
            if not stack or stack[-1][0] != t:
                raise AssertionError(f"unbalanced {t} at line {doc.count(chr(10), 0, match.start())+1}")
            stack.pop()
    require(not stack, f"unclosed TeX delimiters: {stack[-3:]}")
    return envs


def formula_test(doc):
    """Compare the source with the mathematical parameters, ignoring only whitespace."""
    def compact(x):
        return "".join(x.split())

    # All rows of the three dimension and threshold tables, in reading order.
    tables = (
        r"""
        $M$ & Unipotent closure of the lattice $E_0$ & $m$ \\
        $V$ & Span of the central logarithms modulo the compact torus & $k$ \\
        $T(V)$ & Span of the periods of $D$ & $b\le a$ \\
        $W$ & Kernel of the linear period map on $V$ & $k-b$ \\
        $C$ & Vertical Lie group over $W$ & $m+k-b$ \\
        $F$ & Unipotent group with the same orbits on $X$ & $m+k-b$ \\
        """,
        r"""
        \text{case 1}&1/(2(m-1))\\
        \text{orthogonal with unequal signature }(p_+,p_-)&(p_+-p_-)^2/(8p_+p_-)\\
        \text{case 2 with equal signature }(r,r)&1/(4r)\\
        \text{case 3 entirely complex, }m=\sum_i m_i&1/(24m).
        """,
        r"""
        \text{real plane}&2q_i&2q_i+1\\
        \text{odd middle}&2(m-1)&2m\\
        \text{outside exterior pair}&\binom m2&\binom m2\\
        \text{odd }D_r&2r&2r .
        """,
    )
    rows = re.findall(r"\\(?:midrule|hline)(.*?)(?=\\bottomrule|\\end\{array\})", doc, re.S)
    require(list(map(compact, rows)) == list(map(compact, tables)), "dimension or margin table")
    expected = (
        r"\dim(B'/B_*)-1", r"\le h+(n-h+b-1)\le\dim S-1",
        r"\|[g,x]-1\|\le \tfrac12\|x-1\|",
        r"\mathrm{cd}_{\mathbb Q} D\le h=m+k",
        r"\dim W=k-b", r"\dim F=h-b",
        r"\dim Y=\dim X-h+b\ \le\ \dim N-h+b",
        r"\le\dim N+b-1\le\dim S-1",
        r"f_{gh}=f_g\cdot\alpha_g(f_h\circ\sigma_g^{-1})",
        r"=f_g\cdot T_{v_g}\alpha_g(f_h\circ R_g^{-1})",
        r"\lambda_0=\sqrt2", r"\lambda=(3+\sqrt5)/2",
        r"\begin{smallmatrix}2&1\\1&1\end{smallmatrix}",
        r"v=m+\sqrt2 n", r"4+2=6=\dim S", r"k=2", r"b=1", r"h-b=5",
        r"\cos\theta=3/5", r"\sin\theta=4/5", r"6/5", r"s=2\pi i+j\theta",
        r"2\pi\mathbb Z\times\mathbb R^2\times\mathbb R",
        r"h(\Gamma)=\dim S-\operatorname{rank}_{\mathbb Z}\pi_1(S)",
        r"e^{-2\pi i c}", r"q\ge3$ odd, take $k=q-1", r"q=3,\ k=2",
        r"r\ge5$ odd, take $k=r-1", r"1\le s<r", r"P^{r_0}=B A,\qquad r_0\ge2",
        r"0\le h-F\le m\log 2", r"h/2=\max_j\log\|\bigwedge^j A\|",
        r"e_i^2=-1", r"\sum_j e_j^{-1}x e_j=(m-4)x", r"1/(1+a)",
        r"(1+\beta_P)(m-1)", r"C_1+C_2<4a A_0",
        r"d_T+(1+2\beta_{P\mid T})\,\frac{2pn}{p+n}",
        r"d_T+p+n-(p-n)^2/(p+n)", r"C_1<2a A_0",
        r"k<(1+\rho)m-\frac{\rho^2}{1+2\rho}", r"\kappa=(1+\rho)^{-1}",
        r"\|Q\|>2/3", r"t>2/3-\kappa\ge(1-\kappa)^2/(2-\kappa)",
        r"2\|Bx\|^2\le C(X)\le 2\sum_\alpha\|Y_\alpha X\|_F^2",
        r"\rho=1+1/(3m)", r"\delta_m=1/(3m)",
        r"\beta_{P\mid T}<1/2+1/(6m)", r"1/2\le a\le1/2+1/(6m)",
        r"\beta_{P\mid T}<\frac{m+\sqrt{9m^2-4m}}{2(4m-2)}",
        r"(2m-1)\rho^2-m\rho-m\le0", r"d_T+2m-1",
        r"4j\le m\le8j", r"r_Z>2j", r"j=\lfloor m/4\rfloor", r"take $m\ge2$",
        r"K\ge(D+1)^2", r"F=4p(2D+1)\log(8p)", r"z=\sqrt{K/(D+1)}",
        r"n^2/(4p)", r"n/(8p)", r"1/(8p)", r"\log z\ge(\log K)/4",
        r"\big(D^{D/2}U^{D+1}\big)^{2p\log(8p)/\log(K/(D+1))}",
        r"K>D+1", r"K_0=(D+1)^2", r"(2K)^{-1}\le", r"\le 2K .",
        r"m=2r+1\ge3", r"m_i=2q_i+1", r"c_0 e^{-T_0+k\sigma}\ge c_0 e^{-h/2}",
        r"b_*=1$ in case 1 and $1/2$ otherwise", r"R\ge0$ and all centers",
        r"p\le \tfrac12\sum_i\left(\binom{2m_i}{m_i}-2\right)",
        r"D\le\max_i\binom{m_i}{\lfloor m_i/2\rfloor}",
        r"U=\exp(R+L)", r"C_*(1+R)^{a_*}\exp\big((b_*+F/\log K)R\big)",
        r"\frac{2p(D+1)\log(8p)}{\log(K/(D+1))}",
        r"F/\log K\le\eta", r"F/\log K<\beta_{P\mid T}-b_*",
        r"d_T+p_++p_--\frac{(p_+-p_-)^2}{2(p_++p_-)}", r"\beta_P\le1",
        r"\beta_P\le1/2", r"\beta_{P'\mid T'}\le1/2",
        r"K^{-1/2}\le |D_{jj}|\le K^{1/2}", r"\det D=(-1)^s",
        r"\beta_{P\mid T}>1/2", r"2s(h)+(4+n)v_*\in B_0",
        r"\kappa M_*^{b+1}", r"b'+1", r"\kappa\le1", r"i+j\le b\\ i\ge1",
        r"M_*=\max(1,\|l|_Y\|,\|l^{-1}|_Y\|)", r"O(e^{-L})",
        r"diagonal blocks bounded by $1/2$", r"simple $S$-logs less than $-1$",
        r"B_j=(I+Q(z_j))^{-1/2}", r"B'_R=Q_R^{-1/2}", r"1/(d'+\sqrt{d'})",
        r"\frac{\alpha}{2d'\sqrt l}\le \sigma_{\min}(B'_R F_R)",
        r"\|B'_R F_R\|\le\beta", r"\|B'_R\|\le 2\beta\sqrt{d'}\,\tau_0/h_R",
        r"F_R F_R^t\le G\le 4l(d')^2 F_R F_R^t",
        r"r_*=\frac{\alpha}{2d'\sqrt l\,(d'+\sqrt{d'})}",
        r"\min(1,r_*/2)", r"\|\rho(\bar r_a^{-1})-I\|\le r_*/(4(\beta+1))",
        r"r_*/4", r"B(v,\rho/2)", r"O(R^{-2}+L_j/R)", r"C S_0^{c-1}\Delta_0",
        r"derivatives of norm less than $1/2$", r"0\le\epsilon\le1", r"\gamma=1/2",
        r"0<\gamma<1", r"O(2^{-j})", r"(2c+2)\epsilon_0\lambda<\log 2",
        r"\nu=\exp\left(\epsilon\max(0,\lambda_{\max}(D_1|_{\mathrm{Lie}\mathcal N}))\right)",
        r"\gamma\nu<1", r"\gamma\nu=1", r"0<\epsilon_0\le1",
        r"C\gamma^j\sum_{i=0}^j\nu^i\sum_{a=0}^{c-1}\binom ia",
        r"\frac{1}{1-\gamma}\sum_{a=0}^{c-1}\frac{(\gamma\nu)^a}{(1-\gamma\nu)^{a+1}}",
        r"e^{(2c+2)\epsilon\lambda(j+1)}",
        r"c_i\le r+a\le f(n):=(n-1)(n+2)/2", r"c_i\le (n^2-1)/2",
        r"(k+2)/2\le n", r"u=1,\ n=k_1=2", r"c_i=3/2<2",
        r"2q+1+2^q>q(q+1)=r+a\quad(q\ge3)",
        r"n-p\ge2", r"B_2=C_2", r"3\alpha+\beta,\quad3\alpha+2\beta",
        r"6\big(\binom m3-(m-1)(m+2)/2\big)=(m-6)(m^2-1)",
        r"\binom m k\binom{m+1}k/(k+1)\ \ge\ m(m+1)/2",
        r"D_3=A_3", r"2^k\binom r k", r"2r(r-1)", r"r2^{r-1}", r"2^{r-1}+2r>r^2",
        r"1,2,3,2,1,2", r"72\cdot 6!", r"6+36=42", r"2^4 5!", r"orbit size $27$",
        r"(4,5,6,4,2,3)", r"(5,10,12,8,4,6)", r"(A^{-1})_{11}=4/3",
        r"x^2+xy+y^2=1", r"2x+y\equiv1\bmod 3", r"(-1,0),\qquad(0,1),\qquad(1,-1)",
        r"\sum_{i\in T'}d_i+\sum_{i\in P'} e_i b_i-1",
        r"\sum_j n_j\le \dim(U_\infty B/B)-1\le \dim(B'/B)-1",
        r"on 800 pairs", r"256 pairs with quarter turns", r"342 rotation",
        r"800 pairs on a class-three space",
        r"2,948 parabolic intervals through size six", r"23,116 crossings through size eight",
        r"240 Clifford identities", r"500 scalar thresholds", r"39 class-three sums", r"\nu=1,3/2,2",
    )
    source = compact(doc)
    for formula in expected:
        require(compact(formula) in source, f"formula or threshold changed: {formula}")
    print("PASS ", len(expected), "formula checks and all three numerical tables")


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
    # Count actual numbered environments in each chapter, including the
    # separate lettered sequence and the unnumbered example tagged E1.
    counts = ((5, 6), (10, 4), (4, 4), (4, 7), (4, 10), (8, 13), (5, 12), (5, 11),
              (3, 6), (5, 6), (5, 11), (5, 18), (5, 16), (5, 9), (6, 5), (3, 0))
    chapters = re.split(r"\\section\{", doc)[1:]
    require(len(chapters) == len(counts), "numbered chapters")
    for key, body, (subsections, equations) in zip(sections, chapters, counts):
        subs = re.findall(r"\\subsection\{[^\n]+?\\label\{sec:([^}]+)\}", body)
        require(subs == [f"{key}.{i+1}" for i in range(subsections)], f"subsections in {key}")
        require(body.count(r"\subsection{") == subsections, f"unlabelled subsection in {key}")
        numbers = re.findall(r"\\begin\{equation\}\\label\{eq:([^}]+)\}", body)
        prefix = key if key.isalpha() else key + "."
        require(numbers == [prefix + str(i+1) for i in range(equations)], f"equations in {key}")
        require(body.count(r"\begin{equation}") == equations, f"unlabelled equation in {key}")
    require(doc.count(r"\tag{E1}\label{eq:E1}") == 1, "tag of dense example")
    require(sum(name.startswith("eq:") for name in labels) == 1+sum(e for _, e in counts),
            "unexpected equation label")
    names = re.findall(r"\\begin\{(?:lemma|proposition|theorem|corollary)\}\[.*?\]\\label\{thm:([^}]+)\}", doc)
    require(names == ("logs transport reversal powers cone minors radius middle planes high normal "
                      "enlarge alternatives common charts lists tracking fixed weights allocation "
                      "comparison").split(), "numbered results or order")
    require(all(name.startswith("eq:") for name in re.findall(r"\\eqref\{([^}]+)\}", doc)),
            "equation reference type")
    formula_test(doc)
    envs = tex_balance(doc)
    print("PASS ", envs, "environment pairs, braces and math delimiters")
    print("PASS ", len(labels), "labels,", len(re.findall(r"\\(?:eqref|ref)\{", doc)),
          "references,", len(bibliography), "bibliography keys and", len(names), "numbered results")


if __name__ == "__main__":
    dense_test()
    finite_base_test()
    rotation_test()
    poly_test()
    moving_junction()
    skew_test()
    minors_test()
    bruhat_test()
    dimension_test()
    exceptional_test()
    normalization_test()
    document_test()
    print("All finite checks passed. They do not certify the general proof.")
