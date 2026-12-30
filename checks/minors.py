"""Exact finite checks for the determinant, tangent and last-root formulas."""

from collections import Counter
from itertools import combinations, product
from math import comb


def require(test, *context):
    if not test:
        raise ArithmeticError(context)


def field(q):
    if q in (4, 8):
        p = 2

        def add(a, b):
            return a ^ b

        def mul(a, b):
            out = 0
            while b:
                if b & 1:
                    out ^= a
                b >>= 1
                a <<= 1
                if a & q:
                    a ^= q | 3
            return out
    elif q == 9:
        p = 3

        def add(a, b):
            return (a % 3 + b % 3) % 3 + 3 * ((a // 3 + b // 3) % 3)

        def mul(a, b):
            u, v = divmod(a, 3)
            w, z = divmod(b, 3)
            return (v * z - u * w) % 3 + 3 * ((v * w + u * z) % 3)
    else:
        require(q in (3, 5, 7, 11, 13))
        p = q

        def add(a, b):
            return (a + b) % q

        def mul(a, b):
            return a * b % q

    k = range(q)
    plus = [[add(x, y) for y in k] for x in k]
    times = [[mul(x, y) for y in k] for x in k]
    for row in plus + times[1:]:
        require(sorted(row) == list(k))
    for a, b, c in product(k, repeat=3):
        require(mul(a, add(b, c)) == add(mul(a, b), mul(a, c)))
        require(mul(a, mul(b, c)) == mul(mul(a, b), c))
    return p, plus, times


def points(q, d):
    for i in range(d + 1):
        for tail in product(range(q), repeat=d-i):
            yield (0,) * i + (1,) + tail


def minors(q, d, exhaustive):
    p, plus, times = field(q)
    k = range(q)
    neg = [row.index(0) for row in plus]

    def product_form(roots):
        f = [1]
        for t in roots:
            if t == q:
                f.append(0)
            else:
                f = [plus[times[neg[t]][a]][b]
                     for a, b in zip(f + [0], [0] + f)]
        return tuple(f)

    def dot(f, x):
        value = 0
        for a, b in zip(f, x):
            value = plus[value][times[a][b]]
        return value

    def singular(rows):
        m = [list(row) for row in rows]
        for i in range(d + 1):
            j = next((r for r in range(i, d + 1) if m[r][i]), None)
            if j is None:
                return True
            m[i], m[j] = m[j], m[i]
            for h in range(i + 1, d + 1):
                u, v = m[i][i], neg[m[h][i]]
                for j in range(i, d + 1):
                    m[h][j] = plus[times[u][m[h][j]]][times[v][m[i][j]]]
        return False

    arc = []
    for u in k:
        powers = [1]
        for _ in range(d):
            powers.append(times[u][powers[-1]])
        arc.append(tuple(powers))
    arc.append((0,) * d + (1,))
    require(all(not singular(g) for g in combinations(arc, d+1)), q, d, "arc")

    spectrum = [0] * q
    for roots in combinations(k, d):
        total = 0
        for u in roots:
            total = plus[total][u]
        spectrum[total] += 1
    c = 0 if d % p else (-1) ** (d + d//p) * comb(q//p, d//p)
    extensions = [(0,) * (d-1) + (1, u) for u in k]
    for u, x in enumerate(extensions):
        require(q * spectrum[u] == comb(q, d) + c * (q * (u == 0) - 1), q, d, u)
        actual = sum(singular(g + (x,)) for g in combinations(arc, d))
        require(actual == spectrum[u], q, d, u, actual)
    if d == 3 and q % 3 == 2:
        trial = arc + [extensions[0], (0, 1, 0, 0)]
        require(sum(map(singular, combinations(trial, 4))) == 2 * min(spectrum))
    print("tangent", q, d, spectrum)
    if not exhaustive:
        return

    forms = [product_form(g) for g in combinations(range(q + 1), d)]
    prefixes = []
    for g in combinations(range(q + 1), d-1):
        f = product_form(g)
        prefixes.append((f + (0,), (0,) + f, g))
    dist = Counter()
    for x in points(q, d):
        if x in arc:
            continue
        count = sum(dot(f, x) == 0 for f in forms)
        z = r = 0
        for a, b, g in prefixes:
            y, w = dot(a, x), dot(b, x)
            if y == 0:
                z += w == 0
                r += len(g) if w == 0 else q in g
            else:
                r += times[y].index(w) in g
        require(d * count == len(prefixes) + q * z - r, q, d, x, count, z, r)
        if q == 9 and d == 4 and x == (0, 0, 1, 0, 0):
            require(r == 0, "characteristic three")
        dist[count] += 1
    require(sum(dist.values()) == (q**(d+1) - 1)//(q-1) - q - 1)
    if d == 3:
        require(min(dist) == min(spectrum))
    print("exterior", q, d, "minimum", min(dist), "distribution", sorted(dist.items()))


def odd_lines(q, a):
    # A set in PG(2,q) without a frame has all but at most one point on a line.
    plane = list(points(q, 2))
    frame = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    masks = {}
    for x in plane:
        masks[x] = sum(1 << i for i, h in enumerate(plane)
                       if not sum(u*v for u, v in zip(h, x)) % q)
    start = 0
    for x in frame:
        start ^= masks[x]
    other = [masks[x] for x in plane if x not in frame]
    best = q*q - 1 if a == 1 else len(plane)
    cases = 0
    for rest in combinations(other, q + a - 3):
        mask = start
        for x in rest:
            mask ^= x
        best = min(best, mask.bit_count())
        cases += 1
    require(cases == comb(len(other), q+a-3))
    if a == 1:
        require(best == 2*q - 2)
    print("odd lines", q, a, "extensions", cases, "minimum", best)


if __name__ == "__main__":
    for q in (4, 5, 7, 8, 9, 11, 13):
        for d in range(3, min(7, q-1) + 1):
            minors(q, d, d == 3 or (d == 4 and q <= 9) or (d == 5 and q == 7))
    for q, a in ((3, 1), (5, 1), (5, 2), (7, 1)):
        odd_lines(q, a)
