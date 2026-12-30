"""Exhaust normalized subsets with no four points on a circle."""

import json
from collections import Counter
from itertools import combinations
from math import comb


def require(condition):
    if not condition:
        raise ArithmeticError("Failed incidence check")


def circles(q):
    # The orders used here are prime, 4 or 8.
    if q in (4, 8):

        def add(x, y):
            return x ^ y

        def mul(x, y):
            s = 0
            while y:
                if y & 1:
                    s ^= x
                x <<= 1
                if x & q:
                    x ^= q | 3
                y >>= 1
            return s
    else:

        def add(x, y):
            return (x + y) % q

        def mul(x, y):
            return (x * y) % q

    k = range(q)
    c = next(a for a in k if all(add(add(mul(i, i), i), a) for i in k))
    pts = [
        (x, y, add(add(mul(x, x), mul(x, y)), mul(c, mul(y, y)))) for y in k for x in k
    ]
    inf = q * q
    blocks = []
    for a in k:
        for b in k:
            level = [[] for _ in k]
            for i, (x, y, z) in enumerate(pts):
                level[add(add(mul(a, x), mul(b, y)), z)].append(i)
            blocks.extend(g for g in level if len(g) > 1)

    for u, v in [(1, t) for t in k] + [(0, 1)]:
        level = [[] for _ in k]
        for i, (x, y, _) in enumerate(pts):
            level[add(mul(x, u), mul(y, v))].append(i)
        blocks.extend(g + [inf] for g in level)

    require(len(blocks) == q * (q * q + 1))
    table = {}
    for block in blocks:
        require(len(block) == q + 1)
        mask = sum(1 << x for x in block)
        for tri in combinations(block, 3):
            require(tri not in table)
            table[tri] = mask
    require(len(table) == comb(inf + 1, 3))
    return table


def search(q):
    table = circles(q)
    inf = q * q
    start = (0, 1, inf)
    counts = Counter()
    best = ()

    def visit(s, avail):
        nonlocal best
        counts[len(s)] += 1
        if len(s) > len(best):
            best = s
        while avail:
            bit = avail & -avail
            x = bit.bit_length() - 1
            avail ^= bit
            child = avail
            for i, j in combinations(s, 2):
                child &= ~table[tuple(sorted((i, j, x)))]
                if not child:
                    break
            visit(s + (x,), child)

    visit(start, ((1 << (inf + 1)) - 1) & ~table[start])
    for a, b, c, d in combinations(sorted(best), 4):
        require(not (table[a, b, c] >> d) & 1)
    return {
        "q": q,
        "maximum": len(best),
        "witness": best,
        "through_fixed_triple": counts,
    }


if __name__ == "__main__":
    for order in (3, 4, 5, 7, 8, 11, 13):
        print(json.dumps(search(order)), flush=True)
