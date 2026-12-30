"""Independent finite checks for two relabelled quadratic norm layers."""

import json
from collections import Counter
from itertools import combinations
from math import comb


def require(condition):
    if not condition:
        raise ArithmeticError("Layer identity failed")


def field(q):
    if q == 3:
        p, degree, polynomial = 3, 2, [1, 0, 1]
    else:
        p, degree, polynomial = 2, 4, [1, 1, 0, 0, 1]
    size = p**degree

    def digits(a):
        return [(a // p**i) % p for i in range(degree)]

    def add(a, b):
        return sum(
            ((x + y) % p) * p**i for i, (x, y) in enumerate(zip(digits(a), digits(b)))
        )

    def mul(a, b):
        aa, bb = digits(a), digits(b)
        c = [0] * (2 * degree - 1)
        for i, x in enumerate(aa):
            for j, y in enumerate(bb):
                c[i + j] = (c[i + j] + x * y) % p
        for i in range(2 * degree - 2, degree - 1, -1):
            for j in range(degree):
                c[i - degree + j] = (c[i - degree + j] - c[i] * polynomial[j]) % p
        return sum(c[i] * p**i for i in range(degree))

    def power(a, n):
        out = 1
        while n:
            if n & 1:
                out = mul(out, a)
            a, n = mul(a, a), n // 2
        return out

    neg = {a: next(b for b in range(size) if add(a, b) == 0) for a in range(size)}

    def sub(a, b):
        return add(a, neg[b])

    return size, sub, mul, power


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def check(q, affine, remove):
    size, sub, mul, power = field(q)
    base = [x for x in range(size) if power(x, q) == x]
    labels = base[1:]
    require(len(base) == q and base[0] == 0)
    vectors = [(x, 1) for x in range(size)] + [(1, 0)]

    def det(a, b):
        x, y = vectors[a], vectors[b]
        return sub(mul(x[0], y[1]), mul(x[1], y[0]))

    def circle(triple):
        a, b, c = triple
        out = 1 << a
        for z in range(size + 1):
            if z == a:
                continue
            numerator = mul(det(z, b), det(c, a))
            denominator = mul(det(z, a), det(c, b))
            ratio = mul(numerator, power(denominator, size - 2))
            if ratio in base:
                out |= 1 << z
        require(out.bit_count() == q + 1)
        return out

    circles = {t: circle(t) for t in combinations(range(size + 1), 3)}
    directions = range(size if affine else size + 1)
    rows = [(x, a) for x in directions for a in labels]
    columns = [(y, b) for y in range(size + 1) for b in labels]
    n = len(columns)
    full = [[], []]
    kept = [[], []]
    deleted = []
    for layer in range(2):
        for ci, (y, b) in enumerate(columns):
            mask = 0
            retained = 0
            for ri, (x, a) in enumerate(rows):
                # Different direction-dependent permutations, including inversion.
                shift = (x * x + 3 * x + layer) % (q - 1)
                index = labels.index(a)
                pi = (
                    labels[(index + shift) % (q - 1)]
                    if layer == 0
                    else labels[(-index + shift) % (q - 1)]
                )
                if mul(pi, b) == power(det(x, y), q + 1):
                    mask |= 1 << ri
                    drop = (
                        (affine and y == size)
                        or remove
                        and (
                            (ri * 17 + ci * 7 + layer * 11) % 13 in (0, 1)
                            or (layer == 1 and ci == 3)
                        )
                    )
                    if drop:
                        deleted.append((layer, ci, ri))
                    else:
                        retained |= 1 << ri
            full[layer].append(mask)
            kept[layer].append(retained)
    rowcols = [
        [
            sum(1 << ci for ci in range(n) if kept[block][ci] >> ri & 1)
            for ri in range(len(rows))
        ]
        for block in range(2)
    ]
    # Direct enumeration of every four-row set, without circle assumptions.
    direct = 0
    for rr in combinations(range(len(rows)), 4):
        common = []
        for block in range(2):
            mask = (1 << n) - 1
            for ri in rr:
                mask &= rowcols[block][ri]
            common.append(mask.bit_count())
        direct += comb(common[0], 2) * comb(common[1], 2)
    charge = Counter()
    plane_copies = 0
    triples = 0
    sum_d = 0
    for c0 in range(n):
        for c1 in range(n):
            sampled = [c0, c1]
            mask = kept[0][c0] & kept[1][c1]
            rr = list(bits(mask))
            require(len({rows[r][0] for r in rr}) == len(rr))
            m = len(rr)
            sum_d += m
            planes = {
                circles[tuple(sorted(rows[r][0] for r in t))]
                for t in combinations(rr, 3)
            }
            exceptional = ordinary = 0
            for plane in planes:
                inside = [r for r in rr if plane >> rows[r][0] & 1]
                l = len(inside)
                ordered = l * (l - 1) * (l - 2)
                if any(plane >> columns[c][0] & 1 for c in sampled):
                    exceptional += ordered
                    continue
                # Find conjugates by three row incidences, independently of geometry.
                conjugates = []
                for layer, c in enumerate(sampled):
                    match = [
                        j
                        for j in range(n)
                        if all(full[layer][j] >> r & 1 for r in inside[:3])
                    ]
                    require(len(match) == 2 and c in match)
                    other = next(j for j in match if j != c)
                    require(all(full[layer][other] >> r & 1 for r in inside))
                    conjugates.append(other)
                if l >= 4:
                    ordinary += ordered
                u = 0
                missing = 0
                for r in inside:
                    failures = [
                        (layer, other, r)
                        for layer, other in enumerate(conjugates)
                        if not (kept[layer][other] >> r & 1)
                    ]
                    if failures:
                        missing += 1
                        for edge in failures:
                            charge[edge] += (l - 1) * (l - 2)
                    else:
                        u += 1
                plane_copies += comb(u, 4)
                if l >= 4:
                    require(
                        ordered <= 4 * missing * (l - 1) * (l - 2) + 384 * comb(u, 4)
                    )
            require(m * (m - 1) * (m - q - 3) <= exceptional + ordinary)
            triples += ordinary
    require(plane_copies == 4 * direct)
    require(set(charge) <= set(deleted))
    # A deletion fixes a partner column, circle, and ordered other two rows.
    bound = 2 * q**4
    require(all(v <= bound for v in charge.values()))
    if not remove and not affine:
        expected = sum(
            sum(mask >> ri & 1 for mask in full[0])
            * sum(mask >> ri & 1 for mask in full[1])
            for ri in range(len(rows))
        )
        require(expected == sum_d)
        require(sum_d == len(directions) * (q - 1) * q**4)
    return {
        "q": q,
        "affine": affine,
        "irregular_deletions": remove,
        "rows": len(rows),
        "columns_per_layer": n,
        "deletions": len(deleted),
        "copies": direct,
        "plane_copy_count": plane_copies,
        "ordinary_ordered_triples": triples,
        "max_charge": max(charge.values(), default=0),
        "charge_bound": bound,
    }


def main():
    results = [
        check(q, affine, remove)
        for q in (3, 4)
        for affine in (False, True)
        for remove in (False, True)
    ]
    print(json.dumps({"status": "PASS", "cases": results}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
