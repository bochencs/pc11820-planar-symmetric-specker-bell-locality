"""Exact trinary one-sided polytope check for the PC11820 argument."""

from itertools import combinations, permutations, product
from math import gcd


def primitive(ray):
    divisor = gcd(*ray)
    return tuple(k // divisor for k in ray)


def normal(blocks):
    return primitive(tuple(a - b for row in blocks[:2] for a, b in zip(row, blocks[2])))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def expected():
    positivity, pairs, triples, upper = (set() for _ in range(4))
    for i, o, sign in product(range(3), range(3), (-1, 1)):
        blocks = [[0] * 4 for _ in range(3)]
        blocks[o][0] = -1
        blocks[o][i + 1] = -sign
        positivity.add(normal(blocks))
    for size, family in ((2, pairs), (3, triples)):
        for axes in combinations(range(3), size):
            for signs in product((-1, 1), repeat=size):
                z = [2 - size, 0, 0, 0]
                for i, sign in zip(axes, signs):
                    z[i + 1] = sign
                for mask in range(1, 7):
                    family.add(normal([z if mask >> o & 1 else [0] * 4 for o in range(3)]))
    for signs in product((-1, 1), repeat=3):
        for order in permutations(range(3)):
            blocks = [[-1, 0, 0, 0] for _ in range(3)]
            for i, o in enumerate(order):
                blocks[o][i + 1] = -signs[i]
            upper.add(normal(blocks))
    print('positivity, pairs, triples, upper:', *(len(f) for f in (positivity, pairs, triples, upper)))
    return positivity | pairs | triples | upper


def facets():
    # Each row records two equal scores. The second vector is their
    # common score minus the third, required to be nonnegative.
    rows = []
    for s in product((-1, 1), repeat=3):
        d = (1,) + s
        scores = [d + (0,) * 4, (0,) * 4 + d, (0,) * 8]
        for a, b in combinations(range(3), 2):
            row = tuple(x - y for x, y in zip(scores[a], scores[b]))
            higher = tuple(x - y for x, y in zip(scores[a], scores[3 - a - b]))
            rows.append((row, higher))

    def search(start, basis, active):
        if len(basis) == 1:
            for side in (1, -1):
                ray = tuple(side * x for x in basis[0])
                if all(dot(test, ray) >= 0 for test in active):
                    yield primitive(ray)
            return
        for i in range(start, len(rows) - len(basis) + 2):
            row, higher = rows[i]
            values = [dot(row, v) for v in basis]
            if not any(values):
                continue
            pivot = next(j for j, w in enumerate(values) if w)
            reduced = []
            for j, w in enumerate(values):
                if j == pivot:
                    continue
                if not w:
                    reduced.append(basis[j])
                else:
                    reduced.append(primitive(tuple(values[pivot] * a - w * b
                                                   for a, b in zip(basis[j], basis[pivot]))))
            yield from search(i + 1, reduced, active + [higher])

    unit = [tuple(int(i == j) for i in range(8)) for j in range(8)]
    return set(search(0, unit, []))


if __name__ == '__main__':
    predicted = expected()
    found = facets()
    assert found == predicted, (found - predicted, predicted - found)
    print(f'Exact match for all {len(found)} oriented facets.')
