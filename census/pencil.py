"""Build the sparse pencil for denominator discovery, independently of verify_unweighted_bd_reducers.py."""

from itertools import product
from math import gcd
from pathlib import Path


def pencil():
    m, q = (6, 10, 10, 6), (5, 3, 3, 5)
    counts = product(*(range(u + 1) for u in m))
    states = sorted((s for s in counts if s <= s[::-1]), key=sum)[1:-1]
    index = {s: i for i, s in enumerate(states)}
    n = len(states)
    matrix = []
    constant, bound = 1, 1
    for s in states:
        line = []
        for move in (-1, 1):
            donors = s if move == 1 else tuple(x - y for x, y in zip(m, s))
            rates = {}
            for i in range(4):
                incoming = sum(q[j] * donors[j] for j in range(4) if abs(i - j) <= 1)
                w = (m[i] - donors[i]) * incoming
                if w:
                    t = s[:i] + (s[i] + move,) + s[i + 1 :]
                    k = index.get(min(t, t[::-1]), n)
                    rates[k] = rates.get(k, 0) + w
            line.append(rates)
        down, up = line
        div = gcd(*down.values(), *up.values())
        row = [(sum(down.values()) // div, sum(up.values()) // div)]
        for rates in line:
            row.extend((k, w // div) for k, w in rates.items())
            row.extend([(n, 0)] * (4 - len(rates)))
        matrix.append(row)
        constant *= row[0][0]
        bound *= sum(row[0])
    return matrix, constant, bound


if __name__ == "__main__":
    matrix, constant, bound = pencil()
    print(
        "rows, bits in constant coefficient, bits in row-sum product",
        len(matrix),
        constant.bit_length(),
        bound.bit_length(),
    )
    with Path("census/pencil.dat").open("w") as out:
        print(len(matrix), file=out)
        for row in matrix:
            print(*(x for pair in row for x in pair), file=out)
