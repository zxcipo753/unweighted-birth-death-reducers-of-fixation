from fractions import Fraction as F
from math import lcm
from struct import iter_unpack


def graphs(n):
    with open("census/g%d.bin" % n, "rb") as f:
        for (a,) in iter_unpack("<Q", f.read()):
            yield a, unpack(n, a)


def unpack(n, a):
    b = [[] for _ in range(n)]
    for i in range(n - 1, 0, -1):
        for j in range(i - 1, -1, -1):
            if a & 1:
                b[i].append(j)
                b[j].append(i)
            a >>= 1
    return b


def weak(b):
    n = len(b)
    d = list(map(len, b))
    u = lcm(*d)
    h = [u // k for k in d]
    T = [sum(h[j] for j in a) for a in b]
    pairs = [(i, j) for i in range(n) for j in range(i)]
    end = len(pairs)
    idx = {(i, j): k for k, (i, j) in enumerate(pairs)}
    idx.update({(j, i): k for k, (i, j) in enumerate(pairs)})
    M = []
    for i, j in pairs:
        row = [0] * (end + 1)
        row[idx[i, j]] = T[i] + T[j]
        row[-1] = u
        for x, y in ((i, j), (j, i)):
            for z in b[x]:
                if z != y:
                    row[idx[z, y]] -= h[z]
        M.append(row)
    M.append([2 * h[i] * h[j] if j in b[i] else 0 for i, j in pairs] + [0])
    # Bareiss elimination
    last = 1
    for k in range(end):
        row = M[k]
        v = row[k]
        for i in range(k + 1, end + 1):
            a = M[i]
            t = a[k]
            a[k + 1 :] = [
                (x * v - y * t) // last for x, y in zip(a[k + 1 :], row[k + 1 :])
            ]
        last = v
    return F(-M[-1][-1], n * last * u * sum(h))


def L0(b):
    n = len(b)
    d = list(map(len, b))
    u = lcm(*d)
    h = [u // k for k in d]
    full = (1 << n) - 1
    f = [0] * (full + 1)
    f[-1] = F(1)
    for mask in range(full - 1, 0, -1):
        loss = 0
        gain = 0
        for i in range(n):
            if not (mask >> i) & 1:
                v = sum(h[j] for j in b[i] if (mask >> j) & 1)
                loss += sum(h[i] for j in b[i] if (mask >> j) & 1)
                if v:
                    gain += v * f[mask | 1 << i]
        f[mask] = gain / loss
    return sum(f[1 << i] for i in range(n)) / n


if __name__ == "__main__":
    for n in range(2, 9):
        base = F(n - 1, 2 * n)
        counts = [[0] * 3 for _ in range(3)]
        for a, b in graphs(n):
            w = weak(b)
            ell = L0(b)
            i = (w > base) - (w < base) + 1
            j = (ell > 1) - (ell < 1) + 1
            if (n <= 6 and i == 0) or (i == 1 and len(set(map(len, b))) > 1):
                print(n, a, b, w, ell, flush=True)
            counts[i][j] += 1
        print(n, counts, flush=True)
