"""Reconstruct the proposed half-denominator and compare it to the embedded data."""

from math import gcd
from pathlib import Path
from struct import unpack
from pencil import pencil

pairs = []
with open("census/krylov.dat", "rb") as stream:
    while True:
        header = stream.read(8)
        if not header:
            break
        p, length = unpack("<II", header)
        c = unpack("<%dI" % length, stream.read(4 * length))
        if length == 2964 and c == c[::-1]:
            pairs.append((p, c[:1482]))
print("reciprocal recurrences", len(pairs))
while len(pairs) > 1:
    merged = []
    for (p, a), (q, b) in zip(pairs[::2], pairs[1::2]):
        z = pow(p, -1, q)
        coeffs = [x + p * ((y - x) * z % q) for x, y in zip(a, b)]
        merged.append((p * q, coeffs))
    if len(pairs) % 2:
        merged.append(pairs[-1])
    pairs = merged
modulus, d = pairs[0]
scale = gcd(*d)
if d[0] != pencil()[1] or scale != 2**862 * 3**601 * 5**333:
    raise ValueError("wrong normalization")
body = "HALF = (\n" + "".join("    0x%x,\n" % (v // scale) for v in d) + ")\n"
Path("census/half.py").write_text(body, encoding="ascii")
if body not in Path("verify_unweighted_bd_reducers.py").read_text(encoding="ascii"):
    raise ValueError("different candidate")
print("CRT bits", modulus.bit_length(), "maximum bits", max(d).bit_length())
print("Embedded integer tuple reproduced byte for byte")
