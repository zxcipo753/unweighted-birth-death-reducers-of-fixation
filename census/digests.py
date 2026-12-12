"""Recreate polynomial digests from the standalone solver in the parent directory."""

from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import verify_unweighted_bd_reducers as v


def digest(polynomial):
    h = sha256()
    for c in polynomial:
        h.update(("%x\n" % c).encode("ascii"))
    return h.hexdigest()


g = v.graph32()
rows, bar = v.orbit_rows(g)
a, b = v.large_solution(rows, bar)
q, d = v.gap_factor(a, b, 32)
for name, poly in [("A", a), ("B*", b), ("Q", q), ("D", d)]:
    print(name, len(poly) - 1, digest(poly), flush=True)
print("Exact L0", v.F(a[31], b[0]))
