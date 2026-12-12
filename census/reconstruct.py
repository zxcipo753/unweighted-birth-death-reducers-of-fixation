"""Print one exact slope from a valid connected graph code emitted by generate.cpp."""

import sys
from fractions import Fraction
from subprocess import check_output


def slope(n, code):
    text = check_output(["census/derivatives", "1", str(n), str(code)], text=True).strip()
    if text == "regular":
        return Fraction(n - 1, 2 * n)
    p, h, b, *digits = map(int, text.split())
    modulus = p ** len(digits)
    residue = sum(v * p**i for i, v in enumerate(digits))
    bnum = 1 << (b + 30)
    bden = 1 << b
    if modulus <= 2 * bnum * bden:
        raise ValueError("insufficient precision")
    x, y, u, v = modulus, residue, 0, 1
    while y >= bnum:
        q, r = divmod(x, y)
        x, y, u, v = y, r, v, u - q * v
    if not 0 < v < bden or (residue * v - y) % modulus:
        raise ValueError("no reconstruction")
    return Fraction(y, v * n * h)


if __name__ == "__main__":
    print(slope(int(sys.argv[1]), int(sys.argv[2])))
