"""Optional symbolic check of the integer condition in Section 3 (requires SymPy)."""

from sympy import symbols, Matrix, factor, linear_eq_to_matrix

a, b = symbols("a b", positive=True)
x, y = 1 / (a + b - 1), 1 / (a + 2 * b - 1)
A, B, C, D, E, F = symbols("A B C D E F")
eq = [
    2 * ((x + b * y) * A - b * y * C) - 1,
    2 * ((y + a * x + b * y) * B - a * x * C - b * y * F) - 1,
    (2 * b * y + a * x) * C - (b - 1) * y * B - (a - 1) * x * A - b * y * D - 1,
    (2 * b * y + a * x) * D - b * y * F - a * x * E - b * y * C - 1,
    2 * b * y * (E - D) - 1,
    2 * ((a * x + b * y) * F - a * x * D - (b - 1) * y * B) - 1,
]
M, h = linear_eq_to_matrix(eq, [A, B, C, D, E, F])
r = Matrix(
    [
        [
            2 * a * x * x * (a - 1),
            2 * b * y * y * (b - 1),
            4 * a * b * x * y,
            0,
            0,
            2 * b * b * y * y,
        ]
    ]
)
d = (
    M.row_join(h)
    .col_join(r.row_join(Matrix([[(a * x + b * y) * (2 * a + 2 * b - 1)]])))
    .det(method="domain-ge")
)
j = (
    a * (a - 1) ** 2
    + a * b * (5 * a - 6)
    + 6 * a * b**2
    - (a - 1) * b**3
    - 2 * b**2
    + b
)
expected = (
    -32
    * a
    * b**3
    * (a**2 + 3 * a * b - a + b**2 - b)
    * (a**2 + 5 * a * b - a + 3 * b**2 - 3 * b)
    * x**5
    * y**7
    * j
)
if factor(d - expected) != 0:
    raise ValueError("bordered determinant")
print("integer solutions for 2 <= a,b <= 100")
print(
    [
        (i, k)
        for i in range(2, 101)
        for k in range(2, 101)
        if i * (i - 1) ** 2
        + i * k * (5 * i - 6)
        + 6 * i * k * k
        - (i - 1) * k**3
        - 2 * k * k
        + k
        == 0
    ]
)
