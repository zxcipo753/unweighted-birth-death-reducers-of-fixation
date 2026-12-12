# An unweighted reducer of fixation for Birth–death updating

**Qian Peng** · [ORCID 0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485) · [Corresponding author](mailto:qianpeng@student.unimelb.edu.au)  
**Peiwei Wu** · [ORCID 0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)

[Manuscript](main.tex) · [Standalone certificate](verify_unweighted_bd_reducers.py) · [Census and reconstruction](census/)

## Exact fixation gap

Take four disjoint cliques of sizes **6, 10, 10, 6** in order. Join each consecutive pair completely. The resulting simple undirected graph has 32 vertices, 340 edges and degrees 15 and 25.

Under Moran Birth–death updating from one uniformly placed mutant, this graph $G=G_{6,10}$ has strictly smaller fixation probability than the complete graph for every positive fitness other than one. [woud420](https://github.com/woud420/left-to-solve-biology/blob/22a7dab7e95a4e978d2c11f47a14e01444fdb143/evidence/bd-reducers-of-fixation-exist/woud420-5/README.md) independently disclosed the same graph earlier on December 12, 2026. Our result is an exact determinant-normalized formula for the entire curve. With $m_N(r)=r^{N-1}/(1+r+\cdots+r^{N-1})$, the gap is

$$
m_{32}(r)-\rho_G(r)=\frac{r^{31}(r-1)^2C(r)}{D(r)}.
$$

The degrees of $C$ and $D$ are 2,959 and 2,994. All 2,960 monomial coefficients of $C$ and all 2,995 of $D$ are **strictly positive integers**. At neutrality the curves agree in value and slope, with $m_{32}''(1)-\rho_G''(1)=2263715/337765436$. The endpoint coefficients are $C_2=2951/596400$ and $L_0=1-C(0)/D(0)$. The reduced denominator of $L_0$ has 2,815 bits.

## Earlier results and the exact census

[Allen et al. (2020)](https://doi.org/10.1371/journal.pcbi.1007529) posed the Bd reducer question. [Sungwoo Kang (2026)](https://doi.org/10.5281/zenodo.24810592) settled the weighted undirected case and explicitly left the unweighted case open. The seven-row calculation in the paper reproduces Kang’s weighted diamond $G(2,2,6)$.

On December 12, 2026, [woud420/left-to-solve-biology](https://github.com/woud420/left-to-solve-biology) published the following results. Times are UTC. [Left to Solve Biology PR #316](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/316) cited the constructions at 06:29:55.

- [01:44 · e67f4c9f](https://github.com/woud420/left-to-solve-biology/blob/e67f4c9f0f724adeba61071d96e912ed1756c79c/evidence/bd-reducers-of-fixation-exist/woud420-4/README.md) excluded reducers through order ten by a high-fitness filter followed by derivative checks on the remaining graphs.
- [02:54 · 22a7dab7](https://github.com/woud420/left-to-solve-biology/blob/22a7dab7e95a4e978d2c11f47a14e01444fdb143/evidence/bd-reducers-of-fixation-exist/woud420-5/README.md) used Bernstein interval comparisons for $G_{6,10}$ to bound $1-\rho_G/m_{32}$ below by $(1-r)^2/10$ for $0<r<1$ and $(r-1)^2/(210r^4)$ for $r>1$.
- [02:57 · 0b204ccd](https://github.com/woud420/left-to-solve-biology/blob/0b204ccd0bb6b063d72a4fb201b27aec7424d3a7/evidence/bd-reducers-of-fixation-exist/woud420-6/README.md) parametrized all neutral tangencies for the symmetric four-clique path $(a,b,b,a)$ and certified strict reduction for both solutions, $(6,10)$ on 32 vertices and $(21,15)$ on 72.
- [04:06 · 79f673f5](https://github.com/woud420/left-to-solve-biology/blob/79f673f5bb520772d6ca214d8740096c0b6b53db/evidence/bd-reducers-of-fixation-exist/woud420-8/README.md) extended the construction to three and four arms, giving reducers of orders 51 and 40, respectively.

Our Theorem 2 classifies the neutral slope of **every one of the 11,989,763** connected simple graphs of orders 2 through 10 up to isomorphism, including those eliminated by the high-fitness filter. Exact $p$-adic Hensel lifting determines each nonregular slope as a rational number. Integer residual bounds certify its sign relative to $(N-1)/(2N)$. Only the 221 regular graphs match the benchmark. This recovers all of [Allen et al. (2021), Table 2](https://doi.org/10.1371/journal.pcbi.1008695) in exact arithmetic and extends [Kang (2026), Corollary 3.3](https://doi.org/10.5281/zenodo.24810592) beyond order seven.

For **connected simple loopless undirected unweighted graphs under uniform initialization**, the minimum order of a Bd reducer remains in **[11, 32]**.

The paper also gives an asymmetric weighted loopless directed graph with exactly the same fixation curve and a four-vertex unit-weight looped diamond $H(1,1)$ that strictly reduces fixation. Proposition 6 gives a short logarithmic proof of [Allen et al. (2015), Result 3, Theorem 5](https://doi.org/10.1371/journal.pcbi.1004108). Under temperature initialization the neutral fixation probability is at most $1/N$, with equality exactly for isothermal graphs.

## Verify the 32-vertex example

Run either command from the repository root with Python 3.9 or later. The verifier imports only `fractions.Fraction` and contains all 1,482 certificate integers. No installation, network access or census data are needed.

```sh
python3 -W error -I -B verify_unweighted_bd_reducers.py
python3 -O -W error -I -B verify_unweighted_bd_reducers.py
```

A successful run exits with status zero and prints `PASS` on the final line. Both modes perform the same checks.

The verifier rebuilds the labelled graph and cut rates, checks the meeting times on all 496 pairs, and solves integer coefficient equations on 3,001 transient orbits. The rank loss at $r=-1$ forces the common factor $(1+r)^{38}$ in the singleton numerator and determinant. Reflection of residuals recovers the upper half of the equations after a direct central check. Coprimality of the resulting fixation numerator and denominator modulo 65521 and the constant term fix the normalization. The verifier checks the gap factorization, coefficient signs, endpoint recursions and both four-vertex examples. The generalized Sturm chain is a redundant consistency check that uses coefficient positivity.

The manuscript proves the Markov-chain identities, lumpability, rank bound, residual symmetry and sign implications. The existence proof is independent of the exhaustive census and the modular search.

## Reproduce the census

The following commands use a Unix-like shell, a little-endian host, Python 3.9 or later and a C++17 compiler with 128-bit integer support. Run the blocks in order in one shell. The first block makes a temporary working copy so generated tables and executables stay outside the checkout.

```sh
work=$(mktemp -d)
cp -R census "$work/census"
cp verify_unweighted_bd_reducers.py "$work/"
cd "$work" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/census"
for name in generate scan derivatives low blocks krylov
do
    clang++ -O3 -std=c++17 "census/$name.cpp" -o "census/$name" || exit 1
done
```

All six programs share the argument and file checks in [`census/io.hpp`](census/io.hpp). They accept 1–128 workers where applicable. The graph tables cover orders 2–10. Generate representatives before running the comparisons. The worker counts below reproduce the partition used for the modular derivative checksums.

```sh
./census/generate || exit 1
./census/scan 5 || exit 1
./census/low 5 || exit 1
./census/derivatives 6 || exit 1
python3 -B census/reconstruct.py 5 823
python3 -B census/reconstruct.py 7 410319
python3 -B census/small.py
```

- `generate` canonicalizes graphs and selects connected representatives.
- `scan` certifies slope signs by integer bounds and clears denominators for the large-fitness coefficient.
- `low` bounds the invasion coefficient by outward integer rounding.
- `derivatives` computes exact rational slopes in modular form by Hensel lifting. `reconstruct.py` recovers ordinary fractions for the specified order and graph code.
- `small.py` independently uses fraction-free elimination and exact subset recursions through order eight.

`scan` and `low` exit with a nonzero status if any comparison is inconclusive. The expected slope totals are 675,408 below, 221 equal and 11,314,134 above the complete-graph slope. All equalities occur on regular graphs.

## Reproduce the structured search

The optional symbolic cross-check in `family.py` requires SymPy. The `blocks` program accepts 2–6 modules and total orders up to 400. The four searches count parameter assignments, which can include isomorphic graphs.

```sh
./census/blocks 2 400 1 3
./census/blocks 3 90 1 3
./census/blocks 4 42 1 4
./census/blocks 5 30 0 5
python3 -B census/family.py
```

The Laplacian of each regular vertex-transitive module lets us eliminate its internal meeting times. Among 226,840,799 nonregular assignments on two to five modules in the displayed ranges, only $G_{6,10}$ survives. The separate symbolic calculation checks the bordered determinant and finds $(6,10)$ and $(21,15)$ in the box $2\le a,b\le100$. It tests tangency only. The full classification and strict reduction at order 72 are due to [woud420](https://github.com/woud420/left-to-solve-biology/blob/0b204ccd0bb6b063d72a4fb201b27aec7424d3a7/evidence/bd-reducers-of-fixation-exist/woud420-6/README.md).

## Rebuild the certificate integers

This optional calculation constructs a candidate denominator from modular recurrences over 980 primes. The `krylov` program accepts 1–980 primes. Use all 980 for reconstruction. The standalone verifier validates the candidate directly against the graph.

```sh
python3 -B census/pencil.py
./census/krylov 980 5
python3 -B census/crt.py
python3 -W error -I -B census/digests.py
python3 -I -B census/astcheck.py
```

`crt.py` reconstructs the half-array and compares it with the embedded integers. `digests.py` prints the reduced fraction for $L_0$ and the four polynomial SHA-256 digests listed in the manuscript. Each digest uses ascending coefficients in lowercase hexadecimal without prefixes, one integer per line with a final line feed. `astcheck.py` audits the syntax of the standalone verifier.
