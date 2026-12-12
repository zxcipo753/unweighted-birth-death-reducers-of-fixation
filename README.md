# An unweighted reducer of fixation for Birth–death updating

**Qian Peng** · [ORCID 0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485) · [Corresponding author](mailto:qianpeng@student.unimelb.edu.au)  
**Peiwei Wu** · [ORCID 0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)

[Manuscript](main.tex) · [Standalone certificate](verify_unweighted_bd_reducers.py) · [Census and reconstruction](census/)

## Main result

Take four disjoint cliques of sizes **6, 10, 10, 6** in order. Join each consecutive pair completely. The resulting simple undirected graph has 32 vertices, 340 edges and degrees 15 and 25.

Under Moran Birth–death updating from one uniformly placed mutant, this graph gives the first unweighted example with strictly smaller fixation probability than the complete graph for every positive fitness other than one. Writing $m_N(r)=r^{N-1}/(1+r+\cdots+r^{N-1})$, the exact gap is

$$
m_{32}(r)-\rho_G(r)=\frac{r^{31}(r-1)^2C(r)}{D(r)}.
$$

All 2,960 coefficients of $C$ and all 2,995 coefficients of $D$ are positive integers. The two curves agree in value and slope at one. Their second derivatives differ by $2263715/337765436$.

[Allen et al. (2020)](https://doi.org/10.1371/journal.pcbi.1007529) posed the Bd reducer question. [Sungwoo Kang (2026)](https://doi.org/10.5281/zenodo.24810592) settled the weighted undirected case and explicitly left the unweighted case open. The seven-row calculation in the paper reproduces Kang’s weighted diamond $G(2,2,6)$.

A separate exact census covers all 11,989,763 connected simple graphs of orders 2 through 10 up to isomorphism. Only the 221 regular graphs match the neutral slope. This gives an exact counterpart to [Allen et al. (2021), Table 2](https://doi.org/10.1371/journal.pcbi.1008695) and extends Kang’s exclusion through order ten. The minimum order of an unweighted reducer lies in **[11, 32]**.

The paper also gives an asymmetric loopless directed graph with the same fixation function, a four-vertex unit-weight graph with loops, and a separate result for temperature initialization.

## Verify the 32-vertex example

Run either command from the repository root with Python 3.9 or later. The verifier imports only `fractions.Fraction` and contains all 1,482 certificate integers. No installation, network access or census data are needed.

```sh
python3 -W error -I -B verify_unweighted_bd_reducers.py
python3 -O -W error -I -B verify_unweighted_bd_reducers.py
```

A successful run exits with status zero and prints `PASS` on the final line. Both modes perform the same checks.

The verifier rebuilds the labelled graph and cut rates, checks the meeting times on all 496 pairs, and solves the integer coefficient equations on 3,001 transient orbits. Complementation recovers the upper half of the coefficients. The central residual, coprimality modulo 65521 and the constant term fix the determinant normalization. It checks the gap factorization, coefficient signs, Sturm chains, endpoint recursions and both four-vertex examples.

The manuscript proves the Markov-chain identities, lumpability, rank bound, residual symmetry and sign implications. The existence proof is independent of the exhaustive census and the modular search.

## Reproduce the census

The following commands use a Unix-like shell, a little-endian host, Python 3 and a C++17 compiler with 128-bit integer support. Run the blocks in order in one shell. The first block makes a temporary working copy so generated tables and executables stay outside the checkout.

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

Generate representatives before running the comparisons. The worker counts below reproduce the partition used for the modular derivative checksums.

```sh
./census/generate
./census/scan 5
./census/low 5
./census/derivatives 6
python3 -B census/reconstruct.py 5 823
python3 -B census/reconstruct.py 7 410319
python3 -B census/small.py
```

- `generate` canonicalizes graphs and selects connected representatives.
- `scan` certifies slope signs by integer bounds and clears denominators for the large-fitness coefficient.
- `low` bounds the invasion coefficient by outward integer rounding.
- `derivatives` computes exact rational slopes in modular form by Hensel lifting. `reconstruct.py` recovers ordinary fractions for the specified order and graph code.
- `small.py` independently uses fraction-free elimination and exact subset recursions through order eight.

The expected slope totals are 675,408 below, 221 equal and 11,314,134 above the complete-graph slope. All equalities occur on regular graphs.

## Reproduce the structured search

The optional symbolic cross-check in `family.py` requires SymPy. The four searches count parameter assignments, which can include isomorphic graphs.

```sh
./census/blocks 2 400 1 3
./census/blocks 3 90 1 3
./census/blocks 4 42 1 4
./census/blocks 5 30 0 5
python3 -B census/family.py
```

Of 226,840,799 nonregular assignments, only the four-clique path survives. The symbolic calculation finds $(6,10)$ and $(21,15)$ in the box $2\le a,b\le100$. The second pair establishes tangency only.

## Rebuild the certificate integers

This optional calculation constructs a candidate denominator from modular recurrences over 980 primes. The standalone verifier validates the candidate directly against the graph.

```sh
python3 -B census/pencil.py
./census/krylov 980 5
python3 -B census/crt.py
python3 -W error -I -B census/digests.py
python3 -I -B census/astcheck.py
```

`crt.py` reconstructs the half-array and compares it with the embedded integers. `digests.py` prints the reduced fraction for $L_0$ and the four polynomial SHA-256 digests listed in the manuscript. Each digest uses ascending coefficients in lowercase hexadecimal without prefixes, one integer per line with a final line feed. `astcheck.py` audits the syntax of the standalone verifier.
