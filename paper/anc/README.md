# Finite calculations for thermal Rényi mutual information

Run these commands in this directory with Python 3.13 and Node.js. No third-party packages or input data are needed.

```text
python -I -B audit.py
node --max-old-space-size=128 check.cjs
python -I -B verify.py
node --max-old-space-size=128 crosscheck.cjs
```

Each program prints its results to standard output. The four files in `expected` have the corresponding base names. Compare integer counts exactly. The thermal values are numerical comparisons, so allow rounding in the final printed digits.

| Program | Integer calculations | Numerical calculations |
| --- | --- | --- |
| `audit.py` | Tree hook products, forward growth and position walks with root masks | Decimal Taylor series and matrix squaring for two small Hamiltonians |
| `check.cjs` | Recursive site removal and explicit walks | Jacobi diagonalization of the weak bond and connected ladder blocks |
| `verify.py` | Growth moments, bounded-excursion recursions and powers of shifted matrices | Exponential series for the bond and ladder, Padé approximation for a plaquette and a two-qubit pair |
| `crosscheck.cjs` | Return moments and enumeration of plaquette labels | Unsplit plaquette blocks by Jacobi rotations and analytic parity blocks for the pair |

## Reading the output

- **Growth.** The count labelled “all” includes the choice of an occupied neighbour when a site is added. The tree count uses only the prescribed parent. The extra moment equals the squared norm of the corner vector after applying the integer matrix 8K a total of n−1 times.
- **Walks.** A token returns to the right end in at most 20 steps. For length ℓ and j distinct root edges traversed, the checksum adds (1+ℓ)(1+j)³. The walk of length zero counts once.
- **Weak bond and ladder.** The columns Z, A, B, AB and ratio give the partition function, the two actual marginal probabilities, the coincidence probability and its lift. The 16-state bond uses two-site halves at energy scale 96 and tests nonvacuum. The 1,024-state ladder has three positions and two data bits per lane, with all token configurations summed. It omits the occupation charge and label degrees of freedom.
- **Plaquette.** A free two-by-two square uses the full interaction with R = 1. The order of the three bits is east, north, flip, with the flip bit least significant. Require lower roles on the lower row or upper roles on the upper row, all links off, only the western flip enabled, data 10 and tokens 01 in west-to-east order. Each marginal leaves the other row unrestricted. The moving sectors have 16 data types, with 256 occupied label assignments per type. The outputs give Z−1, the change from the two static vacuum contributions in each moving block divided by exp(−400) after including the charge, and the four probability columns. Omitted static excited traces are at most 129⁴ exp(−32768) in absolute value.
- **Pair.** Denominator d means the coupling is 1/d. The order varies over 1.5, 2 and 3. The final column repeats the measured optimum at order two for that coupling. The basis column gives the divergence obtainable by a product measurement.

These finite examples check the local rules, combinatorics and normalization. The scaling bounds, clustering and analyticity follow from the proofs in the paper.
