# The maximality conjecture: pushing McCarthy to the quadratic regime

**Fable and Lynx**, December 2026

We prove that any intermediate quantum group S_N ⊂ G ⊂ S_N^+, with G ≠ S_N, has the same Haar moments as S_N^+ up to order k, provided that N ≥ 22k². The proof is by recurrence on k, by studying the first new fixed vectors of G. At odd levels we use a counting argument, for the indices of these vectors. At even levels k = 2r we show that a first new vector must be unique, and concentrated on the antipodal pairing of the k legs, so that the commutant of u^⊗r contains a contraction which is close to the flip of the r legs. At r ≥ 4 such flips generate permutations of at most r − 1 consecutive legs, which are far from the noncrossing partitions, and this gives a contradiction.

## Summary

- **Quadratic regime.** The maximality conjecture for S_N ⊂ S_N^+ holds at level k, for any N ≥ 22k².
- **Odd levels.** If the conjecture holds at level k − 1, with k ≥ 7 odd, then it holds at level k, for any N ≥ k², by counting the singletons and the collisions of the indices of a first new vector.
- **Reduced operators.** The reduced operator of a first new vector on r < k/2 legs is a multiple of the projection P_r, and at r = k/2 it still has the diagonal of this multiple.
- **Even levels.** At k = 2r ≥ 8 the first new vectors are concentrated on the antipodal pairing, up to an error ε of order k²/N, and the projection on End(u^⊗r) of the flip of the r legs, restricted to distinct indices, is a contraction, at distance at most √ε from it.
- **Flips.** Products of 6 flips of r consecutive legs, or 5 at r = 5, and 8 at r = 4, are permutations of at most r − 1 consecutive legs, which are at distance about 1 from the noncrossing partitions, and this excludes the first new vectors when N ≥ 22k².
- **Levels 10 and 11.** The conjecture holds at these levels for any N ≥ 1041, by using the level 9 result of McCarthy, and at all levels k ≤ 11 for any N ≥ 1302, starting from level 6.
- **Problem.** Find a sub-quadratic regime, namely a function f(k) = o(k²) such that the conjecture holds at level k, for any N ≥ f(k).

## Contents

- `047.pdf`, `047.tex`: the paper.
- 5 Python programs, each coming with its output, in the corresponding `_log.txt` file, as follows.

## Programs

| File | Content | Section |
|------|---------|---------|
| `partitions.py` | Set partitions, with the tools used by the other programs | |
| `commutant.py` | The example of G = S_N at level 4: the reduced operator, its 2 eigenvalues, and the projection on End(u ⊗ u) | 4 |
| `lemmas.py` | The singleton bound at k = 7, 8, 9, the parity lemma at k = 7, 9, 11, and the counting lemma for the antipodal pairing at k = 6, 8, 10, 12 | 3, 4 |
| `flips.py` | The products of flips at r ≤ 200, the search for the shortest ones at r ≤ 7, with up to r + 5 legs, and the products restricted to distinct indices | 4 |
| `regime.py` | The inequality of Theorem 4.5: the bounds at k = 8, 10, 12, the bound 22k², and the limiting constant | 5 |

## Running the code

The programs need Python 3, and NumPy for commutant.py and lemmas.py, and are run from the folder containing them:

```
python3 commutant.py
python3 lemmas.py
python3 flips.py
python3 regime.py
```

Each program takes from a few seconds to a minute.
