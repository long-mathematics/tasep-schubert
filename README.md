# Schubert coefficients for the inhomogeneous TASEP

Christopher D. Long, *A graded counting rule and exact Schubert multiplicities for the inhomogeneous TASEP on a ring*. Published by [Hexagon, 2612.06708v1](https://hexagonmath.org/2612.06708) on December 23, 2026 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[Paper (PDF)](paper/tasep.pdf) · [LaTeX source](paper/tasep.tex) · [Audit and priority record](AUDIT.md)

On a ring, adjacent particles with labels $i<j$ swap at rate $x_i+u_{n+1-j}$. After dividing the normalized stationary weight by all its jump-rate factors, how many times does a given pair of Schubert polynomials occur?

The combined paper gives a finite counting rule and a proof of [Defant's Conjecture 6.1](https://arxiv.org/abs/2612.35056). It also gives a grading. For instance, the two occurrences singled out in Section 6 of Defant's paper have different degrees.

$$
c^{13524}_{13452,13542}(q)=1+q.
$$

The original coefficients are obtained at $q=1$. The grading comes from the construction and does not presume a deformation of the Markov chain.

## Earlier working notes

The combined paper supersedes these drafts. It proves the graded multiplicity formula directly using the trace and includes the verified references.

* [A positive counting rule](schubert-trace.pdf) ([TeX](schubert-trace.tex)). Complete the Vandermonde, temporarily give the extra letters their own alphabet, then take a trace. The degree bound makes the calculation finite. Each object consists of two permutation labels and two of Lam's odd source words. Section 4 gives the rule, and Section 6 works out the example above.
* [Exact multiplicities](tasep-multiplicity.pdf) ([TeX](tasep-multiplicity.tex)). For a cyclic representative beginning with 1, the reduced expansion is multiplicity-free exactly when the inverse has at most one descent. The trace note sharpens the explicit witness to $1+q+\cdots+q^t$. Every multiplicity from 2 through $n-2$ occurs already with two inverse descents.
* [Audit and priority](AUDIT.md). Proof dependencies, separate computational checks, limitations and literature as of December 23, 2026.

## Count the two objects

Use Python 3.10 or later, with no third-party dependencies. Permutations have one-based values and trailing fixed points are optional. The empty tuple denotes the identity.

```python
from positive import coefficient, objects

args = ((1, 3, 5, 2, 4), (1, 3, 4, 5, 2), (1, 3, 5, 4, 2))
assert coefficient(*args) == {0: 1, 1: 1}
for degree, beta, gamma, left, right in objects(*args):
    print(degree, beta, gamma, left, right)
```

Each record contributes one copy in the indicated degree. The last two entries are words in zero-based coordinates. The reference implementation enumerates placements and tests binary row independence. It can be expensive even for short permutations. For larger examples use the signed computation in [audit.py](audit.py) or the sparse trace in [trace_check.py](trace_check.py).

## Reproduce the checks

Run with assertions enabled from the repository root.

```sh
python positive.py
python placement_check.py
python audit.py
python trace_check.py
python check_tasep.py
```

The scripts print totals and fail on disagreement. Rebuild the combined paper with two runs of pdfLaTeX on [paper/tasep.tex](paper/tasep.tex). The sources use standard TeX Live packages.

## Scope

The counting rule gives a weighted formula for both alphabets as requested in [Kim and Williams, Problem 11.1](https://people.math.harvard.edu/~williams/papers/Evil.pdf). A local multiline-queue model, the double-Schubert expansion in Problem 11.3 and the one-alphabet classification in Defant's Question 6.2 remain separate problems. The programs are research implementations.
