# Audit and priority record

December 23, 2026. This is a second derivation and computational audit conducted in the same research session. It has no external referee sign-off or new Lean formalization. The two proofs use Defant's Proposition 3.1 as input. Neither uses his positivity conclusion to assert that a signed count must be nonnegative.

## Combined manuscript review

The self-contained [manuscript](paper/tasep.tex) supersedes the two notes. The graded repeated-letter identity is now a direct application of the monomial trace after truncation. Each monomial introduced in the first $t$ slots commutes with every divided difference at an index greater than $a$ since $t\le a$. The prefix operators touch no appended letters. This justifies the order of substitution before the prefix operators. In the case of at most one inverse descent the absence of returns gives a direct proof by ordinary divided differences.

The nine bibliography entries were checked against the primary sources or their author records. In particular, Kim–Williams is the full paper [2106.13378v2](https://arxiv.org/abs/2106.13378v2), not the short conference paper. Macdonald's equations (4.13), (4.15)–(4.16), (6.3) and (6.14) support the basis, transition, splitting and dominant formulas. The counting rule uses Lam v2, Theorem 1.3, Bergeron–Sottile's arXiv Theorem 4.6.1 and Sottile's Theorem 1, part II. The arXiv statement numbers are used throughout. The earlier priority search was repeated for recent work on the two-alphabet model, trace and multiplicity question. The provisional conclusion below is unchanged.

The five programs passed again before deposit. The combined paper built in two pdfLaTeX passes with shell escape disabled, ten pages, no unresolved citations or references. All nine external links and the rendered pages were checked. Source SHA-256 is `b867108e7305b5ca68d1f40d37f2708f3f5bcd13955dc514a821f2b44caee13a`.

## Deposit and publication

Hexagon received **2612.06708** on December 23, 2026 at 19:32 UTC. The private pdfLaTeX preview compiled successfully. The deposit used Christopher D. Long, math.CO, MSC 05E05 and 60K35, CC BY 4.0, primarily AI-generated text and no parts checked and understood by a human. The sole file was `tasep.tex` from commit `f8ccd59ac4f8258df053109404870e68e75682a5`. The receipt reports SHA-256 `42a8fa1b220efa7cb09c9087602ae7256ad96d09ccd5e59c718d438fe91e2479` for the Hexagon package, distinct from the hash of the individual source file. Hexagon published [version 1](https://hexagonmath.org/2612.06708) on December 23, 2026.

## Proof checks

1. **Orientation and normalization.** The Lehmer code of the permutation on the move side is $c_j=n-j+\lambda_j$. The double Schubert index on the particle side is its inverse. With right-to-left composition the residual permutation is $\rho=\sigma C$. In the constant term, the full Vandermonde contributes $j-1$ powers of $z_j$ before normalization and the denominator has $p_j$ factors. Extraction of $z_j^{-1}$ gives the shift $f_j=p_j-j$. Setting $q=1$ cancels exactly the missing pairs.
2. **Order of evaluation.** The extra letters must remain independent until after the open calculation, and the trace uses equal input and output indices. In the monomial basis this is substitution inside the constant term. Substituting into an already integrated expression would lose the dependence on the earlier move variables. Counting choices before summing over later slots is justified by nesting and partial fraction interpolation.
3. **Truncation.** Every transfer goes to a strictly earlier position. The increasing depth weights charge at least one for a returning letter. The last-descent transition moves code mass to the left or preserves it. The resulting bound is on the whole trace at fixed degree. Individual positive summands vanish beyond it by nonnegativity. If there are no returning letters only degree zero occurs.
4. **Positivity.** Trace is invariant under the change from monomials to the integral Schubert basis on each homogeneous piece. Ordinary products, surviving divided differences and the two-color substitution give two structure constants. The extra prefix letter and the two padded blocks in the substitution step enforce strict size bounds. Lam counts independent rows over the two-element field, not individual placements. This is a positive set cardinality with a global parity predicate.
5. **Multiplicity argument.** The endpoint $t=a$ is allowed. Between successive increases of $\lambda$, the construction can select small letters. It is essential to take the last increase within the first affected height block. The first $a$ values of $V$ decrease, its tail after the block is sorted, and later moves at new increases are records. On applying Pieri, changing every one of the first $t$ positions forces all the transition choices in their stated order. The $t+1$ possibilities have distinct degrees in the trace refinement. The direct witness proof uses ordinary transition and Pieri, independently of the general multiplication rule.
6. **Boundary of the conclusions.** Grading is defined after rotating the state to begin with 1. No interpretation as a physical jump parameter is used. Positivity of the two-alphabet spectral series requires removing the indicated outside factors. Nothing here proves positivity of the original unstripped spectral series.

## Exact tests

| Program | Checks completed |
| --- | --- |
| placement_check.py | All 1,115 length-compatible triples in the symmetric group on four letters. The placement algorithm agreed with multiplication of explicit Schubert polynomials. |
| audit.py | Signed graded expansion in all 32 cyclic states for sizes 3, 4 and 5. This gave 1,845 nonzero index pairs and 2,929 nonzero graded terms. After restoring the jump factors at one, every polynomial balance equation and the identity normalization held exactly. |
| trace_check.py | Schubert-basis trace versus signed transfers, including zero rows, for 3, 35 and 1,108 length-eligible rows at sizes 3, 4 and 5. |
| audit.py | Direct odd-word count versus signed transfers in 133 candidate cases through size 4, the highlighted size-5 example, and four additional tests with returning letters up to size 6. Also all 768 graded multiplicity witnesses through size 7. |
| check_tasep.py | Index construction and reduced lengths through size 9. Direct ungraded Vandermonde extraction for all 768 witnesses through size 7, plus Defant's example. |

The generator check uses the original adjacent jumps and the cyclic definition of the omitted jump factors. It is independent of the residue calculation as a criterion for stationarity. Uniqueness for positive rates and the identity normalization fix the weights. The two polynomial evaluators share basic permutation routines and the last-descent Schubert expansion. The direct odd-word enumerator does not use that expansion. No finite check is used to extrapolate to larger sizes.

## Priority and dependencies

* [Kim and Williams, Section 11](https://people.math.harvard.edu/~williams/papers/Evil.pdf) ask for a combinatorial formula with two alphabets. A general weighted construction addresses Problem 11.1. Their Problem 11.3 asks for a different form.
* [Defant, December 21, 2026](https://arxiv.org/abs/2612.35056v1) supplies the two-alphabet positivity theorem, spectral formula, flag interpretation, missing factors, explicit example and multiplicity conjecture. The proof of positivity in that paper has priority.
* [Bergeron and Sottile, Theorem 4.6.1](https://arxiv.org/abs/alg-geom/9703001) give the substitution rule. [Sottile, Theorem 1](https://arxiv.org/abs/alg-geom/9505001) gives the elementary Pieri rule.
* [Spink and Tewari, December 11](https://arxiv.org/abs/2612.18835) and [Lam, December 14, revised December 17](https://arxiv.org/abs/2612.22673v2) give recent nonnegative approaches to ordinary multiplication. Our implementation uses Lam's Theorem 1.3. The trace identity and reduction to structure constants are independent of the choice of multiplication algorithm.
* Related raising operators and geometric positivity occur in [Catalan functions](https://arxiv.org/abs/1804.03701) and [Kato's work](https://arxiv.org/abs/2301.00862). These are relevant context for the graded kernel. We make no general priority claim for the use of raising operators or traces.

Web and arXiv literature searches covered the title and identifier of Defant's preprint, the multiplicity conjecture, two-alphabet TASEP formulas, shuffle substitutions, recent Schubert multiplication rules, and flagged Catalan functions. No earlier source for this finite graded TASEP trace, the two-word construction, or the explicit multiplicity theorem was located. This is a provisional search result, especially given the short interval since Defant's posting. Unindexed manuscripts and simultaneous discoveries remain possible.
