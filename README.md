# Exponential Green energy on the sphere at β = 2

This note treats three problems from the same source paper:
- **N = 4 is solved.** The minimizer is the regular tetrahedron.
- **N = 7:** the candidate minimizer has a degenerate Hessian.
- **N = 11 and 13:** numerically, the minimizers are not balanced.

**Problems.**
- [PC-12335](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12335): global optimality of the 4- to 8-point candidates.
- [PC-12336](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12336): must global minimizers satisfy Σ w_j = 0?
- [PC-12337](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12337): is the Hessian at a global minimizer nondegenerate transverse to rotations?

All three come from Hedenmalm and Xie, arXiv:2610.15004.

**Contributor:** JIANG HAN (SKKU SAINT)

| Problem | What is proved | What is only numerical |
|---|---|---|
| PC-12335 | N = 4: the regular tetrahedron is the unique minimizer, B₂ = e⁴/45 | N = 5, 6, 7, 8: every random start ends at the paper's candidate value |
| PC-12336 | N = 4 minimizers are balanced | N = 11, 13: lowest configurations unbalanced; balanced ones higher by 1.1·10⁻⁴ and 4.3·10⁻⁵ |
| PC-12337 | Pentagonal bipyramid (N = 7): Hessian kernel has dimension at least 5, two beyond rotations | the pentagonal bipyramid is the global minimizer |

## Notation

G(x,w) = 1/2 + log(|x−w|/2) gives exp(2G(x,w)) = e·|x−w|²/4. So

B₂(W) = e^N · I(W),  I(W) = ∫ Π_j (1 − x·w_j)/2 dσ(x).

Equivalently, I·(N+1) = f(W) is the squared Bombieri norm of Π_j (a_j z + b_j), where (a_j, b_j) is the unit spinor of w_j. This is the source paper's permanent formula.

Expanding the product and using the sphere moments (odd moments vanish, E[(x·a)(x·b)] = a·b/3, and the four-fold moment is the sum over pairings divided by 15) gives, with g_ij = w_i·w_j:

- N = 3: I = (1 + Σ_{i<j} g_ij/3)/8. The equilateral triangle gives 1/16, the paper's value.
- N = 4: with s = Σ_j w_j, t = |s|² and P = g₁₂g₃₄ + g₁₃g₂₄ + g₁₄g₂₃,

  I = (1/3 + Q)/16,  Q = t/6 + P/15.  (1)

## 1. N = 4 (PC-12335 for N = 4, PC-12336 for N = 4)

**Theorem.** For four points on S², B₂ ≥ e⁴/45. Equality holds exactly for the regular tetrahedron. Hence the tetrahedron is the unique global minimizer up to rotation, and it is balanced.

**Proof.** For each of the three pairings {i,j | k,l} let

- m = (g_ij + g_kl)/2,
- d = g_ij − g_kl,
- v = w_i + w_j − w_k − w_l.

Then:

- Σ m = −1 + t/4, because Σ_{i<j} g_ij = (t − 4)/2.  (2)
- P = Σ (m² − d²/4).  (3)
- d = s·v/2, because g_ij − g_kl = (|w_i+w_j|² − |w_k+w_l|²)/2 and (w_i+w_j) + (w_k+w_l) = s.  (4)
- Σ |v|² = 16 − t, summing |v|² = 4 + 2(g_ij + g_kl) − 2(the other four g) over the three pairings.  (5)

By Cauchy–Schwarz, Σ m² ≥ (1 − t/4)²/3. By (4) and (5), Σ d²/4 ≤ t(16 − t)/16. Therefore

Q ≥ t/6 + (1 − t/4)²/45 − t(16 − t)/240 = 1/45 + 4t/45 + t²/180 ≥ 1/45.

Equality forces t = 0, all m = −1/3 and all d = 0, that is all g_ij = −1/3: the regular tetrahedron. By (1) its value is I = 1/45. ∎

`verify.py` part A checks (1)–(5) and the last identity in exact rational arithmetic on random rational configurations.

## 2. N = 5 to 8 (PC-12335, numerical)

The source paper (Remark 6.4.3) lists the candidates and their values:

| N | candidate | f = I(N+1) |
|---|---|---|
| 5, 6, 7 | bipyramid with a regular (N−2)-gon on the equator | 2^{3−N}/N, i.e. 1/20, 1/48, 1/112 |
| 8 | the paper's square antiprism family, at the root t* | f(t*) |

For N = 8, f(t) = (1−t)⁴/128 + t(1+t)²/280 and t* is the root of 35t³ − 93t² + 121t − 31.

From 150 to 300 random starts per N, every run ended at the candidate value to within 10⁻⁹ (`verify.py` part D). This is numerical evidence only.

## 3. N = 7: degenerate Hessian at the pentagonal bipyramid (PC-12337)

**Proposition.** At the pentagonal bipyramid, the Hessian of B₂ on (S²)⁷ has a kernel of dimension at least 5. Three directions come from rotations. Two more are the latitude modes in which equatorial point k (longitude θ_k = 2πk/5) moves north by ε cos(2θ_k + α).

**Proof.**

*Symmetry.* The configuration has symmetry group D₅h. Decompose the tangent space at the configuration under the horizontal mirror σ_h and under rotation about the axis. The σ_h-odd directions with angular frequency m = ±2 come only from latitude motions of the equatorial points. Longitude motions are σ_h-even. Pole motions carry m = ±1.

So the 2-dimensional space V of these modes is a whole isotypic component. The rotation by 2π/5 acts on V as rotation by 4π/5. The Hessian commutes with it, hence acts on V as a scalar λ.

*Exact computation.* `verify.py` part E computes the Bombieri norm along the modes α = 0, α = −2π/5 and their sum. It works in exact arithmetic in Q(e^{iπ/5}), to second order in ε. The first and the second variation are both exactly 0, so λ = 0. ∎

*Checks of the computation.* It reproduces f = 1/112. For the uniform latitude mode it gives d²log f/|v|² = 4, which matches the eigenvalue 4.0000 of a finite-difference Hessian. The finite-difference Hessian, with steps 10⁻³ and 3·10⁻⁴, has the eigenvalues 0 (five times), 0.2570 (twice), 1.0 (twice), 1.5 (twice), 3.2430 (twice) and 4.0. Along the degenerate modes the energy grows like the fourth power of the step: 3.4·10⁻⁷ at step 0.05 and 5.3·10⁻⁶ at step 0.1.

**Consequence.** If the pentagonal bipyramid is a global minimizer for N = 7, which every numerical search supports and which is the N = 7 case of PC-12335, then the answer to PC-12337 is **no** for (N, β) = (7, 2). For N = 5 and 6 the bipyramid Hessians are nondegenerate transverse to rotations. Their smallest transverse eigenvalues of log f are 0.137 and 0.2.

## 4. N = 11 and 13: unbalanced minimizers (PC-12336, numerical)

Three searches were run from random starts:
- BFGS with no constraint;
- SLSQP with Σ w_j = 0 imposed;
- a penalty continuation up to μ = 10⁸, as an independent check of the balanced searches.

| N | best log f found | its \|Σ w_j\| | best balanced log f found | gap |
|---|---|---|---|---|
| 11 | −8.321032176985 | 0.0175 | −8.320918284425 | 1.14·10⁻⁴ |
| 13 | −10.173406059516 | 0.0108 | −10.173363334561 | 4.3·10⁻⁵ |

For N = 11 about 2 300 unconstrained runs and about 1 600 balanced runs (1 308 of them penalty runs) all agree with these values.

The N = 11 configuration has C₂v symmetry, with one point on the axis. Its heights along the dipole are

−0.8041 (×2), −0.5710 (×2), 0.1822 (×4), 0.5194 (×2), 1.

Its Hessian is nondegenerate transverse to rotations, with smallest eigenvalue 2.7·10⁻³.

**Exact part.** `config11.txt` and `config13.txt` give exact rational points on S². `verify.py` part B computes their energies exactly. These are rigorous upper bounds on the global minima, and both lie below the best balanced values found.

**Not proved.** There is no lower bound over balanced configurations, so this is not yet a proof that balance fails.

**Survey (fewer starts, leads only).** The lowest configuration found is also unbalanced for N = 19, 21, 25, 26 and 29, with gaps 10⁻⁸ to 10⁻⁶. It is balanced to optimizer precision for N = 4–10, 12, 14–18, 20, 22–24, 27 and 28.

## What is not settled

- Global optimality of the candidates for N = 5–8 (PC-12335).
- A certified lower bound over balanced configurations for N = 11 (PC-12336). A computer-assisted global proof, like the one for the Thomson problem with eleven points (arXiv:2612.10505, seen in search results only, not read), may work.
- PC-12337 for other (N, β). The N = 7 statement is conditional on global optimality.

## Reproduce

    python submission/verify.py A      # exact: N = 3, 4 formulas and the N = 4 proof identities
    python submission/verify.py B      # exact: energies of the rational N = 11, 13 configurations
    python submission/verify.py C 50   # numerical: multistart for N = 4, 10, 11, 12, 13 (about 50 s)
    python submission/verify.py D      # numerical: N = 5–8 candidates against multistart (about 40 s)
    python submission/verify.py E      # exact: second variation at the pentagonal bipyramid in Q(e^{iπ/5})

These need Python 3 with numpy and scipy. Output is in `check_output.txt`. No official checking program exists for these problems.

## Sources

- H. Hedenmalm, S.-Y. Xie, *Exponential Green energies, quantization, and minimizers on compact Riemann surfaces*, https://arxiv.org/abs/2610.15004. Source of the three problems, the permanent formula, the cases N = 2, 3, the candidate configurations and values for N = 4–8 (Remark 6.4.3), and the remark that balance is observed numerically for N ≤ 8 (Remark 6.4.2).

A search of the Physics Commons issues (2026-12-25) found no earlier submission for PC-12335, PC-12336 or PC-12337. This is not an exhaustive review.

## Tools

Proof, code and text were produced by Claude Opus 5.5 in Claude Code. No independent human check has been made yet.
