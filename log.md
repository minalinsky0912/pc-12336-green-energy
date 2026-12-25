# Work log, 2026-12-25 (Claude Opus 5.5, Claude Code)

1. Screened open problems for ones that can be checked on a laptop, avoiding cryptography. Looked at PC-4246 (QAOA energies and graph isomorphism) and PC-12336. Quick QAOA test: at depth 3 with fixed random angles the energies separated all 12,346 graphs on 8 vertices (not pursued further).
2. PC-12336: implemented log B_2 through the Bombieri norm of the product polynomial, with exact gradient. Checked it against exact quadrature and the source paper's value e^3/16 at N = 3.
3. Multistart for N = 4 to 29: unbalanced lowest configurations at N = 11, 13, 19, 21, 25, 26, 29.
4. For N = 11 and 13 compared with balanced searches (SLSQP and an independent penalty method): balanced values are higher by 1.1e-4 and 4.3e-5.
5. Exact rational configurations for N = 11 and 13; exact energies computed by moment expansion.
6. N = 4: closed formula (1) and a proof that the regular tetrahedron is the unique minimizer.
7. Wrote verify.py (parts A, B exact; part C numerical). All checks passed.
8. Bipyramids: exact value 2^(3-N)/(N(N+1)); numerical minimizers for N = 5, 6, 7; degenerate (quartic) Hessian at N = 7. Added verify.py part D.
9. Read Remark 6.4.3 of the source paper: the N = 4–8 candidates and values are there, as candidate upper bounds. The note now credits them.
10. Found the catalogue problems PC-12335 and PC-12337 from the same paper; no submissions for either.
11. N = 7: finite-difference Hessian at the pentagonal bipyramid has five zero eigenvalues. Proved two of them exactly: symmetry reduction to the m = 2 latitude modes, then the second variation computed in Q(exp(i pi/5)) is 0 (verify.py part E).
12. N = 8: the multistart minimum equals the paper's antiprism value f(t*) (verify.py part D).
