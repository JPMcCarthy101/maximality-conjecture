# Guide to the exact calculations

Appendix B of *On a virtual object that does not exist* (v4) describes the algorithms. In the program, `Test(n, k, x)` uses the number of points, the first distinguishing degree and the value of the fundamental character, in that order. The lists `d`, `l`, `f` and `g` represent $d_i$, $\ell_i$, $F_i(x)$ and $L_i(x)$. The word calculations number the letters from zero.

| Manuscript | Python entry point | What to check |
|---|---|---|
| §4.3, Propositions 4.1 and 4.2 | `Test.even`, `Test.odd` | Each returns the two sides of the comparison. A left side strictly greater than the upper bound rules out that case. |
| §5, Lemma 5.1 | `check_classical_ranges` | At $x=N-2$, test polynomial coefficients for $N=16+y$ and $7\le k\le16$. Among the 1,107 pairs with $7\le N\le15$ and $7\le k\le129$, precisely $N=7$ and $7\le k\le11$ remain. |
| §5.1, Appendix B | `projected_palindrome`, `check_seven_points` | Check the kernel conditions and the five squared projection norms for lengths 2–6. Use the incidence component $4211056/339549$ in degree seven and twenty intervals in degree eight. All five refined ratios exceed one. |
| §6.1, Lemma 6.1 | `check_principal_graph` | Enumerate 233 depth patterns. In units of $10^{-8}$ the lower bound 332611381 exceeds the upper bound 331895385. |
| §6.3 | `check_six_points` | At $x=237/50$ all 59 ratios for degrees 7–65 exceed one. The least occurs in degree seven. |
| Appendix A, Proposition A.1 | `check_finite_obstruction` | Square the cubic $W$, apply the listed moments to obtain 23 and compare with $405/17$. |
| §§2.7 and 4, end of Appendix B | `check_operator_example` (optional, `--audit-model`) | Test ranks, compressions and three ordered traces in a noncommuting six-point example at lengths one and two. |

The program uses rational upper bounds for square roots and prints decimals only for comparison with the paper. It also checks numerical inequalities used for the tails. The deductions for larger degrees, the passage from one spectral value to an interval and the reductions to these finite calculations are mathematical arguments in the paper. Complete human verification remains outstanding.
