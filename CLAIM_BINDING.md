# Claim binding

Each claim of the claims table (paper, Table 1) with its status, where it is stated and proved in the paper, and
the evidence in this package. "Proved" means proved in the paper (AI-assisted, checked internally, not peer
reviewed, not formalised). "Computed" means printed by a bundled script in ball arithmetic, where every printed
inequality is true only if certain; the formulas it evaluates are proved in the paper. The comparator
(`verify_compare.py`) compares every printed line exactly, masking only CPU-time fields.

Archived version: 0.1.0-candidate, doi:10.5281/zenodo.25627816 (all versions: doi:10.5281/zenodo.25627815); the paper is `paper/saffman-taylor-selection-simple-zero.pdf`,
built from `paper/main.tex`.

| Claim | Status | Paper | Evidence (script -> output in expected/) |
|---|---|---|---|
| R1 existence, analyticity and bounds of G0 on D, for \|C - 1/2\| < 11/20; \|G0 - G_11\| <= 7310 \|y\|^-10.5 | proved; constants computed | Theorems 1, 2, Corollary 2.1; Section 4.4 (main parameter set) | `code/lemma/lemma_constants.py` -> `lemma_constants.out` (block A1, `ALL CHECKS CERTAIN`); negative control `--R1 37/10` -> `lemma_negctl_R1_37over10.out` (exit 1) |
| R2 G0 is the solution of Theorem 4.2 of Xie-Tanveer (2003), read through its (4.16) | proved, using that paper's Lemma 4.6 (existence only) | Theorem 3; Appendix A | proof in the paper |
| R3 start enclosures at y0 = 14 e^(i pi/3): delta0 <= 7.41e-23, delta1 <= 5.58e-21 | proved; constants computed | Theorem 4; Appendix B | `lemma_constants.out` (block A3, row R0 = 14, N = 75: printed there as 7.405e-23 and 5.578e-21; every Appendix B entry is the printed bound rounded up to three digits) |
| R4 real-axis tail (kappa <= 1.0584, Re G0 >= 0.925/y for y >= 4, \|dG0/dC\| <= 5.4851); Stokes multiplier S analytic on U; Im G0(y;C) = S(C) d1/y with d1 > 0; derivative criterion at a zero | proved; constants computed | Theorems 5, 6, Lemma 4.8 | `lemma_constants.out` (block A4: printed there as kappa_U <= 1.05831 and \|dG0/dC\| <= 5.48508, rounded up in the paper) |
| R5 Main Theorem: exactly one zero C0 of S in [0, 1], C0 in (13686713/2^24, 13686783/2^24), signs, dS/dC(C0) > 0; Im dG0/dC(4;C) > 0 on [0, 1] | proved, computer-assisted | Main Theorem, Sections 5.1-5.3; Theorem 7 | `code/integration/st_cover2.py` (main command in README) -> `cover_main.out` (`RESULT: PASS`; c- and c+; `Im dG/dC(4;C) >= 9.29760475e-5` on [3341/4096, 1671/2048]; `>= 6.29754969e-5` on [0, 1]; 0 undecided comparisons); integration hypothesis H_int from Theorem 4 (Section 5.1); quick-mode part `cover_partial_13over16_27over32.out`; negative control `cover_negctl_rho1e-3.out` (`ABORT`, exit 1); series `series_fingerprint_N75.out`, `series_check_test.out` (True, False, False), `series_crosscheck.out`; arithmetic `flint_semantics_check.out` (20 properties); refusals `refusal_tests.out` (12 cases) |
| R5' the bracket in a = 2^(1/3) C: 1.027833092961 < a0 < 1.027838349763 | computed (outward rounding) | Main Theorem | `code/integration/bracket_in_a.py` -> `bracket_in_a.out` |
| R6 supplies the Stokes-multiplier hypotheses of Theorem 1.11(1) of the 2003 paper at a0 (with (4.43) for rho0 >= 7.2615), and of its Theorem 1.11(2) for the other a in [0, 2^(1/3)]; the remaining hypotheses and conclusions are those of the 2003 paper | conditional consequence of R2, R4, R5; that paper's results used as stated | Section 6 | none beyond R2-R5 |
| E1 second path, variant run, reference integrations, refusals, floating-point lemma checks agree with the certified sets | consistency evidence, NOT proof | Section 8 | `cover_route2.out`, `cover_variant.out`, `compare_*.out` (0 incompatible pairs); `soundness_A.out`, `soundness_B.out`, `soundness_D.out`, `soundness_E.out` (no ratio > 1); `sanity_check.out`; `independent_lemma_check.out` |
| Figure 1 Im G0(4;C) on [0, 1] | floating point, NOT proof; shaded ranges read from `cover_main.out` | Figure 1 | `code/figure/make_figure.py` -> `figure_data.out`, `paper/figure_ImG4.pdf` |

## Wording points tied to the evidence

- The integration hypothesis H_int, with rho = 1e-13, r_J = 1/40 and jets of order 4, follows from Theorem 4(a)
  by Cauchy's estimate on circles of radius r < r_U = 1/20 about real C in [0, 1], followed by r -> r_U. The
  margin at order 0 exceeds 1e7.
- The certificate does not use the start set of Theorem 7 as stated. The final argument repeats the proof of
  Theorem 7 with the certified jet start set H_int substituted.
- Naming: the paper calls the two radii r_U = 1/20 (the distance by which the parameter disc
  U = {|C - 1/2| <= 11/20} extends beyond each end of [0, 1]) and r_J = 1/40 (the jet radius of the integration).
  In `code/lemma/lemma_constants.py` the variable `rC` and the output label `r_C` are r_U; the option `--rC` of
  `st_cover2.py` and `st_cert2.py` is r_J; and the output line `CERTIFIED (conditional on H(...))` of the covers
  refers to the paper's integration hypothesis H_int. The code was not changed for this naming.
- The consequence for the 2003 paper (R6) is conditional: every remaining hypothesis of that paper, and every
  existence or nonexistence conclusion, remain as stated there.
- dS/dC > 0 is proved at C0 only. The bound Im dG0/dC(4;C) > 0 on all of [0, 1] concerns G0 at y = 4.
