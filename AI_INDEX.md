# AI index

Title: Saffman-Taylor finger selection. The Stokes multiplier has exactly one zero on 0 <= C <= 1, and the
zero is simple.

Short index for machine readers. Author: Anonymous. Licence: CC0-1.0 for everything, programs included
([LICENSE](LICENSE); embedded fonts keep their own licences, see licences/FONTS.txt).

The work is AI-assisted: the mathematics, the programs and the text were produced with AI assistance, and
every check described here was internal. The integration code was read line by line and reviewed by a second
AI model; the whole paper, with the lemma script, had a final adversarial reading by a second AI model on
25 December 2026, which raised 11 points; ten were applied, some in a modified form, and one, about the code,
was found not to apply. The work is not peer reviewed and is not formalised in a proof assistant.

Version 0.1.0-candidate. DOI: 10.5281/zenodo.25627816 (this version); 10.5281/zenodo.25627815 (all versions). Repository: https://github.com/ipitchford/saffman-taylor-selection-simple-zero.
Page: https://evidencepress.org/releases/saffman-taylor-selection-simple-zero/

## Subject

Steady Saffman-Taylor fingers in a Hele-Shaw channel at small surface tension. The selection theorem of X. Xie
and S. Tanveer (Arch. Ration. Mech. Anal. 166 (2003) 219-286; its Theorems 1.11 and 4.22) assumes, from the
numerical computations it cites, that the Stokes multiplier S~(a) of Combescot's inner equation
y (y G')' + G^-2 = y^2 + C, C = 2^(-1/3) a, has zeros a_n with S~'(a_n) != 0.

## Statements and status

- Proved (computer-assisted): for real C in [0, 1], S(C) has exactly one zero C0; C0 lies in
  (13686713/2^24, 13686783/2^24); S < 0 on [0, C0), S > 0 on (C0, 1]; dS/dC(C0) > 0. Equivalently S~ has
  exactly one zero a0 in [0, 2^(1/3)], 1.027833092961 < a0 < 1.027838349763, and it is simple. Moreover
  Im dG0/dC(4; C) > 0 for every C in [0, 1] (about G0 at y = 4, not about S' away from C0). Paper: Main Theorem.
- Proved (by hand, constants in ball arithmetic): a quantitative sector lemma for the decaying solution G0 with
  explicit constants (Theorems 1-5), the Stokes multiplier as an analytic function of C and the real-axis
  criterion (Theorem 6), the reduction to three sign conditions at y = 4 (Theorem 7).
- Conditional consequence: the result supplies the Stokes-multiplier hypothesis of Theorem 1.11(1) of the 2003
  paper for the branch with leading coefficient a0 (with relation (4.43) there at every rho0 >= 7.2615), and its
  nonvanishing hypothesis in Theorem 1.11(2) for the other a in [0, 2^(1/3)]; every remaining hypothesis and every
  resulting existence or nonexistence conclusion remain those of that paper. No bound on how small the surface
  tension must be.
- Consistency evidence, not proof: a second integration path, a variant run, 367 comparisons with a separate
  floating-point integrator, 12 refusal tests, two floating-point checks of the lemma.
- Not proved: anything for C outside [0, 1]; the higher zeros (a = 3.7168, 7.0934 in the 2003 paper); uniqueness
  of G0 in the class "psi -> 0 with no rate"; any other step of the 2003 paper.
- Earlier results on the same zero: a 2004 report by X. Liu and S. Tanveer states that the multiplier vanishes
  for some C between 0.81 and 0.82, and Chapter 4 of H. Rosenblatt's 2013 thesis states that it vanishes for
  some C in [0.65, 1]; neither states that the zero there is the only one, or that it is simple. The paper
  compares what they state with their printed figures (Section 7).

## Where things are

- Overview, replay and step list: [README.md](README.md); environment: [ENVIRONMENT.md](ENVIRONMENT.md).
- Claim-by-claim evidence: [CLAIM_BINDING.md](CLAIM_BINDING.md).
- Paper: [paper/main.tex](paper/main.tex), [paper/saffman-taylor-selection-simple-zero.pdf](paper/saffman-taylor-selection-simple-zero.pdf); figure
  [paper/figure_ImG4.pdf](paper/figure_ImG4.pdf) (not rigorous).
- Sector lemma constants (ball arithmetic): [code/lemma/lemma_constants.py](code/lemma/lemma_constants.py) with
  [code/lemma/stlib.py](code/lemma/stlib.py); output labels A1, A3, A4 = paper Theorems 1, 4, 5.
- Validated integration: [code/integration/st_cover2.py](code/integration/st_cover2.py) driving
  [code/integration/st_cert2.py](code/integration/st_cert2.py); reference output
  [expected/cover_main.out](expected/cover_main.out).
- Supporting checks: series ([code/integration/series_fingerprint.py](code/integration/series_fingerprint.py),
  [series_check_test.py](code/integration/series_check_test.py),
  [series_crosscheck.py](code/integration/series_crosscheck.py)), arithmetic semantics
  ([flint_semantics_check.py](code/integration/flint_semantics_check.py)), bracket in a
  ([bracket_in_a.py](code/integration/bracket_in_a.py)), refusals
  ([refusal_tests.py](code/integration/refusal_tests.py)).
- Floating point, NOT proof: [code/lemma/sanity_check.py](code/lemma/sanity_check.py),
  [code/lemma/independent_lemma_check.py](code/lemma/independent_lemma_check.py),
  [code/integration/soundness_test.py](code/integration/soundness_test.py) with
  [indep.py](code/integration/indep.py), [code/figure/make_figure.py](code/figure/make_figure.py).
- Naming: the paper calls the two radii r_U = 1/20 (the distance by which the parameter disc
  U = {|C - 1/2| <= 11/20} extends beyond each end of [0, 1]) and r_J = 1/40 (the jet radius of the integration).
  In `code/lemma/lemma_constants.py` the variable `rC` and the output label `r_C` are r_U; the option `--rC` of
  `st_cover2.py` and `st_cert2.py` is r_J; and the output line `CERTIFIED (conditional on H(...))` of the covers
  refers to the paper's integration hypothesis H_int. The code was not changed for this naming.
- Replay: [run.sh](run.sh) (`PY=... OUT=... ./run.sh quick|full|extra|figure`); comparator
  [verify_compare.py](verify_compare.py) with negative controls.
- Release records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) (the release replay of `run.sh full`),
  [RESEARCH_GATES.json](RESEARCH_GATES.json) (prior-art, limitation and extension records, and the re-screen before
  release), [requirements.txt](requirements.txt) (pinned packages) and
  [.github/workflows/verify.yml](.github/workflows/verify.yml) (research CI: SHA256SUMS, then `run.sh quick`).

## Trust boundary

Trusted: the Python interpreter, python-flint 0.9.0 (FLINT 3.6.0 ball arithmetic, including its elementary
functions), the scripts as written, and the hand proofs in the paper. The properties of python-flint that the
integrator relies on are tested by flint_semantics_check.py (20 properties). The integrator has one
implementation; the floating-point reference integrator and the consistency runs test it but do not replace it.
The identification with the 2003 paper's solution uses that paper's Lemma 4.6 (existence statement only).
