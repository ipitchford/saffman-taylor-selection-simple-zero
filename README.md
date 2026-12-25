# Saffman-Taylor finger selection: verification package

The Stokes multiplier has exactly one zero on 0 <= C <= 1, and the zero is simple.

Author: Anonymous. Licence: CC0-1.0 for everything, programs included ([LICENSE](LICENSE)); the fonts embedded in
the PDFs keep their own licences ([licences/FONTS.txt](licences/FONTS.txt)).

The work is AI-assisted: the mathematics, the programs and the text were produced with AI assistance, and
every check described here was internal. The integration code was read line by line and reviewed by a second
AI model; the whole paper, with the lemma script, had a final adversarial reading by a second AI model on
25 December 2026, which raised 11 points; ten were applied, some in a modified form, and one, about the code,
was found not to apply. The work is not peer reviewed and is not formalised in a proof assistant.

## Citation

Anonymous, *Saffman–Taylor finger selection: the Stokes multiplier has exactly one zero on 0 ≤ C ≤ 1, and the zero
is simple*, version 0.1.0-candidate, Zenodo, 2026, doi:[10.5281/zenodo.25627816](https://doi.org/10.5281/zenodo.25627816) (this version; all
versions: doi:[10.5281/zenodo.25627815](https://doi.org/10.5281/zenodo.25627815)). Repository: https://github.com/ipitchford/saffman-taylor-selection-simple-zero. Page: https://evidencepress.org/releases/saffman-taylor-selection-simple-zero/

## What is proved

Combescot's inner equation for the Saffman-Taylor finger is

    y (y G')' + G^-2 = y^2 + C,        G ~ 1/y,

with C = 2^(-1/3) a in the notation of Xie and Tanveer (Arch. Ration. Mech. Anal. 166 (2003) 219-286). Their
selection theorem has one numerical input: that the zeros of the Stokes multiplier S~(a) are isolated and simple
at the computed values. The paper ([paper/saffman-taylor-selection-simple-zero.pdf](paper/saffman-taylor-selection-simple-zero.pdf)) proves:

**Main Theorem.** For real C in [0, 1] the Stokes multiplier S(C) has exactly one zero C0, with

    c- = 13686713/2^24 = 0.815791666507721... < C0 < c+ = 13686783/2^24 = 0.815795838832855...,

S < 0 on [0, C0), S > 0 on (C0, 1], and dS/dC(C0) > 0. Equivalently, S~ has exactly one zero a0 in
[0, 2^(1/3)], with 1.027833092961 < a0 < 1.027838349763 (outward-rounded), and dS~/da(a0) > 0.
Moreover Im dG0/dC(4; C) > 0 for every C in [0, 1] (a statement about G0 at y = 4, not about S' away from C0).

The proof has two parts.

1. **A quantitative sector lemma** (paper, Section 4, Theorems 1-7), proved in the text. Its constants are
   evaluated in ball arithmetic by `code/lemma/lemma_constants.py`; the output labels A1, A3 and A4 refer to
   the paper's Theorems 1, 4 and 5. The script evaluates formulas proved in the paper; it does not prove them.
2. **A validated integration** (paper, Section 5) of the equation and of its C-derivatives in Arb ball
   arithmetic (python-flint), from y0 = 14 e^(i pi/3) along the ray arg y = pi/3 to |y| = 4 and along the arc
   |y| = 4 to y = 4, for every real C in [0, 1], by `code/integration/st_cover2.py` (which calls
   `st_cert2.py`). Its output is conditional on the integration hypothesis H_int (start radius rho = 1e-13, jet radius
   r_J = 1/40, jets of order 4); the paper (Section 5.1) proves H_int from Theorem 4 by Cauchy's estimate on
   circles of radius r < r_U = 1/20, letting r -> r_U.

The final step repeats the proof of Theorem 7 of the paper with the certified jet start set H_int in place of the
start set stated there.

Naming: the paper calls the two radii r_U = 1/20 (the distance by which the parameter disc
U = {|C - 1/2| <= 11/20} extends beyond each end of [0, 1]) and r_J = 1/40 (the jet radius of the integration).
In `code/lemma/lemma_constants.py` the variable `rC` and the output label `r_C` are r_U; the option `--rC` of
`st_cover2.py` and `st_cert2.py` is r_J; and the output line `CERTIFIED (conditional on H(...))` of the covers
refers to the paper's integration hypothesis H_int. The code was not changed for this naming.

## Consequence (conditional)

The result supplies the Stokes-multiplier hypothesis of Theorem 1.11(1) of the 2003 paper for the branch with
leading coefficient a0, and its nonvanishing hypothesis in Theorem 1.11(2) for the other a in [0, 2^(1/3)];
every remaining hypothesis and every resulting existence or nonexistence conclusion remain those of that paper
(paper, Section 6).

## Replay

    PY=/path/to/python OUT=/some/new/directory ./run.sh quick     # about 1 CPU-minute
    PY=/path/to/python OUT=/some/new/directory ./run.sh full      # 6 to 8 CPU-minutes (the main cover about 5)
    PY=/path/to/python OUT=/some/new/directory ./run.sh extra     # about 27 CPU-minutes; evidence, not proof
    PY=/path/to/python OUT=/some/new/directory ./run.sh figure    # about 4 CPU-minutes; not rigorous

The times were measured on the machine of [ENVIRONMENT.md](ENVIRONMENT.md) (quick: 58 s user CPU; full: 363 s
user CPU, of which the main cover 312 s); the estimates in the header of `run.sh` are older and larger.
`PY` must be a Python with the packages of [ENVIRONMENT.md](ENVIRONMENT.md). `OUT` defaults to
`replay/MODE` inside the package. Each run writes, in `OUT`, one output file per step, `STATUS.txt` (exit status
of every step against the expected one), `TIMING.txt`, `MANIFEST.txt` and `COMPARISON.txt`. The exit status of
`run.sh` is 0 only if every step ended with its expected exit status and every output agrees with
`expected/<name>`.

### quick

| Step | Expected exit | What it shows |
|---|---|---|
| lemma constants | 0 | every inequality of the sector lemma is certain in 256-bit ball arithmetic (`ALL CHECKS CERTAIN`) |
| lemma negative control R1 = 37/10 | 1 | the same script refuses a radius where the lemma's contraction is not certain |
| ball-arithmetic semantics | 0 | 20 properties of python-flint that the integrator relies on |
| series fingerprint N = 75 | 0 | the exact polynomials g_1..g_75 in Q[C], with a hash, and the exact series identity |
| series identity test | 0 | the identity test accepts the true series and rejects two perturbed ones (prints True, False, False) |
| series cross-check | 0 | the integrator's series and the lemma's series, from two separately written recurrences, agree in Q[C] for k <= 90 |
| cover of [13/16, 27/32] | 0 | the integration on the part of [0, 1] that contains the zero, with the bracket (c-, c+) |
| cover negative control rho = 1e-3 | 1 | the integration refuses a start radius that is too large (`ABORT`) |
| refusal tests | 0 | twelve deliberately bad configurations are all refused |
| comparator controls | 0 | the comparator rejects doctored outputs (below) |

### full

Everything in quick, plus:

| Step | Expected exit | What it shows |
|---|---|---|
| cover of [0, 1] | 0 | the certificate of the Main Theorem (`RESULT: PASS`) |
| bracket in a | 0 | 2^(1/3) c- and 2^(1/3) c+ with outward rounding |
| compatibility with the stored variant and second-path covers | 0 | the enclosures of three differently configured runs intersect (exact rational comparison) |

The main command is

    st_cover2.py --R1 4 --R0 14 --N 75 --rho 1e-13 --rC 1/40 --m 4 --n 40 --k0 5

(192 bits; 34 intervals; jets of order 4 in C; Taylor degree 39 in the step). The script's `--rC` is r_J.

### extra (consistency evidence, not part of the proof)

A variant cover (rho 1e-11, jet order 5, 256 bits, Taylor order 48, step factor 0.3); a cover along a second
path (ray to |y| = 6, arc at 6, real segment 6 -> 4, rho 1e-17); their compatibility with the main cover; four
soundness tests that start a separate floating-point integrator (variable y, its own series code) from perturbed
data inside the hypothesis set and check that every value lands in the certified sets; the floating-point sanity
checks of the lemma; and an independently written floating-point check of the lemma's constants. None of these
is interval arithmetic except the two covers, and none is used in the proof.

### figure (not rigorous)

`code/figure/make_figure.py` computes Im G0(4; C) at 118 values of C by its own series code and a classical
Runge-Kutta method in 110-bit mpmath arithmetic, and draws the paper's figure with the certified sign ranges,
read from `expected/cover_main.out`, shaded.

### Where the reference outputs come from

All were produced on the machine of [ENVIRONMENT.md](ENVIRONMENT.md) by the bundled scripts with the commands
of `run.sh`. `cover_main.out` is the output of the main command run before packaging; the packaged `full`
replay reproduces it line for line (CPU times masked). `figure_render.out` comes from the render command of
`run.sh figure` re-run on the same `figure_data.out` after a change to the figure's layout only.

## The comparator

`verify_compare.py --compare` compares every output line with the expected line exactly, character for
character, after masking only CPU-time fields (the masks are listed at the top of the script). Labels, run
parameters, thresholds, interval end points and inequality statements are never masked or compared with a
tolerance.

`verify_compare.py --controls` (run in quick and full) writes doctored copies of expected outputs to a new
directory and checks that each is rejected: a derivative threshold lowered by one unit in its last digit
(NC1), a bracket end point changed by one unit (NC2), an inequality reversed (NC3), a run parameter changed
(NC4), a lemma constant raised by one unit in its last digit (NC5), a lemma threshold changed (NC6), the verdict
changed (NC7), a line dropped (NC8); and that a change of CPU time alone is accepted (PC1).

## Three safeguards in the integrator

1. A step of the nominal length is taken only when "step < distance to the segment end" is certain; otherwise
   the step goes exactly to the segment end, still subject to the certified ratio test |h| < rs. Undecided
   comparisons are counted; the run reports 0.
2. The refinement of the bracket refuses unless the radii of the intervals involved are dyadic and the number of
   pieces is a power of two, so that the rational end points reported are exactly those of the pieces evaluated.
3. The series self-check proves W^2 U = 1 mod x^N as an identity in Q[C], by evaluation at D + 1 points,
   D = 3 maxdeg + 2 (a bound on the degree in C of every coefficient).

## Layout

    paper/                main.tex (source), saffman-taylor-selection-simple-zero.pdf (built from it), figure_ImG4.pdf
    code/lemma/           lemma_constants.py, stlib.py (proof constants, ball arithmetic);
                          sanity_check.py, independent_lemma_check.py (floating point, NOT proof)
    code/integration/     st_cert2.py, st_cover2.py (the certificate); series_fingerprint.py, series_check_test.py,
                          series_crosscheck.py, flint_semantics_check.py, bracket_in_a.py, compare_covers.py;
                          refusal_tests.py; soundness_test.py and indep.py (floating point, NOT proof)
    code/figure/          make_figure.py (floating point, NOT proof)
    expected/             reference outputs: one per step of every mode, and comparator_controls.out
    licences/             licences of the fonts embedded in the PDFs (FONTS.txt, OFL-1.1.txt, DejaVu-LICENSE.txt)
    run.sh, verify_compare.py, LICENSE (CC0 1.0 legal code), CLAIM_BINDING.md, ENVIRONMENT.md, AI_INDEX.md,
    STATUS.md, PROVENANCE.md, CITATION.cff, .zenodo.json, SHA256SUMS
    REPLAY_RECEIPT.md     the release replay of the frozen package (run.sh full, once, from a fresh extraction)
    RESEARCH_GATES.json   prior-art, limitation and extension records, with the re-screen before release
    requirements.txt      the pinned Python packages of ENVIRONMENT.md for the quick and full modes
    .github/workflows/verify.yml   research CI: checks SHA256SUMS, then runs run.sh quick on a clean export

## Not covered

C outside [0, 1]; the higher zeros of S~; the size of the surface tension below which the 2003 theorem
applies; any hypothesis, step or conclusion of the 2003 paper other than the Stokes-multiplier hypotheses
supplied here (its results are used as stated).
See the paper, Section 9.
