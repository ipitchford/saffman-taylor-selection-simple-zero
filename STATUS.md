# Status

Version 0.1.0-candidate, 25 December 2026. Author: Anonymous.

- AI-assisted. Checked internally through AI-model passes (line-by-line readings and adversarial reviews of the
  lemma and the integration code, and a final adversarial review of the whole paper with the lemma script); these
  are not independent human checks. Not peer reviewed. Not formalised in a proof assistant.
- Theorems 1-7, Corollary 2.1 and Lemmas 4.1-4.8 (the quantitative sector lemma, the Stokes multiplier and the
  real-axis criterion): proved in the paper. Their constants are evaluated in 256-bit ball arithmetic by
  `code/lemma/lemma_constants.py` (one implementation); a separately written floating-point check, not part of
  the proof, agrees.
- Main Theorem (exactly one zero of S on [0, 1], in (13686713/2^24, 13686783/2^24), and it is simple):
  computer-assisted; one implementation of the validated integration (`st_cert2.py` driven by `st_cover2.py`),
  tested against a separately written floating-point integrator (367 comparisons) and by 12 refusal tests.
- The identification with the solution of the 2003 paper (Theorem 3) uses that paper's Lemma 4.6 (its existence
  statement only). The author copy of that paper was used; the journal version was not compared.
- The consequence for the 2003 paper (Section 6) is conditional: every remaining hypothesis of that paper, and
  every existence or nonexistence conclusion, remain as stated there.
- Replay: the packaged quick mode (58 s user CPU) and full mode (363 s user CPU, of which the main cover 312 s),
  one thread each on the reference machine, passed with every output line equal to the reference outputs in
  `expected/` (25 December 2026, on the final code bytes). The extra mode (consistency evidence) and the figure
  data were produced by the packaged commands when the reference outputs were generated and were not rerun as a
  separate replay. A replay shows that the shipped scripts reproduce the shipped outputs, not what each check
  tests.
