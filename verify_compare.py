#!/usr/bin/env python
"""verify_compare.py -- compares replay outputs with the expected outputs, and tests itself.

  verify_compare.py --compare EXPECTED_DIR OUT_DIR
      For every file named in OUT_DIR/MANIFEST.txt, compares OUT_DIR/<name> with EXPECTED_DIR/<name>.
  verify_compare.py --controls EXPECTED_DIR WORK_DIR
      Runs the comparator's own controls on copies written to WORK_DIR (never on the originals).

Rule.  Every line must agree EXACTLY, character for character, after one normalisation: the CPU-time fields
listed in MASKS below are replaced by '<t>'.  No other number is masked or compared with a tolerance; so every
label, run parameter, threshold, enclosure end point and inequality statement is compared exactly.  The scripts
are deterministic (ball arithmetic, exact rationals, a seeded random generator in the soundness tests), so a
replay with the versions of ENVIRONMENT.md reproduces them; with other library versions the printed digits of
some measured (non-certified) values may change, and this comparator will then report them.
Exit status: 0 if there is no mismatch (--compare) or if every control behaved as required (--controls)."""
import os
import re
import sys

MASKS = [
    (re.compile(r'cpu [0-9]+(\.[0-9]+)? s'), 'cpu <t> s'),                       # st_cover2.py, st_cert2.py
    (re.compile(r'CPU seconds: [0-9]+(\.[0-9]+)?'), 'CPU seconds: <t>'),          # lemma_constants.py
    (re.compile(r'\| [0-9]+(\.[0-9]+)? s$'), '| <t> s'),                         # series_check_test.py
    (re.compile(r'\[cert [0-9]+(\.[0-9]+)? s, total [0-9]+(\.[0-9]+)? s\]'), '[cert <t> s, total <t> s]'),  # soundness
    (re.compile(r'SUMMARY \(cpu [0-9]+(\.[0-9]+)? s\)'), 'SUMMARY (cpu <t> s)'),  # soundness
    (re.compile(r'^   \([0-9]+(\.[0-9]+)? s\)$'), '   (<t> s)'),                   # sanity_check.py, per part
    (re.compile(r'^total [0-9]+(\.[0-9]+)? s$'), 'total <t> s'),                   # sanity_check.py
    (re.compile(r'time [0-9]+(\.[0-9]+)? s'), 'time <t> s'),                       # independent_lemma_check.py, make_figure.py
]


def norm(line):
    line = line.rstrip('\n')
    for pat, rep in MASKS:
        line = pat.sub(rep, line)
    return line


def compare_files(exp_path, out_path):
    """returns a list of mismatch descriptions (empty if identical after masking)"""
    if not os.path.isfile(exp_path):
        return ['expected file missing: %s' % exp_path]
    if not os.path.isfile(out_path):
        return ['output file missing: %s' % out_path]
    with open(exp_path, encoding='utf-8', errors='replace') as f:
        E = [norm(x) for x in f]
    with open(out_path, encoding='utf-8', errors='replace') as f:
        O = [norm(x) for x in f]
    bad = []
    for i in range(max(len(E), len(O))):
        e = E[i] if i < len(E) else '<no line>'
        o = O[i] if i < len(O) else '<no line>'
        if e != o:
            bad.append('line %d\n    expected: %s\n    got     : %s' % (i + 1, e, o))
    return bad


def do_compare(exp_dir, out_dir):
    names = [x.strip() for x in open(os.path.join(out_dir, 'MANIFEST.txt')) if x.strip()]
    nbad = 0
    for name in names:
        bad = compare_files(os.path.join(exp_dir, name), os.path.join(out_dir, name))
        if bad:
            nbad += 1
            print('MISMATCH %s (%d line(s))' % (name, len(bad)))
            for b in bad[:10]:
                print('  ' + b)
        else:
            print('match    %s' % name)
    print('compared %d file(s); mismatches: %d' % (len(names), nbad))
    print('COMPARISON: %s' % ('PASS' if nbad == 0 else 'FAIL'))
    return 0 if nbad == 0 else 1


def write(path, lines):
    if os.path.exists(path):
        raise SystemExit('refusing to overwrite %s' % path)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(''.join(lines))


def do_controls(exp_dir, work):
    """Doctored copies of expected outputs must be rejected; a change of CPU time only must be accepted."""
    os.makedirs(work, exist_ok=False)
    src = os.path.join(exp_dir, 'cover_partial_13over16_27over32.out')
    lem = os.path.join(exp_dir, 'lemma_constants.out')
    lines = open(src, encoding='utf-8').readlines()
    llines = open(lem, encoding='utf-8').readlines()
    ref = os.path.join(work, 'reference.out'); write(ref, lines)
    lref = os.path.join(work, 'reference_lemma.out'); write(lref, llines)

    def edited(base, find, repl, tag):
        out = []; hit = 0
        for x in base:
            if hit == 0 and find in x:
                x = x.replace(find, repl, 1); hit = 1
            out.append(x)
        if not hit:
            raise SystemExit('control %s: text %r not found in the expected output' % (tag, find))
        p = os.path.join(work, tag + '.out'); write(p, out)
        return p

    controls = [
        # (tag, base lines, reference path, text to find, replacement, must be rejected?)
        ('NC1_threshold_last_digit', lines, ref, 'Im dG/dC(4;C) >= 9.29760475e-5', 'Im dG/dC(4;C) >= 9.29760474e-5', True),
        ('NC2_bracket_end_point', lines, ref, 'c- = 13686713/16777216', 'c- = 13686714/16777216', True),
        ('NC3_inequality_reversed', lines, ref, 'Im G(4;C) < 0 for C in', 'Im G(4;C) > 0 for C in', True),
        ('NC4_run_parameter', lines, ref, 'rho=1e-13', 'rho=1e-12', True),
        ('NC5_lemma_constant_last_digit', llines, lref, 'lam <= 0.688004', 'lam <= 0.688005', True),
        ('NC6_lemma_threshold', llines, lref, 'kappa_U <= 1.2', 'kappa_U <= 1.3', True),
        ('NC7_verdict', lines, ref, 'RESULT: PASS', 'RESULT: FAILED', True),
        ('PC1_cpu_time_only', lines, ref, 'cpu ', 'cpu 9', False),
    ]
    nbad = 0
    for tag, base, refp, find, repl, must_reject in controls:
        p = edited(base, find, repl, tag)
        bad = compare_files(p, refp)
        rejected = len(bad) > 0
        ok = (rejected == must_reject)
        nbad += (not ok)
        print('%-32s %-10s %s' % (tag, 'rejected' if rejected else 'accepted', 'as required' if ok else 'NOT AS REQUIRED'))
    # a dropped line must be rejected
    p = os.path.join(work, 'NC8_line_dropped.out'); write(p, lines[:-1])
    rejected = len(compare_files(p, ref)) > 0
    nbad += (not rejected)
    print('%-32s %-10s %s' % ('NC8_line_dropped', 'rejected' if rejected else 'accepted', 'as required' if rejected else 'NOT AS REQUIRED'))
    print('comparator controls: %d not as required' % nbad)
    return 0 if nbad == 0 else 1


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == '--compare':
        sys.exit(do_compare(sys.argv[2], sys.argv[3]))
    if len(sys.argv) == 4 and sys.argv[1] == '--controls':
        sys.exit(do_controls(sys.argv[2], sys.argv[3]))
    print(__doc__)
    sys.exit(2)
