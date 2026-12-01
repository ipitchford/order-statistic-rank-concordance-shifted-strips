# Replay receipt (v0.1.0-candidate)

Release replay, 1 December 2026, macOS arm64, fresh copy of the approved candidate, cwd = package root, commands as in
README.md (flags -I -B -O). Interpreter recorded inside the run: CPython 3.12.11, SymPy 1.14.0, mpmath 1.3.0 (see
ENVIRONMENT.txt).

| Run | Exit | Output vs shipped |
|---|---|---|
| code/verify.py | 0 | results/verify.txt byte-identical |
| code/asymptotic_checks.py | 0 | results/asymptotic_checks.txt byte-identical |
| code/fixedshift_checks.py | 0 | results/fixedshift_checks.txt byte-identical |
| code/boundary_constants.py | 0 | results/boundary_constants.txt byte-identical |
| code/extension_checks.py | 0 | results/extension_checks.txt byte-identical |
| code/strip_counts.py 4 50 | 0 | results/strip_counts_4_50.txt byte-identical |
| code/strip_counts.py 5 50 | 0 | results/strip_counts_5_50.txt byte-identical |

Negative control: boundary_constants.py with the expected A_L for offsets (0, 1, 3) changed from 7/72 to 7/71, run
under python -O: exit 1, "FAILED: (left, right) == (Fraction(7, 72), Fraction(1, 12))".

After the replay only the DOI line on the title page of manuscript.tex was added, the PDF was rebuilt (pdflatex
twice; 18 pages; text differs from the approved PDF only by the DOI line and extraction-order shifts) and release
records were written. Code and results are byte-identical to the replayed candidate. GitHub CI (Linux) reruns the
seven runs and the negative control on every push, under the comparison policy in ENVIRONMENT.txt.
