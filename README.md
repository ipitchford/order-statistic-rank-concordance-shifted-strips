# Rank concordance of order statistics and the enumeration of shifted strips

*Chen's Kendall–Spearman question for order statistics, answered: the gap 3τ − 2ρ is the probability of an interval
event, so it is positive and shrinks as ranks separate; at the extremes it counts shifted-strip tableaux*

Version 0.1.0-candidate, 1 December 2026. DOI [10.5281/zenodo.24724638](https://doi.org/10.5281/zenodo.24724638)
(all versions: [10.5281/zenodo.24724637](https://doi.org/10.5281/zenodo.24724637)). Author: Anonymous.
Release page: https://evidencepress.org/releases/order-statistic-rank-concordance-shifted-strips/

**Status: unrefereed research candidate.** The results are written proofs with computational checks. They were
checked by internal AI-assisted review, proof audits and replays only; see [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md).
This is not peer review, independent reproduction or formal verification.

## What this is about

Kendall's tau (τ) and Spearman's rho (ρ) are the two standard ways to measure, from ranks alone, how strongly two
quantities move together. For most dependent pairs met in practice ρ is about one and a half times τ.

Take a random sample from a continuous distribution and look at two of its *order statistics*, say the 2nd smallest
and the 5th smallest value. They are dependent because they come from the same sorted sample. Order statistics are the
textbook model for dependence created by sorting: component lifetimes in reliability, record values, extremes. In 2005
Yung-Pin Chen asked two questions about such a pair: does 3τ ≥ 2ρ always hold, and does the gap 3τ − 2ρ shrink as
the two ranks move apart, so that the smallest and largest values give the smallest gap?

**What was known.** Daniels (1950) showed that 3τ − 2ρ is the excess of "even" over "odd" triples of observations,
so it always lies between −1 and 1. Schmitz (2004) found exact τ and ρ for the sample minimum and maximum, and his
table suggested that ρ/τ tends to 3/2; Li and Li (2007) proved this. Fredricks and Nelsen (2007) gave a general
sufficient condition for 3τ ≥ 2ρ. On the counting side, Sun (2017) studied *truncated shifted strips* (tableaux whose
rows are shifted one step each), and Kauers and Koutschan (2023) listed the four- and five-row counts (OEIS A181198,
A181199) as open even for D-finiteness.

**What is new.**
1. *Both of Chen's questions, in strict form.* The gap is positive, and it strictly decreases under every proper
   enlargement of the rank interval [i, j]; the minimum and maximum give the unique smallest gap (Theorem A(a)–(b)).
2. *The gap is a probability.* 3τ − 2ρ equals the probability that three independent samples have non-overlapping
   intervals between each pair of consecutive ranks in [i, j] (Theorem 2.3). A sign-reversing swap proves the same
   identity for any number of samples.
3. *Total positivity.* The weak inequality also follows from the Fredricks–Nelsen condition with total positivity.
   Any density that is totally positive of order three gives 3τ ≥ 2ρ, while order two does not: an explicit 3×3 grid
   example has 3τ − 2ρ = −24/41³ (Section 3).
4. *Shifted strips.* For the minimum and maximum the same signed probability counts standard Young tableaux of
   truncated shifted strips. For every number of rows the generating function is the diagonal of a rational series,
   so A181198 and A181199 satisfy polynomial recurrences. A two-term asymptotic formula proves Kotěšovec's conjectured
   five-row growth 9√5·5^{5n}/(2^17 π² n^12). Rows with arbitrary fixed offsets work too (Theorem B, Sections 6–7).
5. *The extreme ratio.* For the minimum and maximum, ρ/τ rises strictly towards 3/2, with
   ρ/τ = 3/2 − 3/(16n²) − 9/(32n³) + O(n⁻⁴) (Theorem A(d), Sections 4–5).

**Idea of the proof.** Pool the samples and record which sample each value came from. Words in which some intervals
overlap pair up by swapping the tails of two samples at the first overlap; paired words have opposite signs and
cancel, leaving exactly the non-overlapping configurations.

**What is not claimed.** The weak inequality is not new in substance (Fredricks–Nelsen plus total positivity).
D-finiteness is an existence statement: the specific recurrences conjectured by Kauers and Koutschan are checked
only on the first 40 (A181198) and 30 (A181199) terms, not proved. The asymptotics are for a fixed number of rows and
fixed offsets. All results are population identities for independent samples from one continuous distribution.

## Contents

| Path | What it is |
|---|---|
| `manuscript.pdf`, `manuscript.tex` | The paper (18 pages; bibliography inline; Section 8 lists the checks; AI-use statement at the end) |
| `code/verify.py` | Exact τ, ρ and 3τ − 2ρ for all rank pairs (Table 1); the event identity by literal word enumeration and two path recursions |
| `code/asymptotic_checks.py` | Symbolic identities (Appendix A, Sun and Chen recurrences, induction step) and exact 1/n coefficients |
| `code/strip_counts.py` | Exact shifted-strip counts g_{m,n} from the finite sum of Proposition 6.4 (`strip_counts.py 4 50`, `5 50`) |
| `code/fixedshift_checks.py` | Direct counts for rows with fixed offsets against the signed expansion |
| `code/boundary_constants.py` | Exact boundary constants A_L, A_R and leading coefficients for fixed offsets (Section 7) |
| `code/extension_checks.py` | Sylvester identity, the order-two grid example, bordered minors, rectangle ratios, the second-order term (mpmath), and the Kauers–Koutschan recurrences on exact counts |
| `code/data/` | Two OEIS excerpts (conjectured recurrences by C. Koutschan; CC BY-SA 4.0, see `code/data/SOURCE.txt`) |
| `results/` | Outputs of the seven runs |
| `refs.bib` | The bibliography as BibTeX |
| `AI_INDEX.md` | Machine-oriented map of claims, evidence and limits |
| `RESEARCH_GATES.json` | Prior-art, limitation and extension records |
| `REVIEW_SUMMARY.md` | Public summary of the internal checking, without scores |
| `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt` | Release replay and environment |
| `MANIFEST.sha256` | SHA-256 of every file |

The computations test finitely many instances; the theorems rest on the written proofs.

## Run the checks

From the package root (under a minute in all, one CPU):

    R() { uv run --python 3.12 --with sympy==1.14.0 --with mpmath==1.3.0 python3 -I -B -O "$@"; }
    R code/verify.py > results/verify.txt
    R code/asymptotic_checks.py > results/asymptotic_checks.txt
    R code/fixedshift_checks.py > results/fixedshift_checks.txt
    R code/boundary_constants.py > results/boundary_constants.txt
    R code/extension_checks.py > results/extension_checks.txt
    R code/strip_counts.py 4 50 > results/strip_counts_4_50.txt
    R code/strip_counts.py 5 50 > results/strip_counts_5_50.txt

Expected: every run exits 0 and its output is byte-identical to the shipped file (`git diff` shows nothing). All
outputs are exact or rounded from exact rationals, except three mpmath lines of `extension_checks.txt` (the
Theorem 6.3 check: 60-digit working precision, printed to 7 digits), which may differ in the last digits on other
platforms; agreement to 1e-4 is accepted there. Without uv: `python3 -m pip install -r requirements.txt`, then the
same `python3 -I -B -O ...` commands. The checks use explicit tests, not `assert`, so they stay active under `-O`.

## Licence and citation

Text, paper, results and records: CC0-1.0. Code: MIT. The two OEIS excerpts in `code/data/` keep their CC BY-SA 4.0
licence. See [LICENSE.md](LICENSE.md) and [CITATION.cff](CITATION.cff).
Cite as: Anonymous (2026). *Rank concordance of order statistics and the enumeration of shifted strips*, version
0.1.0-candidate. Zenodo. https://doi.org/10.5281/zenodo.24724638
