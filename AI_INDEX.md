# AI index: Rank concordance of order statistics and the enumeration of shifted strips (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What
this is about") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex); Section 1
states the question, what was known, Theorems A and B and a roadmap; Section 8 lists the computational checks;
Section 9 the open problems; the AI-use statement is at the end).
DOI 10.5281/zenodo.24724638 (concept 10.5281/zenodo.24724637).
Status: unrefereed candidate; internal AI-assisted review, proof audits and computation only.

## Notation

X₍₁₎ < ... < X₍ₙ₎ order statistics of n independent draws from one continuous distribution; τᵢⱼ, ρᵢⱼ population
Kendall and Spearman correlations of X₍ᵢ₎, X₍ⱼ₎; Gᵢⱼ = 3τᵢⱼ − 2ρᵢⱼ. Bₘ: signed concordance functional (mean sign of a
random rank permutation of m rows); B₂ = τ, B₃ = 3τ − 2ρ (Daniels). Eₘ(i, j): m independent uniform samples of size n
have pairwise disjoint intervals between their r-th and (r+1)-st order statistics for every r = i..j−1.
g_{m,n}: standard Young tableaux of the truncated shifted strip with m rows of n cells (A181197-A181199 for m = 3, 4, 5);
M = m(m−1)/2; Φₘ = ∏_{r<m} r!.

## Claims and where they are proved

| ID | Claim | Location | Status / dependence |
|---|---|---|---|
| DAN | B₃ = 3τ − 2ρ (population form of Daniels's identity) | Lemma 2.1 | credited to Daniels (1950) |
| EVENT | Bₘ⁽ⁿ⁾(i, j) = P(Eₘ(i, j)) for every m ≥ 2; positive; strictly decreasing under proper enlargement of [i, j] | Theorem 2.3 | written proof (sign-reversing involution on label words); literal word enumeration and two path recursions (`verify.py`) |
| CHEN | Gᵢⱼ > 0, and G strictly decreases as [i, j] grows; (1, n) the unique minimiser | Theorem A(a)-(b) | from EVENT with m = 3; Table 1 (`verify.py`): smallest gap at n = 6 is 883/714714, only at (1, 6) |
| BND | (3τ − τ^{3/2})/2 ≤ ρ < (3/2)τ and ρ ≤ 2τ − τ²; 3/2 cannot be lowered uniformly in n | Theorem A(c), Lemma 2.4 | written proof; τ₃₄ = 131/231 > 1/2 at n = 6 (`verify.py`) |
| TP | Bₘ as an integral of a determinant; any TPₘ density gives Bₘ ≥ 0, so TP₃ gives 3τ ≥ 2ρ; Fredricks–Nelsen condition holds for order statistics | Proposition 3.1, Remark 3.2 | written proof; Sylvester identity in 200 exact cases and 2646 bordered minors (`extension_checks.py`) |
| TP2 | TP₂ does not suffice: a 3×3 grid density with 3τ − 2ρ = −24/41³, ρ/τ ≈ 1.5017 | Proposition 3.3 | exact (`extension_checks.py`) |
| OPP | Ranks at fixed distances from both ends: Bₘ decays like an explicit Selberg-integral constant times a power of n; second-order term | Theorems 4.1, 4.2, Appendix A | written proof; symbolic identities and 1/n coefficients up to n = 320 (`asymptotic_checks.py`) |
| EXT | ρ₁ₙ/τ₁ₙ = 3/2 − 3/(16n²) − 9/(32n³) + O(n⁻⁴) | Corollary 4.3 | written proof (Schmitz: limit observed; Li and Li: limit proved) |
| MONO | ρ₁ₙ/τ₁ₙ increases strictly in n | Theorem 5.1 | written proof (two-sided induction on Sun's and Chen's recurrences; `asymptotic_checks.py`) |
| STRIP | g_{m,n} = (mn)!/(m!(n!)^m) · P(Eₘ(1, n)) | Lemma 6.1, Theorem B(a) | written proof |
| DIAG | Σ g_{m,n} zⁿ is the diagonal of an explicit rational series; g_{m,n} is P-recursive for every m; A181198, A181199 D-finite | Theorem 6.2, Theorem B(b) | written proof (Lipshitz 1988); existence only |
| ASYM | g_{m,n} = √m Φₘ/((2π)^{(m−1)/2} 4^M) · m^{mn} n^{−(m²−1)/2} [1 + (m²−1)²/(12mn) + O(n⁻²)]; m = 5 gives Kotěšovec's conjectured 9√5·5^{5n}/(2^17 π² n^12); m = 4: 3√2·4^{4n}/(2^11 π^{3/2} n^{15/2}) | Theorem 6.3, Theorem B(c) | written proof; corrections 16/9, 75/16, 48/5 checked by Richardson extrapolation (`extension_checks.py`, mpmath) |
| SUM | Exact finite double sums for g_{4,n}, g_{5,n} | Proposition 6.4 | written proof; g_{4,50}, g_{5,50} (`strip_counts.py`) |
| OFF | Arbitrary fixed nondecreasing row offsets: rational diagonal; normalised counts ~ positive rational constant · n^{−M} | Theorems 7.1, 7.2, Theorem B(d) | written proof; direct counts (`fixedshift_checks.py`); boundary constants, e.g. (0,1,3): 7/72, 1/12 (`boundary_constants.py`) |
| KK | Conjectured Kauers–Koutschan recurrences | Section 8, Section 9 item 1 | NOT proved; exact counts agree for a(1..40) (A181198, with their closed form for 2 ≤ n ≤ 40) and a(1..30) (A181199) (`extension_checks.py`) |

## Evidence

- [code/verify.py](code/verify.py) → [results/verify.txt](results/verify.txt): Table 1, the event identity on words and paths.
- [code/asymptotic_checks.py](code/asymptotic_checks.py) → [results/asymptotic_checks.txt](results/asymptotic_checks.txt).
- [code/strip_counts.py](code/strip_counts.py) → [results/strip_counts_4_50.txt](results/strip_counts_4_50.txt), [results/strip_counts_5_50.txt](results/strip_counts_5_50.txt).
- [code/fixedshift_checks.py](code/fixedshift_checks.py) → [results/fixedshift_checks.txt](results/fixedshift_checks.txt); [code/boundary_constants.py](code/boundary_constants.py) → [results/boundary_constants.txt](results/boundary_constants.txt).
- [code/extension_checks.py](code/extension_checks.py) → [results/extension_checks.txt](results/extension_checks.txt), using the OEIS excerpts in [code/data/](code/data/SOURCE.txt) (CC BY-SA 4.0).
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [RESEARCH_GATES.json](RESEARCH_GATES.json): prior-art and limitation records; [refs.bib](refs.bib): bibliography.
- The computations test finitely many instances; no theorem depends on them.

## Limits

- The weak inequality 3τ ≥ 2ρ is not new in substance (Fredricks–Nelsen plus total positivity).
- D-finiteness is existence only; the specific Kauers–Koutschan recurrences are checked, not proved.
- Asymptotics are for fixed m and fixed offsets; no uniformity in m.
- Population identities for independent samples from one continuous distribution.
- Literature search of limited scope. No human referee, independent reproduction or proof-assistant formalisation.

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes: [MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
