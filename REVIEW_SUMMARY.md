# Review summary (internal, AI-assisted)

This is a public summary of the internal checking of version 0.1.0-candidate, without scores. It is not peer review,
independent reproduction or formal verification. No human referee has assessed the paper.

## What was done (20-25 November 2026)

1. **A combined Claude review in five roles** (editor, proof rigour, domain and literature, perspective,
   devil's advocate) of the first draft, with the reviewers' own recomputation of every load-bearing constant. No
   critical issue and no proof or numerical error was found. Main requests: settle whether the Fredricks–Nelsen
   condition already gives the weak inequality; add the Hutchinson–Lai context; credit Schmitz, Li and Li, and Chen's
   own article; add an introduction and roadmap; derive the second-order coefficient instead of asserting it; display
   Sun's recurrence; explain exactly what remains open about the Kauers–Koutschan recurrences.
2. **A clean replay** of all scripts from a fresh copy.
3. **One revision round with extensions**: the Fredricks–Nelsen question settled (Remark 3.2: total positivity of
   order three of the order-statistic density gives their condition, so the weak inequality is not new in substance,
   and the paper now says so); total positivity of order three gives 3τ ≥ 2ρ in general, and order two does not
   (Propositions 3.1 and 3.3, with an exact grid example); the Hutchinson–Lai paragraph; corrected credits; a new
   introduction and purpose sentences for every section, with two figures; Appendix A deriving the second-order
   term; the second-order term of the strip counts (Theorem 6.3); all scripts rewritten with explicit checks that stay
   active under `python -O`.
4. **A verification re-review with a proof audit** of every new and rewritten argument (Remark 3.2, Propositions 3.1
   and 3.3, Appendix A, Theorem 6.3, Section 5, Lemma 2.4, Theorem 2.3, Lemma 6.1, Theorems A and B against the body),
   with its own recomputations: no critical or major defect; its minor attribution, notation and typography items were
   applied.
5. **Source corrections** after Schmitz (2004), Li and Li (2007), Daniels (1950) and Lipshitz (1988) were obtained and
   read: Lemma 2.1 is credited to Daniels; Schmitz is credited with the copula, the exact ρ formula, the bounds for the
   extremes and the numerical observation of the 3/2 limit; Lipshitz's theorem is cited directly.
6. **Claim-to-output binding**: every number in the text was matched to a script output.

## Objections and how they were handled

| Objection | Disposition |
|---|---|
| The Fredricks–Nelsen condition may already imply 3τ ≥ 2ρ for order statistics | Settled: it does (Remark 3.2). The paper states that the weak inequality is the least new part; the new parts are the exact event identity, strictness, nested monotonicity, the bounds and the extreme-ratio monotonicity |
| Hutchinson–Lai context missing | Added; order statistics satisfy the upper half of their inequality; the order-two example breaks the 3τ/2 bound |
| Credit for τ₁ₙ = 1/(2n − 1) and the 3/2 limit | Credited to Schmitz (observation) and Li and Li (proof); Chen's alternative proof and bounds credited |
| The 1/n coefficient was asserted | Derived in Appendix A; checked numerically up to n = 320 |
| Sun's recurrence not displayed | Displayed with the conversion (Section 5) |
| The Kauers–Koutschan recurrences are left uncertified | Stated as open problem 1; exact counts agree with the conjectured A181198 recurrence for 40 terms and A181199 for 30 terms, reported as evidence only. Certification by creative telescoping was not attempted in this round |

No second-model (Astra/Codex) adversarial review ran for this release.
