# Review fixes

An external review (December 2026) of this repository was verified as
substantially correct. The code and experiment defects it found were
fixed on 2026-12-12 (estimator clipping and missing raw counts,
per-condition backend recording, per-condition transpilation, the
decomposed arm's 12x shot budget, and the hardest-pair selection
index bug); see the 2026-12-12 addendum in EXPERIMENTS.md and
`tests/test_regressions.py`.

The review also implies three corrections to ADVANTAGE.md. They are
listed here as **pending the author's decision**; ADVANTAGE.md has
not been edited.

1. **The concrete "39-bit" classical floor.** ADVANTAGE.md converts
   the Newman-Szegedy Omega(sqrt(n)) lower bound into "about 39 bits
   per fingerprint for the best possible classical protocol" at the
   repo's n = 1,536-bit records. An asymptotic bound carries
   unspecified constants and holds in the limit; it does not yield a
   concrete minimum message size at a specific n. The text should
   present sqrt(n) scaling as an asymptotic statement, or drop the
   concrete bit figure.

2. **The Holevo wording.** ADVANTAGE.md states that by Holevo's
   theorem the referee "learns the equality answer and provably
   almost nothing about records of 1,536 bits or more", framing the
   12-bit accessible-information cap as a guarantee that only the
   equality bit leaks. Holevo bounds the total classical information
   accessible from a 12-qubit state at 12 bits; it does not
   guarantee that the referee learns only the 1-bit equality answer
   (up to 12 bits could in principle be extracted, and the bound is
   about information quantity, not about which function of the
   record is revealed). The privacy claim should be restated as the
   12-bit cap it is.

3. **Copy-complexity accounting in the communication claim.** The
   claim counts one 12-qubit fingerprint per record. A SWAP-test
   decision, however, consumes the states it measures, and at the
   shot counts this repo uses (4,096 per pair) it requires 4,096
   fresh copies of each party's 12-qubit fingerprint per decision,
   i.e. 4,096 x 12 qubits transmitted per party per decision, unless
   copies are pre-shared or otherwise amortised. Any comparison
   against a classical per-decision communication cost must use the
   copy-inclusive figure. Relatedly, the Buhrman-Cleve-Watrous-de
   Wolf result guarantees bounded error over all input pairs via an
   error-correcting construction; the spectral fingerprint has no
   worst-case overlap bound (the closest distinct pair in Study 3
   measures 0.7555), so the number of copies a bounded-error decision
   needs here is set by the measured margin, not by the cited
   theorem.
