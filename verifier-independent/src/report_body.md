# Independent verification of the nine Bell tests

**Result: all nine claims are confirmed.** For every test the settings are legitimate, the quantum numbers are exact,
no pair of deterministic local strategies scores more than `claimed_local_bound`, and the bound is reached by an
explicit strategy, so it is the exact local maximum.

Only `spec/SPEC.md` and the nine `spec/*.json` files were read. All code here was written from scratch.

@@TABLE1@@

"Nodes" are search nodes of the proof run. They are deterministic: every repetition gave the same counts. Times are for 4
threads on a machine shared with other work, so they vary (T30: 73 s to 165 s wall in three runs).

## What was checked

1. **Settings** (`src/check_settings.py`, exact integers). Pauli strings are multiplied as explicit matrices. The
   generators commute, are independent and have an even number of Y's; the 2^n joint projectors are orthogonal, have rank
   one and add up to the identity; `shared_group_order` is right. The value of every shared string in every outcome is
   read off the matrices. The signs were derived a second time with symplectic arithmetic. As a third check, the
   agree/disagree relation is exactly the support of the ideal Born-rule distribution for every pair of outcomes.
2. **Quantum numbers** (`src/check_quantum.py`). The coefficients were recomputed as exact fractions and equal the claimed
   ones for every listed V. Separately, everything was recomputed numerically from the explicit state vector (n Bell
   pairs), explicit projectors, the explicit noisy density matrix and explicit no-click outcomes, for all setting pairs.
3. **Local bound** (`src/prover.cpp`, exact integers). See the next section.

## Why the local search is exhaustive

* For a fixed strategy of Alice the best reply of Bob splits setting by setting, so only Alice is enumerated.
* Alice's strategies are sorted by the set S of settings she answers. All 2^m sets are covered: one representative per
  symmetry orbit is searched, the orbits are marked in a bitmap, and their sizes add up to 2^m. The number of orbits
  agrees with Burnside's formula (`src/check_counts.py`), and `src/check_coverage.py` recomputes in Python, from the
  logged list of searched sets, that no set is missing or doubled.
* Every symmetry was found by a search on the integer table alone and is checked in the prover entry by entry before use.
* For each S the outcomes are searched by branch and bound. Each undecided setting keeps a list of outcomes that are still
  possible; an outcome is removed only if an upper bound for everything containing it is not above the claimed bound.
* One shortcut is used: by exchange symmetry there is an optimal pair in which Alice answers at most as many settings as
  Bob, and each of Bob's answers contributes a positive amount. The proof is in the header of `prover.cpp`. All nine proofs
  were repeated **without** this shortcut, with the same result.
* T10, T12 and both T15 were also proved without using any symmetry, T18 without setting permutations.

@@TABLE2@@

## Does the prover itself work?

* **Complete enumeration, no pruning:** T10 over all 9^10 = 3,486,784,401 strategies gives 12; T12 over all 4,412,961,713
  strategies that differ by more than a Pauli relabelling gives 96. Both equal the prover's result.
* **Small instances against brute force** (`src/validate.py`): @@VALIDATION@@ In each case the prover returned
  the brute-force maximum, said "proved" at the maximum and "exceeded" one unit below, also with the shortcut or the
  symmetries switched off.
* **Planted strategies on the full-size tables:** a separate heuristic produced @@PLANTED@@ good strategies; the prover had to
  find at least the same value on each answer pattern. It missed none. The heuristic itself reaches the claimed bound in
  all nine tests and never exceeds it.
* **Positive controls:** with the bound lowered by one unit the prover reports a violation in all nine tests. The
  strategies it prints were scored again from the JSON files alone (`src/check_strategies.py`).
* **Negative tests** (`src/negative_tests.py`): wrong symmetries and damaged tables are rejected, raised weights are
  noticed.
* Builds with bounds and undefined-behaviour checks ran clean, and the vectorised and plain versions visit the same nodes.

## Discrepancies and remarks

* No error was found in the claims or in the specification.
* `eta_crit_decimal` is rounded to 9 digits. Where it was rounded down (for example T12, V=1: 0.577350269 against
  0.5773502691896...) the sentence "violated for eta above eta_crit_decimal" is off by less than 5e-10.
* T15_noiseless: the bound 0 is already reached by never answering. The control strategy shown is a non-trivial one.
* T30: for equal settings the weights reward disagreement (+14) over agreement (-20). That is unusual but consistent: the
  claimed quantum numbers use the same convention. For the pairs that share only the identity both weights are 5, so the
  rule "they always agree" has no influence.
* T18, T24_noiseless, T24 and T24S have 1024 score-preserving outcome relabellings, four times more than the 256 Pauli
  conjugations. The prover uses them after checking each one.
* My own slips, all fixed before the final run: the first planted-strategy run reported misses for T15_noiseless because
  the recorder stored negative values as 0. Complete enumeration of a sample of these patterns showed that the prover was
  right (`logs/planted_first_full_run.log`). AddressSanitizer hangs in its own start-up on this macOS, so other
  bounds-checking options were used.

## Reproduce

`./run_all.sh` runs everything; `./run_all.sh extra` adds the repeats without symmetry and without the shortcut. At most 4
threads are used. Logs are in `logs/`; `src/make_report.py` builds this file from them. Used here: Apple M4, macOS, Apple
clang 17.0.0, Python 3.12.11 with numpy 2.5.5. Checksums of the input files are in `logs/input_sha256.txt`.
