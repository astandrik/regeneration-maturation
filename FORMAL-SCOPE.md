# What the Lean proofs cover

The files import Std. The [verification harness](verification/lean.py) checks the compiler version, pins the five independent statement files, builds in a fresh directory, compiles the type checks, reads every required axiom report and replays each module with leanchecker in fresh mode. The allowed core axioms are propext, Classical.choice and Quot.sound. Missing names, unknown axioms, proof holes, errors and warnings cause failure.

| Module | Checked statements | Boundary |
|---|---|---|
| [Visit](formal/Visit.lean) | 8 | A count-to-rank inverse, simultaneous nonnegative shifts, an implication in the threshold graph, integer interval tests and the unshifted calendar obstruction. The paper proves the general signed shift directly. |
| [Design](formal/Design.lean) | 4 | Open rational interval intersection, a separately fixed event, an adversary's interior response, and equivalence of coverage and a rational interior-answer game. |
| [Balance](formal/Balance.lean) | 2 | Differences of two average lag intervals and the strict criterion under all disclosed shifts of bounded size. |
| [Ranks](formal/Ranks.lean) | 3 | Feasible per-rank choices, bounds for every rational score weight between zero and one, and extreme scores for unobserved histories. |
| [Early](formal/Early.lean) | 2 | Existence of a long record given cumulative counts and impossibility of making both HE-02 medians fit a shifted two-visit calendar. |

The 19 statements do not formalize every theorem in the manuscript. In particular, the proofs do not recover dates, verify the biological interpretation of the landmark, certify the calibration or counts of actual animals, or establish sampling guarantees. Assembly across ranks, interpolation in continuous intervals, the optimization implementation and exact empirical extrema have separate mathematical or computational checks. The calculation in the disclosure game is an auxiliary diagnostic. It is not evidence of an effect on animals.
