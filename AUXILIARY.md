# Auxiliary mathematical and statistical checks

These analyses document earlier questions about the same records. They are included to make the limits of interpretation explicit. The manuscript's conclusions do not rely on treating any reassignment tail as an experimental P value.

## How many individual dates would resolve a promised sign?

For a fixed admissible HE-04 table, take each labeled underlying event age to be free in its own half-open visit interval. The strict separation between visits permits all combinations of positions in the intervals. Do not constrain the mean lag, the ordering among worms or the shape of the relative delays. A query returns one true age exactly. The number of queries is not a suggested sample size.

Suppose a linear contrast Y with known coefficients is promised to be at most −δ or at least +δ, where δ is positive and both thresholds are strictly interior to the possible range. Absorb signed coefficients into the coordinate intervals and remove terms with zero weight. Let their positive widths in decreasing order be w₁,…,wₙ. The least worst-case number K of exact one-coordinate queries, even with deterministic adaptation, is the least k leaving a sum of widths at most 2δ.

### Proof

Read the widest K terms. A residual range of smaller width cannot contain both thresholds. At equality the sum of a nonempty collection of half-open intervals cannot attain both ends. Fully closed input intervals would change this conclusion. With u,v in [0,2], Y = u+v−2 and δ = 1, an answer 1 to the first query still allows both signs.

For the lower bound let L be the current infimum and W the width, with L < −δ < δ < L+W. If a query leaves width V > 2δ, reply at an interior distance z above its oriented lower endpoint such that

$$
\max(0,\delta-L-V) < z < \min(W-V,-\delta-L).
$$

Each lower candidate is strictly below each upper candidate by the assumed inequalities. The new infimum L+z keeps both thresholds interior. All interior sums are attainable, hence both signs remain compatible with the query transcript. No fewer than K distinct queries can drive V down to 2δ. Repeating queries does not help.

### Application and limits

Each of 64 events in HE-04 contributes a width of 3/16 or 4/16 day. For δ = 1 at most ten of the shortest coordinates can remain, since eleven would have unscaled width at least 33 and the budget is 32. Thus K = 54. The analogous counts are 59 for δ = 1/2 and 43 for δ = 2. See results/expanded.csv, results/queries.csv and [the verification program](verification/adversary.py). The two possible signs need not arise by perturbing a single common history. Aggregate sums, correlated reporting or a known age relation change the query model. With one entire event timeline supplied, 27 more exact ages guarantee residual diameter at most one day on the reference scale. That calculation concerns width alone. Actual answers can already settle a sign.

The fixed-set width rule is classical, including the equal-cost sorting rule in [Olston and Widom, §5.2](https://www.vldb.org/conf/2000/P144.pdf) and related probing in [Khanna and Tan](https://doi.org/10.1145/375551.375577). [Bakhvalov](https://doi.org/10.1016/0041-5553(71)90017-6) concerns worst-case approximation. [Dürr et al.](https://arxiv.org/abs/2404.17214) treat uncertain set selection. The short argument here connects the promised binary decision to a precision threshold. We make no priority claim.

## Alternative exact visit examples

The files certificates/visits.csv, certificates/reversal.csv, certificates/common_center.csv and the corresponding precision tables are retained for historical and model checks. They concern the original four-series example with a recorded gap sum of 58 per arm or the separate six-pixel intersection. They are not the manuscript's more constrained example. The published-table candidate is in certificates/extra_visits.csv, with 62 per arm and the additional vertical and independent-reading constraints. The suffixes short and long represent constructed durations of 4.5 and 6.5 days.

## Hypothetical assignment diagnostics

Suppose all labelings of the observed sizes are equally likely and each animal's scalar outcome stays fixed under every labeling. Remove k H animals and replace them by k controls. A new H-minus-C mean difference is at least the observed difference exactly when the sum of removed outcomes is at most the sum of incoming outcomes. Sort within arm. Every such indicator favors a smaller H vector and a larger C vector.

The algorithm maximizes the count for each scalar endpoint separately. Within each feasible box of median ranks, find the coordinate extrema and test whether a single vector can attain them using its total sum. If not, take a differing rank and two witnessed dates a<b. Split at an integer m with a≤m<b. Both children contain witnesses and fewer distinct endpoint vectors. Prune duplicates and dominated profiles. The finite recursion can grow exponentially. The product of factors $1+v z^{y_i}$ for age $y_i$ counts labeled subsets by size and sum, including repeated ages. A second program uses a pooled generating function. Ties count in the upper tail.

The numerical outputs include results/medians.csv, results/date_test.csv, results/tipping.csv, results/reassignment.csv and results/envelopes.csv. Exploratory J−rT bounds are not tests of a ratio. At fixed additional H age 182, a change of one hypothetical control date from 658 to 659 crosses a conventional threshold in one model. Age 659 is later than the age of HE-04 at preprint posting. This exercise is a sensitivity control only. The assignment and missingness law of the actual study is unavailable. Neither the observed groups nor the two families justify unrestricted reshuffling or population-wide inference.

## Other diagnostic files

- results/linkage.csv varies monotonicity conditions. results/lock.csv relaxes shared early dates for a residual. results/shared.csv holds the mature-time score fixed and checks the change in sign separately.
- results/threshold_check.csv varies the upper duration allowed for a hypothetical omitted animal. For HE-04 at eight pixels and up to four days of delay, the numerator of the minimum difference in 2J−T with one extra animal per arm is 514−L without medians. It becomes 560−L with medians, or 576−L with medians and strict one-day gaps. The upper limit L cannot exceed 519. A first failure at L = 515 therefore depends on dropping median information.
- The 47-day cap appearing in an auxiliary plot is purely illustrative. It was obtained by adding four to 43, one upper envelope under an earlier model. It has no standing as a physiological limit. The primary share calculation does not assume a mature-duration cap.
- results/offgrid.csv and results/calendar.csv concern hypothetical visits. Weekday feasibility is not proof of first detection. Blank cells or negative signed margins in the interval and query diagnostics indicate that the positive guarantee was unavailable.
