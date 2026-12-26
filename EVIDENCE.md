# How to check the paper

All comparisons are H minus C, separately within family. A day is an elapsed day. We use J for days up to recorded maturation or death if earlier, T for days alive and P = T − J. H includes repeatedly regenerating worms and C their uncut siblings. Every mean divides by the number of known deaths, unless an omission scenario explicitly augments that population. For the reported shares the denominator is the mean T difference, checked positive before division. A share over 100% is possible.

## Evidence map

The paths in the second column are relative to the directory exported with the out option. An age appearing next to another age at the same rank in a file is a mathematical alignment unless stated otherwise.

| Check | File or files | Separate verification |
|---|---|---|
| Three means, two streams, primary state model and additionally linked model | results/readings.csv, results/with_medians.csv | [Daily states](verification/daily.py) and [release checks](verification/release_check.py) use backward reachability and forward signed costs. A zero residual at a claimed ratio certifies its minimum. |
| Two curves, missing histories and reporting delays | results/two.csv and certificates/two.json | [Direct formula](code/two.py) versus [labeled examples and full integer solver](verification/two_check.py). All 72 estimates, 288 linear minima and 144 arm histories are checked. |
| One control record spans at least 21 days | results/short_proof.csv and certificates/short_proof.json | [Six-rank check](verification/short_check.py) bounds a single individual without matching equal rank numbers. Each lower bound has an attainable upper witness. |
| Timing through age 365 | results/anomaly.csv, certificates/anomaly.json, results/shared.csv | [Alternative daily costs](verification/release_check.py) and [state-day shifts](verification/timing.py). The shared-date comparison uses the mature-only score in both models. The residual with separate dates includes fictitious days. |
| Attribution of the one-date threshold | results/tie_cost.csv and certificates/tie_cost.json | [Tie and pixel controls](verification/tie_check.py) check 360 paths across 180 combinations, including one-day floors and a different pixel convention. |
| Profile at every integer age | results/horizons.csv, results/spans.csv, results/negative_days.csv | [Daily states](verification/daily.py) verifies the 6,240 full profile endpoints and 1,560 additional upper bounds. Different extremal histories can be required at different ages. |
| Lost mature phases | results/hidden.csv and certificates/hidden.json | [Independent hidden-phase computation](verification/hidden_check.py) checks the level sum and a separate subset calculation. Hidden phase, classification error, late observation and omission are different assumptions. |
| Additional marker restrictions and the equal-62 example | results/vertical.csv, results/extra_visits.csv, certificates/extra_visits.csv | [Enumeration](verification/extra_check.py) checks visit feasibility, all 32 records, the extra extremes and all four histories. The new witness uses both horizontal readings and both most restrictive marker checks. |
| Ambiguity across recorded visits | results/visit_reads.csv, results/expanded.csv, results/balance.csv, results/common_scalar.csv | [Direct enumeration](verification/visit_enum.py), [R](verification/visits.R), [endpoint witnesses](verification/balance_check.py). The recorded list counts carry no probabilities. |
| Exact certificates | certificates/bounds.json, certificates/equal.csv | [Primal/dual check](verification/certify.py), [separate R checks](verification/external.R) and small exhaustive controls. A fixed witness establishes existence only. |

## Numbers useful for spot checks

The state-only proportions are 76977/80159 and 1503/1640. Linking the additional maturation panel and imposing the reported medians yields 38779/40218 and 1511/1631. The alternative reader obtains 76939/80066 and 1503/1640 for the state-only models. The two-stream minimum under wider three-pixel intervals, four days of lag and one possible omission per arm is 3086/4047 and 914/1669.

The day-365 HE-02 sign can be checked directly. By day 313 at least 28 controls have exited the juvenile state. Fewer than 28 have died before day 328. At least one living exit must have been a maturation no later than day 307. That record alone implies a total of at least 21 mature days. Its identity is unknown. Among the H worms only one could have contributed at all, for at most one day. This certifies an upper difference of −359/684 without finding the sharp total. With the full reference constraints the sharp value is −449/684. When other events may lag by at most four days, allowing one control death to lag by up to 16 days can reverse the sign only with 24 other tied underlying ages. A one-day minimum in every maturer keeps the sharp upper contrast negative throughout the examined range. The center of the first changed column moves the first positive delay to 17 days in the ties-allowed model. These are limits for specified measurement conventions, not factual delays.

The visit example has C and H recorded maturation totals 4504 and 6060 and death totals 4566 and 6122. Each group has 62 days between its two sets of dates. Holding every underlying death fixed can give 4.5 or 6.5 days per worm, and a second construction holds all maturation dates fixed. These choices are conditional on the free-interval model. Common fractional delays can remove a sign on the same table. The example neither identifies these dates nor implies any particular amount of time after spawning.

## Limits

The original study, the supplementary files, the alternative readers and every repeat computation concern the same records. They are not independent experiments. Graphical envelopes have no nominal sampling coverage. No parameter here measures the rate of human aging, and the selected timing models are not a recommendation to intervene.
