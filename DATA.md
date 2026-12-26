# Primary inputs and derived records

Rannyele P. Ribeiro and colleagues, [Repeated regeneration prolongs the juvenile stage and extends lifespan in the annelid Platynereis dumerilii](https://doi.org/10.64898/2026.11.16.767108), bioRxiv v1, 18 November 2026. See the [archived PMC text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13803363/). The calculation pins native rasters. Rendered screenshots, browser printouts and revised PDFs are different inputs.

| Required local source | SHA-256 |
|---|---|
| [Article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13803363.1/PMC13803363.1.pdf) | `bbb5ddb9ec0b7a94189e9059e9935e230ca1821199cf4a0d64ea5d98c66af0b1` |
| [Supplement PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13803363.1/NIHPP2026.11.16.767108v1-supplement-1.pdf) | `a521f68302da9dab58cc65386d412bf4cb1ab745913f1e5ebff31950fc9933a3` |

The authors' PDFs are distributed separately by the original provider under the [CC BY-NC-ND 4.0 terms displayed on the article](https://creativecommons.org/licenses/by-nc-nd/4.0/). This software package does not include the PDFs, copied panels, photographs, raw experimental records or extracted rank CSVs. The local programs read a user's copies. The code license does not cover source materials. The figures here depict calculated bounds and hypothetical dates.

## Provenance

The two families are distinct. Within family 1 (HE-02), H and C respectively have 36 and 38 recorded deaths. In family 2 (HE-04), H and C each have 16. H denotes the repeated-regeneration group. C denotes controls. H and C have 16 and 29 recorded maturation ages in HE-02, and 16 each in HE-04. The authors exclude missing dates separately. Reported medians in this work are empirical medians. The analysis assumes age 181 as common entry, counts elapsed days through 700 and keeps age at death as distinct from the recorded maturation landmark.

- Lines 87–115 and 679–692 of the preprint give the biological comparisons. Lines 786–803 discuss checks, housing, assignment and blinding. Lines 1095–1108 give the analysis denominators and age conventions.
- Page 50 of the main file supplies death and maturation series by panel title. Some letters in the caption conflict with the panels. Page 57 and supplement page 1 contain the same daily-state raster. The decoded RGB arrays must match. The color assigned to maturity persists after deaths and is interpreted as cumulative entry.
- A rank is an order statistic in one series, never an animal identifier. T denotes deaths, U juvenile exits, M the maturation panel, R the cumulative state boundary. The primary model uses T, U and R. Imposing M and both medians adds a common-membership assumption. Early deaths enter both T and U with the same recorded age.
- The [source repository](https://github.com/rannypribeiro/Ribeiro_et_al_Highlander) inspected on 26 December 2026 contained the README and a protocol document in tree `ddca969217f3b19dca13db27e86d9be0a4c5efef`. That snapshot did not supply paired recorded ages. It may change.

## Reading the same study in different ways

1. [Reference](code/primary.py) uses midpoint strokes and sustained color changes. Some first ranks are covered. They have no observed point date. Thin, first and edge cases have extra horizontal tolerance. The marked edge has upper endpoint 700.
2. [Alternative automatic procedure](code/reread.py) follows the colored steps and estimates ticks and S1 boundaries separately. It was revised after discrepancies were seen. The widened model takes a coordinatewise envelope of these two readings and two alternative calibrations of the HE-04 death axis, before joint constraints. It allows mixtures. A reading that has no compatible integer model is not forced to fit.
3. [Independent visual reading](code/alternative_read.py) was made by a fresh AI reviewer before seeing any coordinates or code. For storage only, manual Fig. 1 positions are encoded as half-pixel offsets from the reference template. The computation reads S1 with a separate threshold method. The resulting 366 rank windows agree with those of the independent checker. This reading is not an additional member of the four-way envelope.
4. [Eight extra markers](code/vertical_read.py) use the extreme points of the two HE-04 sex plots, assuming the full arm is visible. These exploratory checks were chosen after seeing earlier calculations. The second locator refines each initial mark with a local darkness centroid. Neither the point visibility nor the pixel tolerance is a probability statement.

The four CSVs are created locally under inputs/. Integer ages, ties, explicit exceptions and ordered bounds are retained. The included [equal-time fixture](fixtures/equal.csv) is a constructed witness for the zero contrast under the stated primary reference windows and the extra median and one-day constraints. It is checked as an input, not claimed as recovered data. Other witnesses are computed from scratch.
