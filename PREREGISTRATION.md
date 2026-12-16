# Pre-registration: Round Yields

Written 2026-12-10, before any yield value was read. What I had looked at when writing this: row counts, how many rows have each yield field filled, the string formats of the yield fields with every digit replaced by `d` (for example `dd%`, `dd.d%`, `~dd%`), and the column names of the two control files. No histogram, mean, count of any particular value, or example yield has been looked at.

## Question

Chemists report reaction yields as percentages. Are those numbers rounded to "nice" values (multiples of 5, exactly 100%) more often than chance, and when they are rounded, do they get rounded up?

## Data

* **Patents:** Daniel Lowe's text-mined reactions from US patents (figshare 5104873, CC0): grants 1976 to Sep 2016 (1,808,937 rows) and applications 2001 to Sep 2016 (1,939,253 rows). Two yield fields:
  * `TextMinedYield`: the yield as written in the patent text.
  * `CalculatedYield`: the yield Lowe computed from the product amount and the limiting reagent amount stated in the same text. It is a ratio of two amounts, so it should not prefer round values. It is the within-reaction comparator.
* **Controls (machine-measured yields):** Ahneman et al. 2018 Buchwald–Hartwig HTE (3,955 reactions, column `Output`) and Perera et al. 2018 Suzuki–Miyaura HTE (5,760 reactions, column `Product_Yield_PCT_Area_UV`), both from the rxn_yields repository.

## Cleaning rules (fixed now)

1. **Parsing.** A text yield counts only if it is a single number followed by `%`, matching `^\d+(\.\d+)?%$`. Anything with `~`, `>`, `<`, `to`, `-`, or other text is dropped from the main analysis and its count reported. A calculated yield counts only if it matches the same pattern (so `Infinity%` is dropped).
2. **Integer vs decimal.** A text yield is "integer-reported" if it has no decimal point. Only integer-reported yields enter the Whipple index (H1, H2), because a yield written as 87.0% was not rounded to an integer.
3. **Duplicates.** The same reaction is often copied across a grant, its application and continuations. The dedup key is (reaction SMILES with atom-map numbers and the `|f:...|` suffix removed, TextMinedYield string, CalculatedYield string). Grants and applications are pooled, then one row per key is kept: the one with the earliest Year. Counts before and after are reported.
4. **Plausible range for the calculated yield.** H3 and H4 use only rows with a calculated yield in (0, 200]. Larger values are extraction errors (the formats show values in the thousands and beyond).
5. **Year:** the `Year` column (publication year). Eras: 1976–1989, 1990–1999, 2000–2009, 2010–2016.

## Measures

* **Whipple index (W)**, the standard demographic measure of age heaping, adapted to yields. Take integer-reported text yields from 23 to 97 inclusive (75 integers, of which 15 are multiples of 5: 25, 30, ..., 95). W = 100 × (count at multiples of 5) / (total count / 5). W = 100 means no preference for multiples of 5; W = 500 means every yield is a multiple of 5. The range stops at 97 so the spike at 100 (H4) cannot leak in, and starts at 23 to mirror the demographic convention of a symmetric window.
* **Confidence intervals:** 95% percentile intervals from 1,000 cluster bootstrap resamples over patent numbers (Poisson weights per patent, seed 20261210). Reactions in one patent share authors and habits, so the patent is the unit of resampling.

## Known-answer checks (must pass before the hypotheses are read)

* **K1 (method makes no heaping from smooth data):** W of the HTE control yields, rounded to the nearest integer, lies in [85, 115] for each control set that has at least 300 values in 23–97. A set with fewer values is skipped and reported.
* **K2 (the calculated column agrees with the text when the text was not rounded):** among deduplicated rows where the text yield has one decimal place (`dd.d%`) and the calculated yield is in (0, 200], the median |text − calculated| is at most 1.0 point, and at least 50% of rows are within 1.0 point. If K2 fails, the calculated column is not a valid comparator and H3 and H4b are not read.
* **K3 (the comparator itself is not heaped):** W of calculated yields in (0, 200], rounded to the nearest integer, lies in [90, 110].
* **K4 (parser):** unit tests on every format pattern seen in the schema check, including the dropped ones, pass.

If K1 or K3 fails, H1 and H2 are reported as "not interpretable" rather than pass or fail.

## Hypotheses and pass rules

**H1. Patent yields are heaped on multiples of 5.**
W of all deduplicated integer-reported text yields (23–97) is at least 120, and its 95% CI lower bound is above 110.

**H2. Heaping fell over time.**
W(2010–2016) is lower than W(1976–1989), and the 95% CI of the difference W(1976–1989) − W(2010–2016) lies above 0.

**H3. Rounding to a multiple of 5 goes up more often than down.**
Rows: integer-reported text yield that is a multiple of 5 in 25–95, calculated yield in (0, 200], and |text − calculated| ≤ 5 (larger gaps are treated as extraction errors, not rounding). Call a row "rounded up" if text − calculated > 0.5 and "rounded down" if text − calculated < −0.5 (rows within 0.5 are ordinary integer rounding and are left out). Share up = up / (up + down).
H3 passes if share up ≥ 0.60 and its 95% CI lower bound is above 0.55.
*Comparison group (reported, no pass rule):* the same share for integer text yields that are not multiples of 5. Symmetric calculation noise should give about 0.5 there.

**H4. The spike at exactly 100% is mostly capping, not quantitative yields.**
* **H4a:** count of integer text yields equal to 100 is at least 3 times the mean count at 95, 96, 97, 98 and 99.
* **H4b:** among rows with integer text yield 100 and a calculated yield in (0, 200], at least 30% have calculated yield > 100.5. That is, the measured amount exceeded the theoretical maximum (the product was wet, impure or crude) and the reported number was capped at 100.

## Exploratory (no prediction)

* W by year (yearly series), and W for grants vs applications.
* The share of text yields above 100%, by era.
* W by assignee for the 20 assignees with the most reactions, if a patent-to-assignee table can be joined (PatentsView). If the join fails, this is dropped and I say so.
* Terminal-digit profile: the share of integer yields ending in each digit 0–9, against the flat 10% line.
* Whether decimal-reported yields (`dd.d%`) show heaping at .0 and .5.

## What would change the conclusions

* If K2 shows that the text and calculated yields often disagree for reasons other than rounding, H3 cannot separate rounding from extraction error, and I say so.
* Heaping in the text field could come from the text miner, not the chemists (for example if it prefers to pick up one yield mention over another). The K3 check and the decimal-reported analysis are the guard against this, but they cannot rule it out fully.
* Patents are written by patent agents as well as chemists, so "chemists round up" may really be "patents round up". Journal yields are not in this dataset.
