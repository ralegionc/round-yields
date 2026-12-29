# Round Yields: technical write-up

For a plain-language introduction, start with the [README](../README.md).

Do chemists round reaction yields to nice numbers, and when they do, do they round up?

I tested this on 818,000 deduplicated reactions text-mined from US patents (1976 to 2016), with the hypotheses and pass rules written down before any yield was read ([PREREGISTRATION.md](../PREREGISTRATION.md)).

![Reported yields spike at multiples of 5 and at 100%](../figures/01_comb.png)

## Short answer

* **Yes, they round to multiples of 5, but only a little.** The Whipple index, the demographers' measure of age heaping, is 121 (95% CI 120 to 122) where 100 means no heaping. That works out to roughly 5% of integer yields having been moved to the nearest multiple of 5.
* **It used to be worse.** Heaping was 140 in 1976 to 1989, fell through the 1990s, and has sat flat at about 120 since 2000.
* **No, they do not round up.** When a reported yield is a multiple of 5, it sits above the yield implied by the stated amounts in 48% of cases, which is no more than chance. This was the headline prediction, and it failed.
* **"100%" usually means "more than 100%, capped".** Of reactions written as 100% that also state the amounts, 42% weighed out more product than is theoretically possible (wet, crude or impure material) and only 7% weighed out less than 97.5%.

**Round 2** (four more pre-registered strands, [below](#round-2)) adds three findings:

* **Journals round more than patents.** Yields in journal articles have a Whipple index of 144, against 120 for patents of the same years. Journals almost never write 100%.
* **Salts are why yields go over 100%.** Salt products weigh out over 100% about 6 times as often as other products (odds ratio 5.8). Solvents and hydrogen-bond donors predicted it and failed.
* **A rounding model puts the rate at 1 yield in 20**, the same in every reaction type, and correcting for it does not change what a yield-prediction model learns.

## Data

* **Patents:** Daniel Lowe's reactions from US patent grants (1976 to Sep 2016) and applications (2001 to Sep 2016), [figshare 5104873](https://figshare.com/articles/dataset/Chemical_reactions_from_US_patents_1976-Sep2016_/5104873), CC0. 3.75 million rows; 2.06 million have a clean yield; 818,000 remain after removing copies of the same reaction across a grant, its application and its continuations.
* Each row carries two yields: the one **written in the patent**, and one **Lowe computed** from the product and limiting-reagent amounts in the same paragraph. The computed yield is a ratio of two measured amounts, so it has no reason to prefer round numbers. It is the within-reaction comparator.
* **Controls:** two high-throughput experiment sets, where an instrument measured every yield: Ahneman et al. 2018 (Buchwald–Hartwig, 3,955 reactions) and Perera et al. 2018 (Suzuki–Miyaura, 5,760 reactions).

## Known-answer checks (all passed before the hypotheses were read)

| Check | Rule | Result |
|---|---|---|
| K1: smooth data gives no heaping | W of HTE yields in [85, 115] | Buchwald–Hartwig 102.7, Suzuki 101.5, **pass** |
| K2: computed yield agrees with text when the text was not rounded | median gap ≤ 1 point, ≥ 50% within 1 point (one-decimal text yields) | median 0.10, 80% within 1 point, **pass** |
| K3: the comparator is not heaped | W of computed yields in [90, 110] | 104.2, **pass** |
| K4: parser handles every format | unit tests | 32 tests, **pass** |

## Hypotheses

| | Prediction | Result | Verdict |
|---|---|---|---|
| H1 | Whipple index ≥ 120, CI above 110 | 121.0 (120.2 to 121.9) | **Pass**, narrowly |
| H2 | Heaping lower in 2010–2016 than in 1976–1989 | 140.3 vs 120.0, difference 20.3 (16.6 to 24.0) | **Pass** |
| H3 | Multiples of 5 rounded up ≥ 60% of the time | 47.6% (46.8 to 48.4) | **Fail** |
| H4a | Count at 100 ≥ 3 × mean count at 95–99 | 2.2 × | **Fail** |
| H4b | ≥ 30% of "100%" reactions computed above 100.5% | 41.7% (40.6 to 42.8) | **Pass** |

![Whipple index by year](../figures/02_whipple_by_year.png)

### What the H3 failure means

Rounding to 5 does not go up. Both groups lean slightly below 0.5, because the reported yield is usually a little lower than the one computed from the amounts. Multiples of 5 lean down less than other integers (47.6% vs 44.3%), a gap of 3 points. That gap was not a pre-registered test, so read it as a hint, not a finding.

![Rounding direction](../figures/04_rounding_direction.png)

### What sits behind "100%"

The spike at 100 is real (2.2 times its neighbours) but smaller than I predicted. What is behind it is clear: four in ten of these reactions recorded a mass above the theoretical maximum, and the patent wrote 100%. "Quantitative yield" in a patent is mostly crude material.

![Computed yield behind a reported 100%](../figures/03_behind_100.png)

## Exploratory (no predictions)

* **Terminal digits** (integer yields 10–99): 0 is 12.3% and 5 is 11.2%, against a flat 10%. 8 is next at 10.2%.
* **Yields written with one decimal** heap on .5 (13.4%) but avoid .0 (8.5%), probably because people who would write "87.0%" write "87%".
* **99 is high**: the count at 99 is as large as at 95, while 96 to 98 are 20% lower. Some chemists seem to avoid writing 100.
* **Grants vs applications:** W 124.8 vs 119.9; grants include the older years.
* **Yields above 100%** are rare and rising: 0.15% of clean yields in 1976–1989, 0.42% in 2010–2016.

## Deviations from the pre-registration

1. **Rounding bug fixed after the first run.** NumPy's `rint` rounds halves to the even integer, which put a fake even/odd sawtooth into the computed-yield histogram (it showed up in the first figure). Every rounding step now rounds halves up (`round_half_up` in `src/metrics.py`, with a test). This moved K3 from 103.6 to 104.2 and K1 by less than 0.1. No hypothesis verdict changed.
2. **The assignee comparison was not run.** It needs a patent-to-assignee join from PatentsView, which I have not downloaded yet.

## Caveats

* These are **patent** yields, often written up by patent agents from lab notebooks. Round 2 found journal yields are heaped more, not less.
* Heaping could partly come from the text miner choosing among several yield mentions. K3 and the decimal analysis guard against obvious artefacts but cannot rule this out.
* The 5% heaping figure assumes a smooth underlying distribution locally, which is the standard Whipple assumption.

## Round 2

Four more strands, each pre-registered before its outcome was computed ([docs/PREREGISTRATION_ROUND2.md](../docs/PREREGISTRATION_ROUND2.md), with two amendments written before the affected results were read). Each strand has a known-answer check, and its hypotheses were read only after the check passed.

### Strand 1: a model of how each yield was written

A coarsened-data mixture (Heitjan and Rubin 1990), fitted with NUTS in NumPyro. Each reaction has a latent yield from a smooth distribution, and it was written either as measured, rounded to 5, or rounded to 10. Cells are era by reaction type (24 cells). The fits ran on Kaggle CPU sessions; the code is `src/mixture.py`, sent to Kaggle by `kaggle/make_runs.py`.

| | Rule | Result | Verdict |
|---|---|---|---|
| S1-K1: recovers known rounding rates | ≥ 90% of cells within ±0.01, 6 synthetic sets | 97% in cells with ≥ 10,000 reactions (51% in smaller cells, which are not interpreted) | Pass |
| S1-K2: sampler converged | R-hat < 1.01, divergences ≤ 1% | R-hat 1.004, no divergences | Pass |
| S1-H1: the model agrees with the computed-yield comparator across cells | Spearman ≥ 0.5 | 0.46 over 12 cells | **Fail**, narrowly |
| S1-H2: rounding varies by reaction type | spread of rates CI above 2 points | 1.4 points (0.8 to 2.0) | **Fail** |
| ML-K1: the yield predictor learns something | beats the mean by ≥ 1 point MAE | 18.0 vs 19.8 | Pass |
| ML-H1: de-heaped labels do not help | MAE within 0.1 points | 0.002 points better | **Pass** (prediction of no effect) |

About 5% of integer yields were rounded since 2000, in every reaction type from amides (4.1%) to Pd couplings (5.4%). The 1976 to 1989 cell rounded twice as often (10.6%). The ML result is partly built in: rounding to the nearest 5 is symmetric, so the model's best guess for a reported 80 is still about 80, and the average training label moved by only 0.007 points.

![Rounding rate by cell](../figures/07_rounding_by_cell.png)

### Strand 2: is rounding a habit of the person or of the company?

**Not run.** It needs PatentsView's inventor and assignee tables, which moved in 2026 to the USPTO Open Data Portal and now need an API key. The analysis is pre-registered and will run unchanged if the tables are obtained.

### Strand 3: why products weigh more than 100%

Logistic regression on 406,000 reactions with a computed yield, patent-cluster bootstrap. The known-answer check passed: yields written to one decimal overshoot far less often (3.6%) than ones written as 100 (41.7%).

| Hypothesis | Result | Verdict |
|---|---|---|
| S3-H1: salt products overshoot more (OR ≥ 1.5) | OR 5.8 (5.2 to 6.3); raw 23% vs 4% | **Pass** |
| S3-H2: each extra H-bond donor raises the odds (OR ≥ 1.10) | OR 1.02 | **Fail** |
| S3-H3: high-boiling solvents (DMF, DMSO, water) raise the odds (OR ≥ 1.3) | OR 0.82 (0.79 to 0.86), the other way | **Fail** |

Salts (mostly HCl and TFA salts from deprotections) hold extra acid and water. The solvent reversal was not predicted. One possible reason, untested: reactions in DMF or water usually go through an aqueous wash and a column, while reactions in volatile solvents are often just evaporated and the crude weighed.

![Overshoot odds ratios](../figures/06_overshoot_odds.png)

### Strand 4: patents vs journals

110,000 integer yields from 14,000 open-access articles in *Molecules*, *ACS Omega* and the *Beilstein Journal of Organic Chemistry* (PubMed Central full text). Extraction precision, checked by hand on 150 random matches before any journal statistic was computed: 98% ([docs/s4_audit.md](../docs/s4_audit.md)).

| Hypothesis | Result | Verdict |
|---|---|---|
| S4-H1: journal yields are heaped (W ≥ 110) | 144 (142 to 146) | **Pass** |
| S4-H2: journals heap less than patents of 2010 to 2016 | 144 vs 120, the other way | **Fail** |
| S4-H3: smaller spike at 100 in journals | 0.26 times its neighbours, vs 2.2 in patents | **Pass** |

All three journals sit at 143 to 146. Exploratory: yields written in running prose ("obtained in 87% yield") score 148, while yields written next to the weighed amounts, "(0.85 g, 2.31 mmol, 87%)", score 119, about the same as patents. Most patent yields come from that second form. So heaping seems to follow how the number is written more than who writes it.

![Journals vs patents](../figures/05_journals_vs_patents.png)

### Round 2 deviations

1. **Amendment 1:** synthetic fits were too slow to run 20 sets locally, so S1-K1 used 6 sets, and only cells with at least 10,000 reactions are interpreted (decided from synthetic data only).
2. **Amendment 2:** one local synthetic set restarted its random generator and repeated set 0 exactly. It was discarded (`results/round2/discarded_set1_repeat_of_set0.csv`), the runner now draws every set from set 0, and the remaining fits moved to Kaggle.
3. **ML test:** LightGBM's scikit-learn wrapper was swapped for its native training API, with the same settings.
4. **Strand 4 extractor:** a range written with a Unicode minus sign ("90−95%") slips past the range filter. It was 1 of the 150 audited matches and is left as pre-registered.

## Reproduce

```
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt
# put the two .rsmi files from figshare 5104873 in data/raw/, the two HTE xlsx files in data/raw/hte/
.venv/Scripts/python -m pytest -q
.venv/Scripts/python -m src.load
.venv/Scripts/python -m src.analysis
.venv/Scripts/python -m src.figures
```

Results land in `results/results.json`; figures in `figures/`.

Round 2: `python -m src.features`, then `python -m src.strand3`, `python -m src.journals fetch` and `python -m src.strand4 run`. For strand 1, export inputs and build the Kaggle kernels with `python kaggle/make_runs.py`, download their outputs into `results/round2/kaggle/`, then run `python -m src.strand1 summary`, `python -m src.strand1 real` and `python -m src.ml_test`. Figures: `python -m src.figures_round2`.
