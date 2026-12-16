# Round Yields

Do chemists round reaction yields to nice numbers, and when they do, do they round up?

I tested this on 818,000 deduplicated reactions text-mined from US patents (1976 to 2016), with the hypotheses and pass rules written down before any yield was read ([PREREGISTRATION.md](PREREGISTRATION.md)).

![Reported yields spike at multiples of 5 and at 100%](figures/01_comb.png)

## Short answer

* **Yes, they round to multiples of 5, but only a little.** The Whipple index, the demographers' measure of age heaping, is 121 (95% CI 120 to 122) where 100 means no heaping. That works out to roughly 5% of integer yields having been moved to the nearest multiple of 5.
* **It used to be worse.** Heaping was 140 in 1976 to 1989, fell through the 1990s, and has sat flat at about 120 since 2000.
* **No, they do not round up.** When a reported yield is a multiple of 5, it sits above the yield implied by the stated amounts in 48% of cases, which is no more than chance. This was the headline prediction, and it failed.
* **"100%" usually means "more than 100%, capped".** Of reactions written as 100% that also state the amounts, 42% weighed out more product than is theoretically possible (wet, crude or impure material) and only 7% weighed out less than 97.5%.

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

![Whipple index by year](figures/02_whipple_by_year.png)

### What the H3 failure means

Rounding to 5 does not go up. Both groups lean slightly below 0.5, because the reported yield is usually a little lower than the one computed from the amounts. Multiples of 5 lean down less than other integers (47.6% vs 44.3%), a gap of 3 points. That gap was not a pre-registered test, so read it as a hint, not a finding.

![Rounding direction](figures/04_rounding_direction.png)

### What sits behind "100%"

The spike at 100 is real (2.2 times its neighbours) but smaller than I predicted. What is behind it is clear: four in ten of these reactions recorded a mass above the theoretical maximum, and the patent wrote 100%. "Quantitative yield" in a patent is mostly crude material.

![Computed yield behind a reported 100%](figures/03_behind_100.png)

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

* These are **patent** yields, often written up by patent agents from lab notebooks. Journal yields may behave differently.
* Heaping could partly come from the text miner choosing among several yield mentions. K3 and the decimal analysis guard against obvious artefacts but cannot rule this out.
* The 5% heaping figure assumes a smooth underlying distribution locally, which is the standard Whipple assumption.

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
