# Pre-registration, round 2: Round Yields

Written 2026-12-10, after round 1 (see `../PREREGISTRATION.md` and the README) and before any round 2 outcome was computed.

**What I already know from round 1.** The pooled and per-era Whipple indices, the yield histogram, the share of "100%" rows with a computed yield above 100.5% (42% overall), and the rounding-direction shares. **What I have not looked at.** Anything broken down by reaction type, product structure, solvent, inventor, company or journal; any posterior from a rounding model; any journal yield; any machine-learning result.

Round 2 has four strands. Each has its own known-answer check, and a strand's hypotheses are read only if its check passes.

---

## Strand 1: a model of how each yield was written

### Model

A coarsened-data mixture (Heitjan and Rubin 1990). Each reaction has a latent integer yield y in 0 to 100 drawn from a smooth cell-specific distribution p_c(y). The reported integer r is:

* y itself, with probability 1 − π5_c − π10_c,
* y rounded to the nearest multiple of 5, with probability π5_c,
* y rounded to the nearest multiple of 10, with probability π10_c.

Halves round up. log p_c is a second-order Gaussian random walk over y (smoothness prior), so the model can only call a spike "rounding" if it is sharper than the neighbouring integers. Cells are era (4) × reaction class (6, below) = 24 cells. π5_c and π10_c get a hierarchical logit-normal prior across cells. Fitted with NUTS in PyMC or NumPyro, whichever installs cleanly on this Windows machine (same model; 4 chains, 1,000 draws after 1,000 tuning) on integer-reported yields from 10 to 99 (100 is left out because capping, strand 3, is a separate process). Likelihood: multinomial counts per cell, so the 818k rows reduce to 24 × 90 counts.

**Reaction class** from the reaction SMILES, first match wins: (1) Pd-catalysed coupling (Pd among reactants or agents; bond changes are not checked), (2) hydrogenation or reduction (H2, NaBH4, LiAlH4, DIBAL or a boron/aluminium hydride among reactants or agents), (3) Boc or ester removal (TFA or HCl agent and a tert-butyl group lost from reactant to product), (4) amide formation (product has more C(=O)N groups than any reactant and a carboxylic acid or acyl chloride reactant), (5) N- or O-alkylation (alkyl halide reactant), (6) other.

The per-reaction output is the posterior probability that a reported multiple of 5 was rounded: P(rounded | r, c) = 1 − (1 − π5_c − π10_c) p_c(r) / P_c(r).

### Known-answer checks

* **S1-K1 (recovery):** on 20 synthetic datasets with the same cell sizes, smooth true distributions taken from the computed-yield histogram, and known π5 in [0.01, 0.10] and π10 in [0, 0.05], the posterior mean recovers π5 within ±0.01 and π10 within ±0.01 in at least 90% of cell-datasets. (Fit by the same code.)
* **S1-K2 (convergence):** R-hat < 1.01 for every π, no divergences above 1% of draws.

### Hypotheses

* **S1-H1 (the model agrees with the comparator).** Among rows reporting an integer multiple of 5 in 25 to 95 that also have a computed yield in (0, 200], call a row "disagreeing" if 0.5 < |text − computed| ≤ 5. For each cell, the excess disagreement = (disagreeing share among multiples of 5) − (disagreeing share among other integers in 25 to 95). Across the 24 cells, the Spearman correlation between excess disagreement and the model's mean P(rounded) for multiples of 5 is at least 0.5. Cells with fewer than 300 such rows are dropped and counted.
* **S1-H2 (rounding varies by reaction class).** Within the 2000–2016 eras, the posterior of max(π5 + π10) − min(π5 + π10) across the six classes has 95% credible interval above 0.02.

### Exploratory

* Which classes round most; π5 vs π10 split; whether rounding peaks at a particular yield region (the model does not let it vary, so look at residuals).

---

## Strand 2: is rounding a habit of the person or of the company?

**Status when written:** the PatentsView inventor and assignee tables moved to the USPTO Open Data Portal in 2026, which needs an API key. This strand runs only if the tables are obtained, unchanged from what is written here.

### Design

Join each deduplicated reaction to its patent's disambiguated inventors and assignee. A reaction's outcome is its strand-1 posterior P(rounded) (multiples of 5 only) and, as a model-free outcome, an indicator that the reported integer is a multiple of 5 (all integer yields in 23 to 97, where chance is 0.2).

Fit a linear probability model with crossed random effects for first-listed inventor and for assignee, plus fixed effects for era and reaction class, on inventors with at least 30 reactions and assignees with at least 100.

**Movers:** inventors who appear under at least two assignees with at least 15 reactions each. For each mover, compute their multiple-of-5 share at each company and that company's share excluding the mover.

### Known-answer check

* **S2-K1:** a permutation that shuffles inventor labels within assignee and era gives an inventor variance component within 10% of zero on average over 20 shuffles.

### Hypotheses

* **S2-H1:** the inventor variance component is larger than the assignee variance component (posterior or bootstrap probability ≥ 0.9).
* **S2-H2 (movers):** across movers, the correlation between a mover's share at company A and at company B is at least 0.3, and larger than the correlation between the mover's share at B and B's share excluding the mover.

---

## Strand 3: why products weigh more than 100%

### Data

Rows with a computed yield in (0, 200] and an integer or decimal text yield, deduplicated. Outcome: **overshoot** = computed yield > 100.5%.

Predictors from the reaction SMILES with RDKit:

* **Salt product:** the product SMILES has two or more components, one of which is a common acid or counterion (HCl, HBr, TFA, methanesulfonic acid, p-toluenesulfonic acid, sulfuric acid, a halide anion, sodium or potassium cation).
* **H-bond donors** of the largest product component (RDKit Lipinski NumHDonors), capped at 5.
* **High-boiling solvent:** DMF, DMSO, NMP, DMA or water among reactants or agents. **Volatile-only:** the only solvents are among DCM, chloroform, diethyl ether, THF, ethyl acetate, hexane, pentane, methanol, acetone.
* Controls: era, reaction class, product heavy-atom count (log).

### Known-answer check

* **S3-K1:** overshoot is rarer when the text yield has one decimal than when it is integer 100 (the decimal rows were written by someone who weighed and computed carefully). Required: overshoot share among one-decimal text rows < overshoot share among integer-100 rows.

### Hypotheses (logistic regression, patent-cluster bootstrap 1,000)

* **S3-H1:** salt products overshoot more: odds ratio ≥ 1.5, CI above 1.
* **S3-H2:** each extra H-bond donor raises the odds of overshoot: OR per donor ≥ 1.10, CI above 1.
* **S3-H3:** high-boiling solvent present vs volatile-only: OR ≥ 1.3, CI above 1.

---

## Strand 4: patents vs journals

### Data

Full text of open-access articles in PubMed Central (efetch XML, body text, no supporting information) from three journals that print experimental sections in the article: *Beilstein Journal of Organic Chemistry*, *Molecules*, and *ACS Omega*, all years available. Requests use a generic tool name and no personal details.

Yields are extracted with three patterns, all case-insensitive:

1. `NN% yield` or `NN.N% yield`
2. `yield: NN%` or `yield NN%`
3. a parenthesis with a mass, an amount in mmol and a percentage: `(0.85 g, 2.31 mmol, 87%)`

Duplicates within an article (same value, same pattern, within 200 characters) are dropped. Values above 100 are kept for the over-100 count and left out of the Whipple window as in round 1.

### Known-answer check

* **S4-K1 (extraction precision):** I read the surrounding text of 150 matches drawn at random (50 per pattern), before computing any Whipple index on journal data, and judge whether the number is the isolated yield of a reaction. Precision must be at least 90% overall. A pattern under 80% is dropped.

### Hypotheses

* **S4-H1:** journal yields are heaped: Whipple ≥ 110, article-cluster bootstrap CI above 105.
* **S4-H2:** journals heap less than patents of the same years: W(journals) < W(patents, 2010–2016), with the difference's CI (article and patent clusters resampled independently) above 0.
* **S4-H3:** the spike at 100 is smaller in journals: count(100) / mean count(95–99) is lower in journals than in patents (2.2 in round 1).

---

## Machine-learning test (part of strand 1)

Does heaping hurt a yield predictor?

* **Training set:** integer-reported patent yields (10 to 99), deduplicated, from patents whose number hashes into 80% of patents.
* **Test set:** one-decimal patent yields (not rounded to an integer, so not heaped by construction) from the other 20% of patents.
* **Features:** 2,048-bit Morgan fingerprints (radius 2) of the product and of the reaction difference (product minus reactants), concatenated. **Model:** LightGBM regressor, fixed hyperparameters (500 trees, learning rate 0.05, 63 leaves, seed 0).
* **Labels:** (a) raw reported yield; (b) de-heaped yield, the strand-1 posterior mean of y given r and cell.
* **ML-H1 (prediction: heaping does not matter):** the test MAE of (b) is within 0.1 points of (a). A gain larger than 0.1 points would be a surprise worth reporting.
* **ML-K1:** the model beats predicting the training mean by at least 1 point MAE, otherwise ML-H1 is not interpretable.

---

## What would change the conclusions

* If S1-K1 fails, the mixture cannot separate rounding from a lumpy true distribution, and strands 1 and 2 (model outcome) and the ML test are reported as not interpretable. Strand 2's model-free outcome still stands.
* The reaction-class rules are crude. Class differences in S1-H2 could reflect the rules, not chemistry.
* Journal articles and patents differ in who writes them and in which reactions they report; S4-H2 compares writing cultures, not chemists.

---

## Amendment 1 (2026-12-10, after one synthetic fit, before the real strand 1 fit)

The first synthetic dataset (S1-K1, set 0) took 33 minutes to fit, so 20 sets would take about 11 hours. In that set, every cell with at least 10,000 reactions recovered π5 and π10 within ±0.01 (12 of 12 cells). Cells below 10,000 often missed, by up to 0.04 in the smallest cell (90 reactions). This is the expected small-sample limit, not a coding error.

Changes, all decided from synthetic data only (no real strand 1 output has been computed):

1. **S1-K1 uses 6 synthetic sets** (set 0 plus sets 1 to 5), not 20.
2. **S1-K1 is judged on cells with n ≥ 10,000 only**, with the same rule (≥ 90% of cell-datasets within ±0.01 on both π5 and π10). Recovery in smaller cells is reported but not judged.
3. **S1-H1 and S1-H2 use only cells with n ≥ 10,000.** Smaller cells are still fitted, because they inform the hierarchical prior, but their π values are not interpreted. If a class has no cell of that size in 2000–2016, S1-H2 uses the classes that do and says so.
4. The ML test is unchanged. Reactions in small cells keep their raw labels in the de-heaped training set, because their π estimate is not trusted.

## Amendment 2 (2026-12-26, before any real strand 1 output was read)

1. **A synthetic set was a repeat, not a new test.** The local run that fitted "set 1" started its random generator fresh, so it re-drew set 0's rates and data. Only the sampler seed differed. That run is kept as `results/round2/discarded_set1_repeat_of_set0.csv` and does not count toward S1-K1. The runner now draws every set from set 0 onward and skips the ones it does not fit, so set k is the same data however the work is split.
2. **Fits moved to Kaggle CPU sessions** (the local machine needed up to 2.4 hours per fit). The model code is `src/mixture.py` unchanged, embedded in each kernel by `kaggle/make_runs.py`. Set 0 was fitted locally; sets 1 to 5 and the real fit run on Kaggle. S1-K1 is judged on sets 0 to 5 as Amendment 1 says.
