# S4-K1 audit verdict

Read by hand on 2026-12-11, before any Whipple index or count on journal data was computed. Sample: `s4_audit_sample.md` (50 random matches per pattern, seed 20261210).

| Pattern | Matches | Correct | Precision |
|---|---|---|---|
| p1 `NN% yield` | 73,950 | 47 / 50 | 94% |
| p2 `yield: NN%` | 53,739 | 50 / 50 | 100% |
| p3 `(m g, n mmol, NN%)` | 4,394 | 50 / 50 | 100% |
| **All** | | **147 / 150** | **98%** |

Rule: overall ≥ 90%, no pattern below 80%. **Pass.** No pattern is dropped.

The three misses, all in p1:

* #1: `(90−95% yield ...)`, the end of a range written with a Unicode minus sign (U+2212). The range filter only knew the hyphen and en and em dashes. Left as is, since the extractor was fixed in the pre-registration; at 1 in 50 it adds a small amount of 95 and 90 values.
* #6: `>70% yield`, a threshold, not a result.
* #40: `1H NMR analysis showed 59% yield`, an NMR yield, not an isolated yield.

Borderline cases counted as correct: overall yields over several steps (#12), yields cited from earlier papers (#14), and the last value of a list such as `89, 95, 90, and 96% yields` (#32).
