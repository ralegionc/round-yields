# Do chemists round their numbers?

When a chemist makes something, they report the **yield**: how much they got compared with the most that's possible. If everything worked perfectly, it's 100%.

83% looks like a measurement. 85% looks a bit like "about 85%". So do chemists round? And if they do, do they round **up**? I checked 818,000 reactions from US patents. **They round a little. But they don't cheat upwards.**

![How often each yield is reported](figures/01_comb.png)

Do you see the spikes? They're at the multiples of 5.

## How do you measure rounding?

People who study populations know the problem. If you ask people their age, far too many say 40 or 50. So they invented the **Whipple index**. It compares how often multiples of 5 appear with how often they *should*. 100 means nobody rounds, and 500 means everybody does.

For the patents I got **121**. That fits about 1 in 20 yields having been rounded to a multiple of 5.

**Is that really rounding?** I checked with data from laboratory robots, where a machine measures every yield. There the index is about 102. So nature doesn't like multiples of 5. People do.

## Do they round up?

The text of a patent often also says how many grams went in and how many came out. From that I can calculate the yield myself and compare.

If chemists rounded up, the reported number would usually be higher than mine. It is in **48%** of the cases, which is about half. So no. I'd predicted at least 60%, and I was wrong.

## What does "100%" mean?

I also looked at the reactions where the patent says 100%. In **42%** of them, the numbers give *more* than 100%! That's impossible, isn't it?

It just means that the product wasn't clean. If it's still wet, you're also weighing the water. It happens most often with salts. The chemist sees 106%, knows it can't be, and writes 100.

## Two more results

- **It got better.** Before 1990 the index was 140. Since 2000 it's been about 120.
- **Scientific journals round more than patents:** 144 against 120. I hadn't expected that.

## Try it yourself

```bash
git clone https://github.com/ralegionc/round-yields
cd round-yields
pip install -r requirements.txt
python -m pytest -q
```

For the whole study you need two files from [figshare](https://figshare.com/articles/dataset/Chemical_reactions_from_US_patents_1976-Sep2016_/5104873) in the folder `data/raw/`. Then run `python -m src.load`, `python -m src.analysis` and `python -m src.figures`.

You can try the idea on anything where people write down numbers: prices, distances, how long they slept.

## What it can't tell you

- **It can't say which single yield was rounded,** only how many.
- **Nor does it say anyone was dishonest.** Rounding is normal.
- **The text was read by a program,** which sometimes makes mistakes.

## Finding your way around the code

| File | What it does |
|---|---|
| `src/load.py` | Reads the reactions and removes copies |
| `src/metrics.py` | The Whipple index |
| `src/analysis.py` | The main tests |
| `src/mixture.py` | Estimates how many were rounded |
| `src/journals.py` | The comparison with journals |

Start with `metrics.py`. The index is only a few lines long.

## Want the details?

The [technical write-up](docs/TECHNICAL.md) has both rounds, and [PREREGISTRATION.md](PREREGISTRATION.md) has the predictions.
