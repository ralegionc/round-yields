import numpy as np
import pytest

from src.metrics import round_half_up, cluster_ratio_boot, poisson_weights, whipple, whipple_counts
from src.parse import decimals, era, parse_yield, strip_reaction


# K4: every format pattern seen in the schema check.
@pytest.mark.parametrize("s,expected", [
    ("86%", (86.0, True)),
    ("7%", (7.0, True)),
    ("100%", (100.0, True)),
    ("86.9%", (86.9, False)),
    ("86.25%", (86.25, False)),
    ("4.5%", (4.5, False)),
    ("4.25%", (4.25, False)),
    (" 92% ", (92.0, True)),
    ("12345.6%", (12345.6, False)),
])
def test_clean_formats_parse(s, expected):
    assert parse_yield(s) == expected


@pytest.mark.parametrize("s", ["~90%", ">95%", ">100%", "80 to 85%", "80-85%",
                               "Infinity%", "", None, "90", "quant.", "<5%", "~100%"])
def test_dirty_formats_rejected(s):
    assert parse_yield(s) is None


def test_decimals():
    assert decimals("90%") == 0
    assert decimals("90.0%") == 1
    assert decimals("90.25%") == 2
    assert decimals(">90%") is None


def test_strip_reaction_removes_maps_and_extension():
    s = "[Cl-].[Al+3].[Cl:5][CH2:6]C>>[Cl:5][CH2:6]C |f:0.1|"
    assert strip_reaction(s) == "[Cl-].[Al+3].[Cl][CH2]C>>[Cl][CH2]C"


def test_strip_reaction_same_for_renumbered_maps():
    a = "[CH3:1][OH:2]>>[CH3:1]O"
    b = "[CH3:7][OH:9]>>[CH3:7]O"
    assert strip_reaction(a) == strip_reaction(b)


def test_era_bins():
    assert era(1976) == "1976-1989"
    assert era(1990) == "1990-1999"
    assert era(2009) == "2000-2009"
    assert era(2016) == "2010-2016"
    assert era(2017) is None


def test_whipple_uniform_is_100():
    v = np.arange(23, 98)  # one of each integer in the window
    assert whipple(v) == pytest.approx(100.0)


def test_whipple_all_multiples_is_500():
    v = np.array([25, 30, 50, 95] * 10)
    assert whipple(v) == pytest.approx(500.0)


def test_whipple_ignores_outside_window():
    v = np.concatenate([np.arange(23, 98), [100] * 1000, [5] * 1000, [98] * 50])
    assert whipple(v) == pytest.approx(100.0)
    assert whipple_counts(v) == (15, 75)


def test_whipple_large_smooth_sample_near_100():
    rng = np.random.default_rng(1)
    v = np.rint(rng.beta(5, 2, size=200_000) * 100)
    assert 95 < whipple(v) < 105


def test_whipple_detects_injected_heaping():
    rng = np.random.default_rng(2)
    v = np.rint(rng.uniform(0, 100, size=100_000))
    heap = rng.random(v.size) < 0.2
    v[heap] = np.rint(v[heap] / 5) * 5
    assert whipple(v) > 150


def test_cluster_boot_reproducible_and_centred():
    num = np.array([3, 1, 4, 1, 5])
    den = np.array([10, 10, 10, 10, 10])
    w1 = poisson_weights(5, n_boot=200)
    w2 = poisson_weights(5, n_boot=200)
    assert np.array_equal(w1, w2)
    b = cluster_ratio_boot(num, den, w1)
    assert abs(np.nanmedian(b) - 14 / 50) < 0.05


def test_round_half_up_has_no_even_bias():
    v = np.arange(200, 1000) / 10.0  # 20.0 .. 99.9, every tenth
    r = round_half_up(v).astype(int)
    assert round_half_up([86.5, 87.5, 0.5])[:2].tolist() == [87.0, 88.0]
    counts = np.bincount(r)[21:99]
    assert counts.min() == counts.max() == 10


# Round 2: reaction featurizer and journal extractor
from src.features import featurize  # noqa: E402
from src.journals import extract  # noqa: E402


@pytest.mark.parametrize("rxn,cls,salt", [
    ("Brc1ccccc1.OB(O)c1ccccc1>[Pd]>c1ccc(-c2ccccc2)cc1", "pd_coupling", False),
    ("CC(=O)c1ccccc1.[BH4-].[Na+]>CO>CC(O)c1ccccc1", "reduction", False),
    ("CC(C)(C)OC(=O)NC1CC1>O=C(O)C(F)(F)F.ClCCl>NC1CC1", "deprotection", False),
    ("O=C(O)c1ccccc1.NC>CN(C)C=O>CNC(=O)c1ccccc1", "amide", False),
    ("Oc1ccccc1.BrCC>CN(C)C=O>CCOc1ccccc1", "alkylation", False),
    ("CC(C)(C)OC(=O)NC1CC1>Cl.CCOCC>NC1CC1.Cl", "deprotection", True),
])
def test_featurize_classes(rxn, cls, salt):
    f = featurize(rxn)
    assert f[0] == cls and f[1] == salt


def test_featurize_solvents():
    assert featurize("O=C(O)c1ccccc1.NC>CN(C)C=O>CNC(=O)c1ccccc1")[4] is True
    assert featurize("CC(=O)c1ccccc1.[BH4-].[Na+]>CO>CC(O)c1ccccc1")[5] is True


def test_journal_extract_patterns_and_ranges():
    t = ("The product was obtained in 87% yield. Compound 3 (0.85 g, 2.31 mmol, 92.5%) as a solid. "
         "Yield: 64%. Yields ranged 80-90% yield.")
    got = {(p, v) for p, v, _, _ in extract(t)}
    assert got == {("p1_pct_yield", "87"), ("p3_mass_mmol_pct", "92.5"), ("p2_yield_colon", "64")}
