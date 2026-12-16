"""Parsing and cleaning rules from PREREGISTRATION.md (Cleaning rules 1-5)."""
import re

_NUM_PCT = re.compile(r"^(\d+)(?:\.(\d+))?%$")
_ATOM_MAP = re.compile(r"\[([^\]:]+):\d+\]")


def parse_yield(s):
    """Return (value, is_integer) for a clean 'NN%' or 'NN.N%' string, else None.

    Anything with ~, >, <, 'to', ranges or other text is rejected (rule 1).
    """
    if s is None:
        return None
    s = s.strip()
    m = _NUM_PCT.match(s)
    if not m:
        return None
    whole, frac = m.group(1), m.group(2)
    value = float(whole + ("." + frac if frac is not None else ""))
    return value, frac is None


def decimals(s):
    """Number of decimal places in a clean yield string, or None if not clean."""
    s = (s or "").strip()
    m = _NUM_PCT.match(s)
    if not m:
        return None
    return 0 if m.group(2) is None else len(m.group(2))


def strip_reaction(smiles):
    """Remove atom-map numbers and the ' |f:...|' extension (dedup key, rule 3)."""
    core = smiles.split(" |", 1)[0].strip()
    return _ATOM_MAP.sub(r"[\1]", core)


def era(year):
    """Era bins from rule 5."""
    if 1976 <= year <= 1989:
        return "1976-1989"
    if 1990 <= year <= 1999:
        return "1990-1999"
    if 2000 <= year <= 2009:
        return "2000-2009"
    if 2010 <= year <= 2016:
        return "2010-2016"
    return None
