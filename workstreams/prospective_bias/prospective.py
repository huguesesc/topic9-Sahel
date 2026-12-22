"""Pseudo-prospective scoring from the 2015 origin. Frequencies and unit payouts are stylised."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UP = HERE.parent / "bias_ensemble"
sys.path.insert(0, str(UP))
from methods import clean, historic_prob, quant, ranks, transfer, mapped_path, metrics, window_details

METHODS = ("native", "qdm_retro", "prior30", "prior_expanding")
PRIMARY = {"BFA": 4, "TCD": 4, "NER": 3}


def prospective(x, years, obs, rule):
    """At t>=2015, past-only rank CDF and fixed historical transfer. Accepts truncated paths."""
    x, obs, years = clean(x), clean(obs), np.asarray(years)
    if (len(x) != len(years) or years[0] != 1950 or years[-1] < 2014
            or not np.array_equal(years, np.arange(1950, years[-1]+1)) or len(obs) != 34):
        raise ValueError("require complete year path from 1950 including the 1981–2014 base")
    if rule not in ("prior30", "prior_expanding"):
        raise ValueError(rule)
    base = (years >= 1981) & (years <= 2014)
    h = x[base]
    y = np.empty_like(x)
    pre = years < 1981
    y[pre] = transfer(x[pre], h, obs, historic_prob(x[pre], h))
    y[base] = transfer(h, h, obs, ranks(h))
    for i in range(2015 - 1950, len(x)):
        start = i-30 if rule == "prior30" else 1981-1950
        p = historic_prob(x[i:i+1], x[start:i])
        y[i] = transfer(x[i:i+1], h, obs, p)[0]
    return clean(y)
