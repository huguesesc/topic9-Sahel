"""Preliminary stylised trigger sensitivity; all series are annual JAS and same units."""
import numpy as np
from scipy.stats import rankdata

METHODS = ("native", "mean_scale", "qdm")
WINDOWS = ((2015, 2040), (2041, 2070))
CELLS = (("TCD", 4), ("BFA", 4), ("NER", 3), ("TCD", 5), ("BFA", 10))


def clean(x):
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all():
        raise ValueError("a finite, nonempty annual series is required")
    return x


def quant(x, p):
    """Inverse CDF with Weibull positions (order statistics at k/(n+1))."""
    s = np.sort(clean(x))
    return np.interp(np.asarray(p) * (s.size + 1), np.arange(1, s.size + 1), s)


def ranks(x):
    return rankdata(clean(x), method="average") / (len(x) + 1)


def transfer(x, model_reference, observed_reference, probabilities):
    den = quant(model_reference, probabilities)
    if np.any(den <= 0):
        raise ValueError("nonpositive historical model quantile")
    return clean(x) * (quant(observed_reference, probabilities) / den)


def historic_prob(x, ref):
    ref = clean(ref)
    knots, ix, counts = np.unique(np.sort(ref), return_index=True, return_counts=True)
    positions = (ix + (counts + 1)/2) / (len(ref) + 1)
    return np.interp(x, knots, positions)  # constant endpoint multiplicative adjustment


def map_block(x, h, obs, method):
    x, h, obs = clean(x), clean(h), clean(obs)
    if method == "native":
        return x.copy()
    if method == "mean_scale":
        if h.mean() <= 0:
            raise ValueError("nonpositive historical mean")
        return x * (obs.mean()/h.mean())
    if method == "qdm":
        return transfer(x, h, obs, ranks(x))
    raise ValueError(method)


def mapped_path(x, years, obs, method):
    x, obs, years = clean(x), clean(obs), np.asarray(years)
    if not np.array_equal(years, np.arange(1950, 2071)) or len(x) != len(years) or len(obs) != 34:
        raise ValueError("expected complete model years 1950–2070 and CHIRPS 1981–2014")
    hist = (1981 <= years) & (years <= 2014)
    h = x[hist]
    if method != "qdm":
        return map_block(x, h, obs, method)
    result = np.full(len(x), np.nan)
    pre = years < 1981
    result[pre] = transfer(x[pre], h, obs, historic_prob(x[pre], h))
    result[hist] = map_block(h, h, obs, method)
    for a, b in WINDOWS:
        fw = (a <= years) & (years <= b)
        result[fw] = map_block(x[fw], h, obs, method)
    return clean(result)


def window_details(x, years, start, end, R, trigger):
    """(events, calibration fractions) using only observations prior to each year."""
    events, rates = [], []
    for t in range(start, end+1):
        i = t - years[0]
        j = (i-30) if trigger == "percentile" else (1983-years[0])
        if trigger not in ("percentile", "expanding") or j < 0 or i-j < 30:
            raise ValueError("invalid trailing window")
        ref = x[j:i]
        threshold = quant(ref, 1/R)
        events.append(bool(x[i] < threshold))
        rates.append(np.mean(ref < threshold))
    return np.array(events), np.array(rates)


def metrics(x, years, R, a, b):
    h = x[(years>=1981) & (years<=2014)]
    future = x[(years>=a) & (years<=b)]
    thr = quant(h, 1/R)
    k0 = int(sum(h < thr))
    past_roll, _ = window_details(x, years, 1981, 2014, R, "percentile")
    roll, _ = window_details(x, years, a, b, R, "percentile")
    exp, pr = window_details(x, years, a, b, R, "expanding")
    combos = [
        ("absolute", int(sum(future < thr)), k0, len(h), k0/len(h)),
        ("percentile", int(sum(roll)), int(sum(past_roll)), len(past_roll), np.mean(past_roll)),
        ("expanding", int(sum(exp)), None, None, np.mean(pr)),
    ]
    for trig, kf, kb, nb, p0 in combos:
        f = kf / len(future)
        delta = f - p0
        yield dict(trigger=trig, kf=kf, nf=len(future), k0=kb, n0=nb, p0=p0, f=f,
                   EPR=f/p0 if p0 else np.nan, delta=delta,
                   sign="undefined" if not p0 else ("neutral" if abs(delta)<1e-12 else ("+" if delta>0 else "-")))
