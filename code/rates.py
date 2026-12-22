"""What the plates could have caught, and why that does not fix an eruption rate."""

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.stats import chi2

from archive import RESULTS, save
from search import requests, stars

START = Time("1890-01-01").jd
DAYS = int(Time("1990-01-01").jd - START)


def reach(t, limit, peak, ceiling, length):
    """Peak dates (one per day, 1890 to 1989) that leave two usable plates.

    The model eruption fades by 1.55 mag in 5 days and 3.2 mag in 17, as V455 And did
    in 2007, or the same shape stretched to `length` days.
    """
    t = t - START
    depth = np.minimum(limit - 0.3, ceiling) - peak
    visible = np.interp(depth, [0, 1.55, 3.2], [0, 5 * length / 17, length])
    visible = np.where(depth >= 0, visible, -1)
    start = np.ceil(t - visible).astype(int).clip(0, DAYS)
    end = np.floor(t).astype(int).clip(-1, DAYS - 1)
    first, last = np.full(DAYS, np.inf), np.full(DAYS, -np.inf)
    for k in range(length + 1):
        day = start + k
        ok = day <= end
        np.minimum.at(first, day[ok], t[ok])
        np.maximum.at(last, day[ok], t[ok])
    return int((last - first >= 0.6).sum())


if __name__ == "__main__":
    coverage = dict(list(pd.read_csv(RESULTS / "search_coverage.csv.gz").groupby("key")))
    request = requests("requests.csv").query("label == 0")
    first = request.drop_duplicates("key").set_index("key")
    counts = pd.read_csv(RESULTS / "search_counts.csv")
    counts = counts[(counts["mode"] == "all") & (counts.label == 0)].set_index("key")
    rows = []
    for s in stars[stars.group == "wz"].itertuples():
        r, w = first.loc[s.key], coverage[s.key]
        for model, fainter, length in [
            ("one magnitude fainter, 17 d", 1, 17),
            ("listed peak, 17 d", 0, 17),
            ("listed peak, 25 d", 0, 25),
        ]:
            days = reach(
                w.date_jd.to_numpy(),
                w.limiting_mag_local.to_numpy(),
                r.peak + fainter,
                min(14.5, r.base - 2.5),
                length,
            )
            rows.append(
                dict(
                    key=s.key,
                    Name=s.Name,
                    plain_type=not any(x in s.Type for x in ("IBWD", ":")),
                    model=model,
                    fraction=days / DAYS,
                    star_years=days / 365.25 * counts.searchable[s.key],
                    groups=counts.groups[s.key],
                )
            )
    d = pd.DataFrame(rows)
    save(d, "coverage_by_star.csv")
    base = d[d.model == "listed peak, 17 d"].fraction
    print(f"two usable dates: median {base.median():.2%}, mean {base.mean():.2%}")
    out = []
    for model, g in d[d.plain_type].groupby("model", sort=False):
        exposure = g.star_years.sum()
        for n in (4, 5, 6):
            low, high = chi2.ppf([0.025, 0.975], [2 * n, 2 * n + 2]) / 2 / exposure
            out.append(
                dict(
                    model=model,
                    stars=len(g),
                    groups=g.groups.sum(),
                    star_years=exposure,
                    eruptions=n,
                    rate_times_recovery=n / exposure,
                    low=low,
                    high=high,
                    **{f"recovery_if_{T}yr": T * n / exposure for T in (11.5, 20, 30)},
                )
            )
    out = pd.DataFrame(out)
    save(out, "rates.csv")
    print(out[out.eruptions == 5].round(4).to_string(index=False))
