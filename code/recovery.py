"""How many documented bright spells of ordinary dwarf novae does the search find?"""

import numpy as np
import pandas as pd

from archive import DATA, RESULTS, save
from search import MODES, stars


def spells():
    """Bright spells in AAVSO visual estimates: two or more nights, gaps up to 4 days."""
    nights = []
    for t in stars[stars.group == "ordinary"].itertuples():
        z = pd.read_csv(DATA / "visual" / f"{t.key}.csv.gz", low_memory=False)
        z["mag"] = pd.to_numeric(z.mag, errors="coerce")
        z = z[
            (z.val == "V")
            & (z.obsType == "Visual")
            & (z.fainterThan == 0)
            & z.JD.between(2409000, 2448000)
            & (z.mag <= min(13, t.min - 2.5))
        ]
        day = np.floor(z.JD + 0.5).astype(int).rename("day")
        d = z.groupby(day).agg(jd=("JD", "median"), mag=("mag", "median")).reset_index()
        d["spell"] = (d.day.diff() > 4).cumsum()
        d = d[d.groupby("spell").jd.transform("size") >= 2]
        nights.append(d.assign(key=t.key))
    return pd.concat(nights)


def has_pair(t, group=None):
    lag = t[:, None] - t
    pair = (lag >= 0.6) & (lag <= 25)
    if group is not None:
        pair &= group[:, None] == group
    return bool(pair.any())


def inside(t, nights):
    """Plates within 0.75 day of a bright night, and which night is the closest."""
    if not len(t):
        return np.zeros(0, bool), np.zeros(0, int)
    closest = np.abs(t[:, None] - nights).argmin(1)
    return np.abs(t - nights[closest]) <= 0.75, closest


def evaluate(nights):
    coverage = pd.read_csv(RESULTS / "search_coverage.csv.gz")
    members = pd.read_csv(RESULTS / "search_members.csv.gz")
    members = members[members.label == 0]
    rows = []
    for key, d in nights.groupby("key"):
        w = coverage[coverage.key == key].sort_values("date_jd")
        t, limit = w.date_jd.to_numpy(), w.limiting_mag_local.to_numpy()
        found = {}
        for mode in MODES:
            m = members[(members.key == key) & (members["mode"] == mode)]
            m = m.sort_values("date_jd")
            found[mode] = m.date_jd.to_numpy(), m.group.to_numpy()
        for spell, s in d.groupby("spell"):
            for shift in (0, -1, 1, -2, 2):
                jd = s.jd.to_numpy() + 365.25 * shift
                lo, hi = np.searchsorted(t, [jd[0] - 0.75, jd[-1] + 0.75])
                ok, night = inside(t[lo : hi + 1], jd)
                deep = limit[lo : hi + 1] >= s.mag.to_numpy()[night] + 0.3
                row = dict(
                    key=key,
                    spell=spell,
                    shift_years=shift,
                    timed=has_pair(t[lo : hi + 1][ok]),
                    opportunity=has_pair(t[lo : hi + 1][ok & deep]),
                )
                for mode, (u, group) in found.items():
                    ok, _ = inside(u, jd)
                    row[mode] = has_pair(u[ok], group[ok])
                rows.append(row)
    return pd.DataFrame(rows).merge(stars[["key", "Name"]], on="key")


if __name__ == "__main__":
    d = evaluate(spells())
    save(d, "recovery.csv.gz")
    z = d[d.shift_years == 0]
    u = z[z.opportunity]
    by = u.groupby("Name").agg(
        opportunities=("key", "size"), own=("own", "sum"), all=("all", "sum")
    )
    save(by.reset_index(), "recovery_by_star.csv")
    rng = np.random.default_rng(33235)
    a = by.to_numpy()
    draw = a[rng.integers(0, len(a), (50000, len(a)))].sum(1)
    shifted = d[(d.shift_years != 0) & d.opportunity]
    summary = dict(
        spells=len(z),
        stars=z.key.nunique(),
        found=z["all"].sum(),
        timed=z.timed.sum(),
        opportunities=len(u),
        opportunities_found=u["all"].sum(),
        opportunities_found_own=u["own"].sum(),
        opportunity_stars=len(by),
        without_ss_cyg=len(u[u.Name != "SS Cyg"]),
        without_ss_cyg_found=u[u.Name != "SS Cyg"]["all"].sum(),
        mean_of_stars=(by["all"] / by.opportunities).mean(),
        star_bootstrap_low=np.quantile(draw[:, 2] / draw[:, 0], 0.025),
        star_bootstrap_high=np.quantile(draw[:, 2] / draw[:, 0], 0.975),
        shifted_opportunities=len(shifted),
        shifted_found=shifted["all"].sum(),
    )
    table = pd.Series(summary, name="value").rename_axis("quantity").reset_index()
    save(table, "recovery_summary.csv")
    print(table.to_string(index=False))
