"""Blank-sky test: ten empty positions per star, matched on their surroundings."""

import csv
import gzip
import math
from collections import defaultdict

import numpy as np
import pandas as pd

from archive import INPUTS, RESULTS, curve_path, save
import search
from search import KEEP, alerts, triggers


def requests():
    """Neighbour entries around the 75 stars, and around their 750 blank positions."""
    star = search.requests("requests.csv")
    blank = search.requests("blank_requests.csv")
    # An empty position is judged by the same normal brightness as its star
    blank["base"] = blank.key.map(
        star[star.label == 0].drop_duplicates("key").set_index("key").base
    )
    star = star[star.key.isin(blank.key) & (star.label == 0) & (star.role == "near")]
    return star, blank


def measure(request, blocks):
    rows, groups, passed = [], [], []
    for keys in np.array_split(request.key.unique(), blocks):
        r = request[request.key.isin(keys)]
        hits, plates = triggers(r)
        for (key, label), q in r.groupby(["key", "label"]):
            here = hits[(hits.key == key) & (hits.label == label)]
            covered = ((plates.key == key) & (plates.label == label)).sum()
            row = dict(key=key, label=label, plates=covered, curves=len(q))
            passed.append(here)
            for mode in ("all", "unguarded"):
                used, found = alerts(here, mode)
                row[mode] = len(found)
                row[mode + "_one"] = used.plate.nunique()
                for number, g in enumerate(found):
                    groups.append(
                        dict(
                            key=key,
                            label=label,
                            mode=mode,
                            group=number,
                            start=g.time.iloc[0],
                            end=g.time.iloc[-1],
                            bright=g.magcal_local.min(),
                            plates=" ".join(g.plate),
                        )
                    )
            rows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(groups), pd.concat(passed)[KEEP]


def run():
    star, blank = requests()
    a, b = measure(star, 4), measure(blank, 15)
    design = pd.read_csv(INPUTS / "blank_design.csv")
    counts = design.merge(pd.concat([a[0], b[0]]), on=["key", "label"])
    assert len(counts) == len(design) and (counts.ncurves == counts.curves).all()
    save(counts, "blank_counts.csv")
    save(pd.concat([a[1], b[1]]), "blank_groups.csv")
    save(pd.concat([a[2], b[2]]), "blank_triggers.csv.gz")
    return counts


def summarize(d):
    """Star against blanks within each field.

    `chance` treats the eleven labels in a field as exchangeable: with `a` alerting
    positions the star is one of them with probability a/11. The interval resamples
    whole fields. Both describe a comparison made after the star results were known.
    """
    star = d[d.label == 0].set_index("key")
    blank = d[d.label > 0].copy()
    near = abs(blank.d1 - blank.key.map(star.d1)) <= 3
    bright = abs(blank.mag1 - blank.key.map(star.mag1)) <= 0.75
    same = blank.ncurves == blank.key.map(star.ncurves)
    blank["close"] = near & bright & same
    rng = np.random.default_rng(20261222)
    rows = []
    for stratum, a in star.groupby("stratum"):
        for subset, chosen in [
            ("all", blank.label > 0),
            ("best five", blank.label <= 5),
            ("closest", blank.close),
        ]:
            b = blank[chosen & (blank.stratum == stratum)]
            for metric in ("all", "unguarded", "all_one", "unguarded_one"):
                by = b.assign(alert=b[metric] > 0).groupby("key").alert
                k = by.size().reindex(a.index)
                positive = by.sum().reindex(a.index)
                hit = (a[metric] > 0).astype(int)
                difference = (hit - positive / k).to_numpy()
                tail = np.array([1.0])
                for p in (hit + positive) / (1 + k):
                    tail = np.convolve(tail, [1 - p, p])
                draws = rng.integers(0, len(a), size=(50000, len(a)))
                spread = difference[draws].mean(1)
                rows.append(
                    dict(
                        stratum=stratum,
                        subset=subset,
                        metric=metric,
                        stars=len(a),
                        stars_alerting=hit.sum(),
                        blanks=len(b),
                        blanks_alerting=int(positive.sum()),
                        fields_with_blank_alert=int((positive > 0).sum()),
                        difference=difference.mean(),
                        lower=np.quantile(spread, 0.025),
                        upper=np.quantile(spread, 0.975),
                        chance=tail[hit.sum() :].sum(),
                    )
                )
    table = pd.DataFrame(rows)
    save(table, "blank_summary.csv")
    print(table[table.metric == "all"].round(5).to_string(index=False))


def second_reading(counts):
    """Recount every guarded alert with the standard library only."""
    star, blank = requests()
    hits = defaultdict(list)
    for r in pd.concat([star, blank]).itertuples():
        with gzip.open(curve_path(r.ref_number), "rt") as lines:
            for m in csv.DictReader(lines):
                if not m["magcal_local"] or not m["date_jd"]:
                    continue
                v = {k: float(x or "nan") for k, x in m.items() if k != "series"}
                mag, jd = v["magcal_local"], v["date_jd"]
                if not (
                    mag <= 14.5
                    and r.base - mag >= 2.5
                    and r.entryMag - mag >= 1
                    and v["limiting_mag_local"] - mag >= 0.3
                    and 0 < v["magcal_local_error"] <= 0.5
                    and v["magcal_local_rms"] <= 0.6
                    and v["reject_flag"] == 0
                ):
                    continue
                t = (jd - 2451545) / 365250
                east = (v["ra_deg"] - r.ra) * math.cos(math.radians(r.dec)) * 3600
                north = (v["dec_deg"] - r.dec) * 3600
                gap = math.hypot(east - t * r.pmra, north - t * r.pmdec)
                if gap <= 10:
                    clean = not int(float(m["aflags"] or 0)) & (1 << 25)
                    plate = (m["series"], m["plate_number"])
                    hits[r.key, r.label].append((gap, jd, plate, clean))
    for c in counts.itertuples():
        first = {}
        for gap, jd, plate, clean in sorted(hits[c.key, c.label]):
            first.setdefault(plate, (jd, clean))
        alert = any(
            clean and any(0.6 <= abs(t - u) <= 25 for u, _ in first.values())
            for t, clean in first.values()
        )
        assert alert == (c.all > 0), (c.key, c.label)
    print(f"second reading agrees on all {len(counts)} positions")


if __name__ == "__main__":
    counts = run()
    summarize(counts)
    second_reading(pd.read_csv(RESULTS / "blank_counts.csv"))
