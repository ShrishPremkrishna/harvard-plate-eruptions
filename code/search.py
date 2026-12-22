"""The frozen search: rules, survey of 136 stars and 272 comparison stars, tables."""

import numpy as np
import pandas as pd

from archive import DATA, INPUTS, curve, offsets, save, when

DEFECT = 1 << 25  # DASCH's "suspected defect" bit
MODES = ("own", "all", "unguarded")
KEEP = (
    "key label source role plate time date_jd limiting_mag_local magcal_local "
    "magcal_local_error magcal_local_rms E N dist entryMag excess good"
).split()

stars = pd.read_csv(INPUTS / "targets.csv")
if (DATA / "vsx.csv").exists():
    stars = stars.merge(pd.read_csv(DATA / "vsx.csv"), on="OID", validate="one_to_one")
stars["key"] = "v" + stars.OID.astype(str)


def requests(name):
    """A list of archive entries, completed with the VSX values downloaded for each star.

    The normal brightness of a position is that of its own entry. A star without one takes
    VSX's faint limit, and VSX's position. Every position takes the star's listed peak.
    """
    d = pd.read_csv(INPUTS / name)
    v = stars.set_index("key")
    own = d[d.role == "direct"].set_index(["key", "label"]).entryMag
    d["base"] = pd.MultiIndex.from_frame(d[["key", "label"]]).map(own)
    d["base"] = d.base.fillna(d.key.map(v["min"]))
    d["peak"] = d.key.map(v["max"])
    d["ra"] = d.ra.fillna(d.key.map(v.ra))
    d["dec"] = d.dec.fillna(d.key.map(v.dec))
    return d


def triggers(request):
    """Every measurement that passes the brightness, position and quality cuts.

    `request` lists the archive entries to read for each search position. Also returns
    the plates that covered each position, for the opportunity calculations.
    """
    hits, plates = [], []
    for r in request.itertuples():
        d = curve(r.ref_number)
        d = d.assign(key=r.key, label=r.label, source=r.ref_number, role=r.role)
        plates.append(d[["key", "label", "plate", "date_jd", "limiting_mag_local"]])
        w = d[d.magcal_local.notna()].copy()
        w["E"], w["N"] = offsets(w.ra_deg, w.dec_deg, w.date_jd, r)
        w["dist"] = np.hypot(w.E, w.N)
        w["entryMag"] = r.entryMag
        w["excess"] = r.entryMag - w.magcal_local
        w["good"] = (w.aflags.fillna(0).astype("int64") & DEFECT) == 0
        hits.append(
            w[
                (r.role != "proxy")
                & (w.dist <= 10)
                & (w.magcal_local <= 14.5)
                & (r.base - w.magcal_local >= 2.5)
                & (w.limiting_mag_local - w.magcal_local >= 0.3)
                & (w.magcal_local_rms <= 0.6)
                & (w.magcal_local_error > 0)
                & (w.magcal_local_error <= 0.5)
                & (w.reject_flag == 0)
            ]
        )
    hits = pd.concat(hits, ignore_index=True)
    hits["time"] = when(hits.date_jd)
    hits = hits.sort_values(["key", "label", "date_jd", "dist"])
    plates = pd.concat(plates, ignore_index=True)
    plates = plates.drop_duplicates(["key", "label", "plate"]).sort_values("date_jd")
    return hits, plates


def linked(d):
    """Connected groups of plates whose dates lie 0.6 to 25 days apart."""
    d = d.sort_values(["dist", "date_jd"]).drop_duplicates("plate")
    d = d.sort_values("date_jd").reset_index(drop=True)
    jd, group = d.date_jd.to_numpy(), np.arange(len(d))
    for i in range(len(d)):
        for j in range(i + 1, len(d)):
            if jd[j] - jd[i] > 25:
                break
            if jd[j] - jd[i] >= 0.6:
                group[group == group[j]] = group[i]
    return [g for _, g in d.groupby(group) if len(g) >= 2]


def alerts(hits, mode):
    """Alerting groups at one position.

    own        only the star's own archive entry, with the guard
    all        the star's entry and its neighbours', with the guard
    unguarded  neighbours too, without the guard against steady neighbours and without
               the rule that one plate be free of the "suspected defect" warning
    """
    if mode == "unguarded":
        return hits, linked(hits)
    hits = hits[hits.excess >= 1]
    if mode == "own":
        hits = hits[hits.role == "direct"]
    return hits, [g for g in linked(hits) if g.good.any()]


def survey():
    request = requests("requests.csv")
    counts, groups, members, passed, coverage = [], [], [], [], []
    for keys in np.array_split(stars.key.to_numpy(), 20):
        r = request[request.key.isin(keys)]
        hits, plates = triggers(r)
        coverage.append(plates[plates.label == 0])
        for (key, label), entry in r.groupby(["key", "label"]):
            position = dict(key=key, label=label)
            here = hits[(hits.key == key) & (hits.label == label)]
            covered = ((plates.key == key) & (plates.label == label)).sum()
            passed.append(here)
            for mode in MODES:
                used, found = alerts(here, mode)
                counts.append(
                    dict(
                        **position,
                        mode=mode,
                        has_entry=(entry.role == "direct").any(),
                        searchable=(entry.role != "proxy").any(),
                        plates=covered,
                        triggers=used.plate.nunique(),
                        groups=len(found),
                    )
                )
                for number, g in enumerate(found):
                    groups.append(
                        dict(
                            **position,
                            mode=mode,
                            group=number,
                            start=g.time.iloc[0],
                            end=g.time.iloc[-1],
                            n=len(g),
                            own_entry=(g.role == "direct").sum(),
                            bright=g.magcal_local.min(),
                            faint=g.magcal_local.max(),
                            plates=" ".join(g.plate),
                        )
                    )
                    members.append(g.assign(mode=mode, group=number))
    names = stars[["key", "Name", "group"]].rename(columns={"group": "kind"})
    counts = pd.DataFrame(counts).merge(names, on="key", validate="many_to_one")
    save(counts, "search_counts.csv")
    save(pd.DataFrame(groups).merge(names, on="key"), "search_groups.csv")
    save(pd.concat(members)[KEEP + ["mode", "group"]], "search_members.csv.gz")
    save(pd.concat(passed)[KEEP], "search_triggers.csv.gz")
    save(pd.concat(coverage), "search_coverage.csv.gz")
    counts["comparison"] = counts.label > 0
    table = (
        counts.assign(positions=1, alerting=counts.groups > 0)
        .groupby(["kind", "comparison", "mode"])[
            ["positions", "has_entry", "searchable", "alerting", "groups"]
        ]
        .sum()
    )
    print(table.to_string())


if __name__ == "__main__":
    survey()
