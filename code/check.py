"""Stop with an error if a rebuilt result differs from what the paper says."""

import pandas as pd

from archive import INPUTS, RESULTS


def same(what, found, printed):
    ok = found == printed
    print("ok   " if ok else "WRONG", what, found, "" if ok else f"(paper: {printed})")
    return ok


def read(name, **kwargs):
    return pd.read_csv(RESULTS / name, **kwargs)


if __name__ == "__main__":
    good = []
    c = read("search_counts.csv")
    c["alert"] = c.groups > 0
    wz, star = c.kind == "wz", c.label == 0
    for mode, stars, groups, blanks in [("own", 3, 4, 0), ("all", 10, 13, 1)]:
        m = c["mode"] == mode
        good += [
            same(f"WZ Sge stars alerting, {mode}", c[m & wz & star].alert.sum(), stars),
            same(f"alerts from them, {mode}", c[m & wz & star].groups.sum(), groups),
            same(f"their comparison stars, {mode}", c[m & wz & ~star].alert.sum(), blanks),
        ]
    m = c["mode"] == "all"
    good.append(same("all 272 comparison stars", c[m & ~star].alert.sum(), 2))
    good.append(same("stars with their own entry", c[m & wz & star].has_entry.sum(), 31))
    good.append(same("searchable stars", c[m & wz & star].searchable.sum(), 81))

    b = read("blank_summary.csv").set_index(["stratum", "subset", "metric"])
    for stratum, stars, blanks in [("blank", 3, 1), ("entry", 5, 0)]:
        r = b.loc[(stratum, "all", "all")]
        good.append(
            same(
                f"{stratum}: stars, blanks",
                (int(r.stars_alerting), int(r.blanks_alerting)),
                (stars, blanks),
            )
        )
    good.append(same("chance", round(b.loc[("blank", "all", "all")].chance, 4), 0.0028))

    r = read("recovery_summary.csv", index_col="quantity").value
    for key, value in dict(
        spells=3968, found=286, opportunities=390, opportunities_found=283,
        opportunities_found_own=274, without_ss_cyg=175, without_ss_cyg_found=121,
    ).items():  # fmt: skip
        good.append(same(key.replace("_", " "), int(r[key]), value))
    k = read("known_outbursts.csv")
    good.append(same("known outbursts found", (int(k.alert.sum()), len(k)), (1, 7)))
    e = read("rates.csv").set_index("model").star_years["listed peak, 17 d"].iloc[0]
    good.append(same("star-years", round(e), 331))

    p = read("named_plates.csv").set_index("plate")
    nearby = p.loc[["ai02519", "ac05021", "ac05034", "ac05056"], "listed_with"]
    good.append(same("1904 plates listed with the neighbour", (nearby == "neighbour").sum(), 4))
    on = p.loc[["ac25298", "ax00138", "ac25305", "ax00149"]]
    good.append(same("1923 plates listed with V455 And", (on.listed_with == "itself").sum(), 4))
    good.append(same("1923 images nearer V455 And", bool((on.off < on.off_other).all()), True))
    good.append(same("plates measured", len(pd.read_csv(INPUTS / "plates.csv")), 188))
    if not all(good):
        raise SystemExit("Some results differ from the paper.")
    print("All results match the paper.")
