"""Write the paper's tables straight from the results, so the two cannot drift apart."""

import numpy as np
import pandas as pd

from archive import INPUTS, J2000, RESULTS, ROOT

OUT = ROOT / "paper" / "tables"
NAMES = {
    "V455And": "V455 And",
    "FLPsc": "FL Psc",
    "V627Peg": "V627 Peg",
    "v161038": "EQ Lyn",
    "v1500041": "TCP J0059",
    "v256251": "V624 Peg",
    "v132060": "GY Cet",
}
OWN = {"V455And": 9886907059, "FLPsc": 9755275378, "V627Peg": 9827619254}


def write(name, columns, head, rows):
    body = "\n".join(r if r.startswith("\\") else r + r" \\" for r in rows)
    text = (
        f"\\begin{{tabular}}{{{columns}}}\n\\toprule\n{head} \\\\\n\\midrule\n"
        f"{body}\n\\bottomrule\n\\end{{tabular}}\n"
    )
    (OUT / f"{name}.tex").write_text(text)


def number(x, digits=1):
    return "--" if pd.isna(x) else f"{x:.{digits}f}"


def plates():
    """One row per plate: date, magnitudes, the entry it is listed with, position errors."""
    p = pd.read_csv(RESULTS / "plate_positions.csv")
    p = p.merge(pd.read_csv(INPUTS / "plates.csv")[["plate", "jd", "pmra", "pmdec"]])
    m = pd.read_csv(RESULTS / "plate_measurements.csv")
    direct = pd.read_csv(INPUTS / "requests.csv").query("label == 0 and role == 'direct'")
    own = {**dict(zip(direct.key, direct.ref_number)), **OWN}
    rows = []
    for r in p[p.key.isin(NAMES)].itertuples():
        z = m[(m.plate == r.plate) & (m.dist <= 15) & m.magcal_local.notna()]
        a = z[z.cal == "atlas"].nsmallest(1, "dist")
        b = z[z.cal == "apass"].nsmallest(1, "dist")
        listed = "no measurement" if r.contrast >= 3 else "not seen"
        if len(a):
            ref = a.ref_number.iloc[0]
            listed = "no star" if np.isnan(ref) else "neighbour"
            listed = "itself" if ref == own.get(r.key) else listed
        years = (r.jd - J2000) / 365.25
        rows.append(
            dict(
                key=r.key,
                event=r.event,
                use=r.use,
                time=r.time,
                plate=r.plate,
                atlas=a.magcal_local.iloc[0] if len(a) else np.nan,
                apass=b.magcal_local.iloc[0] if len(b) else np.nan,
                listed_with=listed,
                contrast=r.contrast,
                references=r.references,
                off=r.off,
                off_other=r.off_other,
                off_2000=np.hypot(r.E + years * r.pmra / 1000, r.N + years * r.pmdec / 1000),
                scatter90=r.scatter90,
            )
        )
    d = pd.DataFrame(rows).sort_values(["key", "time"])
    d.to_csv(RESULTS / "named_plates.csv", index=False, float_format="%.3f")
    return d


def day(t):
    t = pd.Timestamp(t)
    return f"{t.year} {t:%b} {t.day}"


def row(r, first=""):
    seen = r.contrast >= 3 and r.references >= 2 and r.use != "before" and r.off < 25
    values = [number(x) for x in (r.off, r.off_other, r.scatter90)] if seen else ["--"] * 3
    n = "--" if pd.isna(r.references) else f"{r.references:.0f}"
    cells = [first, day(r.time), r.plate.upper(), number(r.atlas), number(r.apass)]
    return " & ".join([*cells, r.listed_with, n, *values])


def nameless(line):
    """Drop the empty first column from a table about one star."""
    return line.split("&", 1)[1].strip() if "&" in line else line


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    d = plates()
    head = (
        r"& Date (UT) & Plate & \multicolumn{2}{c}{Magnitude} & Listed with & Ref. & "
        r"\multicolumn{3}{c}{Distance (\asec)} \\ "
        r"& & & \small ATLAS & \small APASS & & \small stars & \small star & \small rival & "
        r"\small scatter"
    )
    v = d[(d.key == "V455And") & (d.plate != "mc17956")]
    lines = []
    for year, g in v.groupby("event"):
        lines += [r"\addlinespace"] * bool(lines) + [row(r) for r in g.itertuples()]
    top, second = head.split(r"\\", 1)
    single = nameless(top) + r" \\ " + nameless(second)
    write("v455", "lllllrrrr", single, [nameless(x) for x in lines])

    def block(keys, order):
        lines = []
        chosen = d[d.key.isin(keys) & (d.use == "event")].sort_values(order)
        for (key, year), g in chosen.groupby(["key", "event"], sort=False):
            lines += [r"\addlinespace"] * bool(lines)
            for i, r in enumerate(g.itertuples()):
                lines.append(row(r, NAMES[key] if i == 0 else ""))
        return lines

    write("others", "llllllrrrr", head, block(["FLPsc", "V627Peg"], ["key", "time"]))
    write(
        "five", "llllllrrrr", head, block(["v161038", "v1500041", "v256251", "v132060"], "time")
    )

    c = pd.read_csv(RESULTS / "search_counts.csv")
    lines = []
    for mode, label in [
        ("own", "The star's own entry only"),
        ("all", "Neighbours' entries too"),
        ("unguarded", "Neighbours too, looser rules"),
    ]:
        cells = [label]
        for kind in ("wz", "ordinary"):
            for comparison in (False, True):
                g = c[(c["mode"] == mode) & (c.kind == kind) & ((c.label > 0) == comparison)]
                cells.append(f"{(g.groups > 0).sum()} ({g.groups.sum()})")
        lines.append(" & ".join(cells))
    write(
        "search",
        "lrrrr",
        r"What was read & 101 WZ Sge & 202 comparison & 35 ordinary & 70 comparison",
        lines,
    )

    b = pd.read_csv(RESULTS / "blank_summary.csv").set_index(["stratum", "subset", "metric"])
    lines = []
    for stratum, title in [
        ("blank", "Stars with no entry of their own"),
        ("entry", "Stars with an entry, but only neighbours read"),
    ]:
        lines += [r"\addlinespace"] * bool(lines)
        lines.append(rf"\multicolumn{{5}}{{l}}{{\textit{{{title}}}}} \\")
        for subset, metric, label in [
            ("all", "all", "All ten blanks per star"),
            ("best five", "all", "Best five blanks per star"),
            ("closest", "all", "Closest matches only"),
            ("all", "unguarded", "Looser rules"),
        ]:
            r = b.loc[(stratum, subset, metric)]
            chance = f"{r.chance:.4f}" if r.chance >= 1e-3 else f"{r.chance:.6f}"
            lines.append(
                f"{label} & {r.stars_alerting:.0f} of {r.stars:.0f} & "
                f"{r.blanks_alerting:.0f} of {r.blanks:.0f} & "
                f"${100 * r.lower:+.1f}$ to ${100 * r.upper:+.1f}$ & {chance}"
            )
    write("blanks", "lrrcr", r"& Stars & Blanks & Difference (points) & Chance", lines)

    k = pd.read_csv(RESULTS / "known_outbursts.csv")
    k["passing_plates"] = k.passing_plates.fillna("")
    lines = []
    for r in k.itertuples():
        n = len(r.passing_plates.split())
        name = r.Name.replace("SDSS J102905.24+485515.2", "SDSS J102905")
        found = "yes" if r.alert else "no"
        lines.append(f"{name} & {r.reported} & {r.plates} & {n} & {found}")
    write("known", "llrrl", "Star & Reported date & Plates then & Passing & Alert", lines)

    r = pd.read_csv(RESULTS / "rates.csv").query("eruptions == 5")
    lines = [
        f"{m[0].upper() + m[1:-2]} days & {e:.0f} & {100 * a:.0f}\\% & {100 * b_:.0f}\\% & "
        + (f"{100 * c_:.0f}\\%" if c_ <= 1 else "impossible")
        for m, e, a, b_, c_ in r[
            [
                "model",
                "star_years",
                "recovery_if_11.5yr",
                "recovery_if_20yr",
                "recovery_if_30yr",
            ]
        ].itertuples(index=False)
    ]
    write(
        "rates",
        "lrrrr",
        r"Eruption shape assumed & Star-years covered & 11.5 yr & 20 yr & 30 yr",
        lines,
    )
