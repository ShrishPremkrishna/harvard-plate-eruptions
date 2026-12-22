"""Draw the figures from the saved results and the downloaded plate cutouts."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from matplotlib.lines import Line2D

from archive import INPUTS, J2000, RESULTS, ROOT, curve, cutout_path, offsets
from plates import PIXEL

INK, SOFT, RULE = "#191919", "#666666", "#dcdcdc"
BLUE, ORANGE = "#2a78d6", "#c4511a"
OUT = ROOT / "paper" / "figures"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "text.color": INK,
        "axes.edgecolor": SOFT,
        "axes.labelcolor": SOFT,
        "axes.linewidth": 0.6,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": SOFT,
        "ytick.color": SOFT,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "pdf.fonttype": 42,
    }
)
positions = pd.read_csv(RESULTS / "plate_positions.csv").set_index("plate")
jobs = pd.read_csv(INPUTS / "plates.csv").set_index("plate")


def crop(ax, plate, half):
    """Show a square of the plate, `half` pixels each way, centred on the target.

    Returns the cutout's WCS, the centre and whether the local correction was applied.
    """
    p, j = positions.loc[plate], jobs.loc[plate]
    image, header = fits.getdata(cutout_path(j.key, plate, j.solution, "C"), header=True)
    image = image.astype(float)
    corrected = p.references >= 3
    x = p.x - (p.shift_e / PIXEL if corrected else 0)
    y = p.y + (p.shift_n / PIXEL if corrected else 0)
    c, r = round(x), round(y)
    patch = image[r - half : r + half + 1, c - half : c + half + 1]
    sky = np.nanmedian(image)
    noise = 1.4826 * np.nanmedian(abs(image - sky))
    top = max(np.nanpercentile(image, 99.85), np.nanpercentile(patch, 99.8), sky + 6 * noise)
    ax.imshow(
        patch,
        origin="lower",
        cmap="gray_r",
        extent=[-half - 0.5, half + 0.5, -half - 0.5, half + 0.5],
        vmin=sky - 2 * noise,
        vmax=top,
        interpolation="bilinear",
    )
    ax.set(xticks=[], yticks=[], xlim=(-half, half), ylim=(-half, half))
    for side in ax.spines.values():
        side.set_visible(False)
    return header, (x, y), corrected


def lead():
    """V455 And: the plates, and which star each measurement is listed with."""
    fig = plt.figure(figsize=(7.1, 5.0))
    top = fig.add_gridspec(1, 4, left=0.01, right=0.99, top=0.945, bottom=0.60, wspace=0.05)
    low = fig.add_gridspec(1, 2, left=0.075, right=0.985, top=0.475, bottom=0.085, wspace=0.16)
    neighbour = dict(ra=353.517454, dec=39.356720, pmra=1.5, pmdec=-73.1)
    for i, (plate, title) in enumerate(
        [
            ("mc17956", "1921 Sep 28, quiet\n(sharper camera)"),
            ("ac25296", "1923 Jul 1\nstill quiet"),
            ("ac25298", "1923 Jul 5\nin eruption"),
            ("ac05021", "1904 Jun 27\nin eruption"),
        ]
    ):
        ax, half = fig.add_subplot(top[i]), 70
        header, _, _ = crop(ax, plate, half)
        j = jobs.loc[plate]
        years = (j.jd - J2000) / 365.25
        now = []
        for s in (j, pd.Series(neighbour)):
            ra = s.ra + s.pmra * years / 3.6e6 / np.cos(np.deg2rad(s.dec))
            now.append(WCS(header).world_to_pixel_values(ra, s.dec + s.pmdec * years / 3.6e6))
        ax.plot(0, 0, "o", ms=17, mfc="none", mec=BLUE, mew=1.5)
        dx, dy = now[1][0] - now[0][0], now[1][1] - now[0][1]
        ax.plot(dx, dy, "s", ms=14, mfc="none", mec=ORANGE, mew=1.5)
        ax.set_title(title, fontsize=8.5, pad=4, linespacing=1.3)
        if i == 0:
            ax.text(-9, 14, "V455 And", ha="center", va="bottom", fontsize=8)
            ax.text(dx, dy - 13, "neighbour", ha="center", va="top", fontsize=8)
            bar = 60 / PIXEL
            ax.plot([-62, -62 + bar], [-62, -62], color=INK, lw=1.8, solid_capstyle="butt")
            ax.text(-62 + bar / 2, -58, "1 arcmin", ha="center", va="bottom", fontsize=7)
    entries = pd.read_csv(INPUTS / "v455_entries.csv").ref_number
    star = jobs.loc["ac05021"]
    own, near = (curve(r) for r in entries)
    for d in (own, near):
        d["dist"] = np.hypot(*offsets(d.ra_deg, d.dec_deg, d.date_jd, star))
    for i, (start, days, first, title) in enumerate(
        [
            ("1904-06-10", 50, "1904-06-27", "June and July 1904: likely"),
            ("1923-06-22", 56, "1923-07-05", "July 1923: secure"),
        ]
    ):
        ax = fig.add_subplot(low[i])
        t0 = Time(start).jd
        window = lambda d: d[d.date_jd.between(t0, t0 + days) & (d.solution_number >= 0)]
        shown = []
        for d, colour in ((window(own), BLUE), (window(near), ORANGE)):
            seen = d[(d.dist <= 15) & (d.magcal_local_rms <= 0.6)]
            shown.append(seen)
            ax.plot(
                seen.date_jd - t0,
                seen.magcal_local,
                "o",
                ms=8,
                color=colour,
                mec="white",
                zorder=4,
            )
        seen = pd.concat(shown)
        for s in seen.sort_values("date_jd").drop_duplicates("plate").itertuples():
            if s.magcal_local < 13:
                left = s.plate in ("ac05021",)
                ax.annotate(
                    f"{s.magcal_local:.1f}",
                    (s.date_jd - t0, s.magcal_local),
                    xytext=(-7 if left else 7, 2),
                    textcoords="offset points",
                    ha="right" if left else "left",
                    fontsize=7.5,
                )
        limit = window(own)
        limit = limit[~limit.plate.isin(seen.plate) & (limit.limiting_mag_local > 11)]
        ax.plot(
            limit.date_jd - t0, limit.limiting_mag_local, "v", ms=5, mfc="none", mec="#8a8a8a"
        )
        t = Time(first).jd + 0.3 - t0
        ax.plot([t, t + 5, t + 17], [8.7, 10.25, 11.9], color="#b5b5b5", lw=1.4, zorder=1)
        ax.set(xlim=(0, days), ylim=(13.4, 7.1))
        ticks = [x for x in pd.date_range(start, periods=days) if x.day in (1, 15)]
        ax.set_xticks([(x - pd.Timestamp(start)).days for x in ticks])
        ax.set_xticklabels([f"{x:%b} {x.day}" for x in ticks])
        ax.grid(axis="y", color=RULE, lw=0.6)
        ax.set_axisbelow(True)
        ax.set_title(title, loc="left", fontsize=8.8, fontweight="bold", pad=17)
        if i == 0:
            ax.set_ylabel("Photographic magnitude")
    handles = [
        Line2D([], [], ls="", marker="o", ms=7, color=BLUE, label="listed with V455 And"),
        Line2D(
            [], [], ls="", marker="o", ms=7, color=ORANGE, label="listed with the neighbour"
        ),
        Line2D([], [], ls="", marker="v", ms=5, mfc="none", mec="#8a8a8a", label="upper limit"),
        Line2D([], [], color="#b5b5b5", lw=1.4, label="2007 eruption, outline"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.525),
        ncol=4,
        frameon=False,
        fontsize=7.8,
        handletextpad=0.4,
        columnspacing=1.6,
        labelcolor=SOFT,
    )
    fig.savefig(OUT / "v455.pdf", metadata={"CreationDate": None}, dpi=250)
    fig.savefig(OUT / "v455.png", dpi=170)  # for the README
    plt.close(fig)


def strip(rows, name):
    """Rows of five plates in date order, 6.6 arcmin across."""
    fig, axes = plt.subplots(len(rows), 5, figsize=(7.1, 1.4 * len(rows)))
    fig.subplots_adjust(
        left=0.125, right=0.995, bottom=0.01, top=0.97, wspace=0.045, hspace=0.18
    )
    for i, (star, year, plates) in enumerate(rows):
        for j, plate in enumerate(plates.split()):
            ax = axes[i, j]
            if plate == "-":
                ax.set_visible(False)
                continue
            _, _, corrected = crop(ax, plate, 137)
            for r in (1, -1):
                ax.plot([0, 0], [47 * r, 73 * r], lw=1, color=ORANGE)
                ax.plot([47 * r, 73 * r], [0, 0], lw=1, color=ORANGE)
            day = pd.Timestamp(positions.time[plate])
            label = f"{plate.upper()}  {day:%b} {day.day}" + ("" if corrected else "*")
            event = jobs.use[plate] == "event"
            ax.set_title(label, fontsize=7, pad=3, color=INK if event else SOFT)
            if not j:
                ax.text(
                    -0.08,
                    0.5,
                    f"{star}\n{year}",
                    transform=ax.transAxes,
                    ha="right",
                    va="center",
                    fontsize=8,
                    fontweight="bold",
                    linespacing=1.5,
                )
            if i == j == 0:
                ax.plot([-122, -122 + 60 / PIXEL], [-122, -122], color=INK, lw=1.8)
    fig.savefig(OUT / f"{name}.jpg", dpi=230, pil_kwargs=dict(quality=88, optimize=True))
    plt.close(fig)


def fades():
    """Magnitudes from the plate tables for the five preferred sequences."""
    z = pd.read_csv(RESULTS / "plate_measurements.csv")
    z = z[(z.cal == "atlas") & (z.dist <= 12) & (z.magcal_local_rms <= 0.6)]
    own = pd.read_csv(INPUTS / "requests.csv").query("label == 0 and role == 'direct'")
    own = dict(zip(own.key, own.ref_number))
    sets = [
        ("v161038", "1908", "EQ Lyn, 1908", "1908-02-08"),
        ("v161038", "1932", "EQ Lyn, 1932", "1932-12-01"),
        ("v1500041", "1937", "TCP J0059, 1937", "1937-11-29"),
        ("v256251", "1938", "V624 Peg, 1938", "1938-11-13"),
        ("v132060", "1943", "GY Cet, 1943", "1943-06-14"),
    ]
    fig, axes = plt.subplots(1, 5, figsize=(7.1, 2.35), sharey=True)
    fig.subplots_adjust(left=0.068, right=0.99, top=0.77, bottom=0.17, wspace=0.12)
    for ax, (key, event, title, start) in zip(axes, sets):
        t0 = Time(start).jd
        d = z[(z.key == key) & (z.event == int(event)) & z.jd.between(t0, t0 + 32)]
        for s in d.itertuples():
            if np.isnan(s.ref_number):
                style = dict(mfc="white", mec=ORANGE)
            else:
                style = dict(mfc=BLUE if s.ref_number == own.get(key) else ORANGE, mec="white")
            ax.plot(s.jd - t0, s.magcal_local, "o", ms=6.5, mew=1.1, **style)
        ax.set(xlim=(-1.5, 31), ylim=(14.3, 9.2), xticks=[0, 10, 20, 30])
        ax.grid(axis="y", color=RULE, lw=0.6)
        ax.set_axisbelow(True)
        ax.set_title(title, loc="left", fontsize=8.3, fontweight="bold")
    axes[0].set_ylabel("Photographic magnitude")
    fig.supxlabel("Days from the start of each panel", y=0.01, fontsize=8.3, color=SOFT)
    fig.legend(
        handles=[
            Line2D(
                [], [], ls="", marker="o", ms=6, color=BLUE, label="listed with the star itself"
            ),
            Line2D(
                [], [], ls="", marker="o", ms=6, color=ORANGE, label="listed with a neighbour"
            ),
            Line2D(
                [],
                [],
                ls="",
                marker="o",
                ms=6,
                mfc="white",
                mec=ORANGE,
                label="not listed with a star",
            ),
        ],
        loc="upper center",
        ncol=3,
        frameon=False,
        fontsize=8,
        handletextpad=0.3,
        labelcolor=SOFT,
    )
    fig.savefig(OUT / "fades.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def limits():
    """What the search recovers, and how the implied interval slides with recovery."""
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9))
    fig.subplots_adjust(left=0.115, right=0.985, top=0.88, bottom=0.17, wspace=0.27)
    ax = axes[0]
    d = pd.read_csv(RESULTS / "recovery_by_star.csv").sort_values("opportunities")
    y = np.arange(len(d))
    ax.barh(y, d.opportunities, color="#dfe3e8", height=0.72, label="two suitable plates")
    ax.barh(y, d["all"], color=BLUE, height=0.72, label="found")
    ax.set_yticks(y, d.Name, fontsize=6.5)
    ax.set_xscale("symlog", linthresh=1, linscale=0.4)
    ax.set_xticks([0, 1, 3, 10, 30, 100, 215], ["0", "1", "3", "10", "30", "100", "215"])
    ax.minorticks_off()
    ax.set_xlabel("Bright spells seen by visual observers")
    ax.set_title("a  Ordinary dwarf novae", loc="left", fontsize=8.8, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="lower right", labelcolor=SOFT)
    ax = axes[1]
    rates = pd.read_csv(RESULTS / "rates.csv").drop_duplicates("model").set_index("model")
    x = np.linspace(0, 1, 50)
    for model, colour, label, at, gap in [
        ("listed peak, 25 d", INK, "slower fade", 0.62, 6),
        ("listed peak, 17 d", BLUE, "fades as in 2007", 0.985, -24),
        ("one magnitude fainter, 17 d", ORANGE, "one magnitude fainter", 0.985, -17),
    ]:
        years = rates.star_years[model] * x / 5
        ax.plot(x, years, color=colour, lw=1.8)
        height = rates.star_years[model] * at / 5
        ax.text(at, height + gap, label, ha="right", fontsize=7.8)
    ax.set(xlim=(0, 1), ylim=(0, 104))
    ax.grid(axis="y", color=RULE, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("Assumed chance of finding a covered eruption")
    ax.set_ylabel("Implied mean interval (years)")
    ax.set_title(
        "b  WZ Sge stars: no single answer", loc="left", fontsize=8.8, fontweight="bold"
    )
    fig.savefig(OUT / "limits.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    lead()
    fades()
    limits()
    strip(
        [
            ("V455 And", "1904", "ac04995 ac05021 ac05034 ac05056 ac05092"),
            ("V455 And", "1923", "ac25296 ac25298 ax00138 ac25305 ac25335"),
            ("FL Psc", "1949", "rb16457 ai42130 fa11336 ac41291 ac41330"),
            ("FL Psc", "1968", "dny00134 dnb00213 dnb00214 dny00138 dnr00135"),
            ("V627 Peg", "1905", "ac06581 am03765 ac06599 am03813 ac06629"),
        ],
        "first-three",
    )
    strip(
        [
            ("EQ Lyn", "1908", "ac09239 ac09257 ac09279 ac09314 ac09316"),
            ("EQ Lyn", "1932", "ac30778 rh04754 ac30794 ac30795 ac30796"),
            ("TCP J0059", "1937", "rh07883 ir01798 rh07896 rh07918 rh07925"),
            ("V624 Peg", "1938", "i56255 i56344 i56359 i56363 i56367"),
            ("GY Cet", "1943", "rb12234 am23210 rb12273 am23243 rb12297"),
        ],
        "five-more",
    )
    strip(
        [
            ("18abj", "1904", "am03167 b35163 am03192 b35210 b35219"),
            ("J0709", "1949", "ac41406 ma10806 ir11298 ir11305 ac41417"),
            ("20aj", "1928", "ax02172 ax02173 ax02178 ax02182 ax02187"),
            ("20aj", "1983", "dsb01015 dsb01033 dsb01035 dsb01036 dsb01042"),
            ("23dr", "1986", "dsb02096 dsb02118 dsb02127 dsb02128 dsb02136"),
            ("NSV 1440", "1941", "am21865 am21876 am21883 am21897 am21913"),
            ("NSV 1440", "1946", "am25948 am25957 rb14820 am25971 am25975"),
            ("SDSS J1029", "1935", "rl00397 ac32620 ai32074 ac32633 rh06554"),
            ("Control A", "1931", "rh03368 ac29433 ac29495 ac29501 -"),
            ("Control B", "1915", "mc07447 mc07876 mc07921 mc07922 mc07998"),
        ],
        "other-alerts",
    )
