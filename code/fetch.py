"""Download the public inputs. Finished files are kept, so a stopped run can be resumed.

python code/fetch.py             everything
python code/fetch.py curves      one part: vsx, curves, visual, gaia, cutouts or plates
"""

from io import StringIO
from xml.etree import ElementTree
import base64
import csv
import gzip
import sys
import time

import pandas as pd

from archive import (
    CURVE_COLUMNS, DATA, INPUTS, curve_path, cutout_path, in_parallel, pack, post, project,
    session,
)  # fmt: skip

VSX = "https://vsx.aavso.org/index.php"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"  # the Strasbourg site is the original
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
PLATE_COLUMNS = (
    "ref_number ra_deg dec_deg limiting_mag_local magcal_local magcal_local_rms "
    "magcal_local_error reject_flag aflags"
).split()


def vsx():
    """Type, position and brightness range of the 136 stars, in one request to VizieR."""
    path = DATA / "vsx.csv"
    if path.exists():
        return []
    stars = pd.read_csv(INPUTS / "targets.csv")
    form = {
        "-source": "B/vsx/vsx",
        "-out": "OID,Type,RAJ2000,DEJ2000,max,min",
        "-out.max": 500,
        "OID": ",".join(map(str, stars.OID)),
    }
    reply = session().post(VIZIER, data=form, timeout=120)
    reply.raise_for_status()
    lines = [x for x in reply.text.splitlines() if x and not x.startswith("#")]
    d = pd.read_csv(StringIO("\n".join(lines[:1] + lines[3:])), sep="\t")
    d = d.rename(columns=dict(RAJ2000="ra", DEJ2000="dec"))
    d["Type"] = d.Type.str.strip()
    assert set(d.OID) == set(stars.OID), "VizieR did not return every star"
    DATA.mkdir(exist_ok=True)
    d.to_csv(path, index=False)
    print(len(d), "stars from VSX", flush=True)
    return []


def curves():
    """DASCH DR7 light curves (ATLAS calibration) of every star searched."""
    lists = [pd.read_csv(INPUTS / f) for f in ("requests.csv", "blank_requests.csv")]
    lists.append(pd.read_csv(INPUTS / "v455_entries.csv"))
    d = pd.concat(lists).drop_duplicates("ref_number")
    todo = [r for r in d.itertuples() if not curve_path(r.ref_number).exists()]
    print(len(d), "light curves,", len(todo), "to fetch", flush=True)

    def one(r):
        lines = post(
            "lightcurve",
            refcat="atlas",
            gsc_bin_index=int(r.gsc_bin_index),
            ref_number=int(r.ref_number),
        )
        assert len(lines) > 1, "empty light curve"
        pack(curve_path(r.ref_number), project(lines, CURVE_COLUMNS))

    return in_parallel(one, todo)


def visual():
    """AAVSO visual estimates of 35 ordinary dwarf novae, 1883 to 1990."""
    d = pd.read_csv(INPUTS / "targets.csv")
    d = d[d.group == "ordinary"]
    path = lambda r: DATA / "visual" / f"v{r.OID}.csv.gz"
    columns = "JD mag val fainterThan obsType".split()

    def one(r):
        reply = session().get(VSX, params=dict(view="api.object", ident=r.Name), timeout=60)
        star = ElementTree.fromstring(reply.content)
        assert int(star.findtext("OID")) == r.OID, "unexpected star"
        query = dict(view="api.delim", ident=star.findtext("AUID"), delimiter="@@@")
        reply = session().get(
            VSX, params=dict(query, fromjd=2409000, tojd=2448000), timeout=180
        )
        reply.raise_for_status()
        lines = [x.split("@@@") for x in reply.content.decode("latin1").splitlines() if x]
        take = [lines[0].index(c) for c in columns]
        out = StringIO()
        csv.writer(out, lineterminator="\n").writerows([x[i] for i in take] for x in lines)
        pack(path(r), out.getvalue())
        time.sleep(2)

    todo = [r for r in d.itertuples() if not path(r).exists()]
    print(len(d), "visual records,", len(todo), "to fetch", flush=True)
    failed = in_parallel(one, todo, workers=1)
    if failed:
        print("AAVSO limits rapid requests. Wait a few minutes before trying again.")
    return failed


def gaia():
    """Gaia DR3: every star close to each target, brighter stars across the whole field."""
    d = pd.read_csv(INPUTS / "plates.csv").drop_duplicates("key")
    DATA.mkdir(exist_ok=True)
    for name, radius, cut in [("near", 0.04, ""), ("wide", 0.78, "phot_g_mean_mag<15.8 AND ")]:
        path = DATA / f"gaia_{name}.csv"
        if path.exists():
            continue
        circles = " OR ".join(
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{t.ra},{t.dec},{radius}))"
            for t in d.itertuples()
        )
        query = (
            "SELECT TOP 90000 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,"
            "phot_bp_mean_mag,phot_rp_mean_mag FROM gaiadr3.gaia_source "
            f"WHERE {cut}({circles})"
        )
        form = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
        reply = session().post(GAIA, data=form, timeout=300)
        reply.raise_for_status()
        assert reply.text.startswith("source_id"), reply.text[:200]
        assert reply.text.count("\n") < 90000, "query was cut short"
        path.write_bytes(reply.content)
        print("gaia", name, reply.text.count("\n") - 1, "stars", flush=True)
    return []


def cutouts():
    """Plate images: 20 arcmin around each star, and two nearby fields of reference stars."""
    d = pd.read_csv(INPUTS / "plates.csv")
    centre = d[["key", "ra", "dec"]].drop_duplicates("key").assign(tile="C")
    tiles = pd.concat([centre, pd.read_csv(INPUTS / "tiles.csv")])
    jobs = d[["key", "use", "plate", "solution"]].merge(tiles, on="key")
    jobs = jobs[(jobs.tile == "C") | jobs.use.isin(["event", "candidate"])]
    path = lambda r: cutout_path(r.key, r.plate, r.solution, r.tile)

    def one(r):
        image = base64.b64decode(
            post(
                "cutout",
                plate_id=r.plate,
                solution_number=int(r.solution),
                center_ra_deg=r.ra,
                center_dec_deg=r.dec,
            )
        )
        assert gzip.decompress(image).startswith(b"SIMPLE"), "not a FITS file"
        path(r).parent.mkdir(parents=True, exist_ok=True)
        path(r).write_bytes(image)

    todo = [r for r in jobs.itertuples() if not path(r).exists()]
    print(len(jobs), "cutouts,", len(todo), "to fetch", flush=True)
    failed = in_parallel(one, todo)
    off_plate = [r for r in failed if r.tile != "C"]  # a reference field can miss the glass
    print(len(off_plate), "reference fields fall off their plate")
    return [r for r in failed if r.tile == "C"]


def plates():
    """Every DASCH measurement near each star on these plates, in both calibrations."""
    d = pd.read_csv(INPUTS / "plates.csv")
    path = lambda r, cal: DATA / "plates" / f"{r.plate}_{cal}.csv.gz"

    def one(job):
        r, cal = job
        lines = post(
            "platephot",
            plate_id=r.plate,
            solution_number=int(r.solution),
            center_ra_deg=float(r.ra),
            center_dec_deg=float(r.dec),
            refcat=cal,
        )
        pack(path(r, cal), project(lines, PLATE_COLUMNS))

    jobs = [(r, c) for r in d.itertuples() for c in ("atlas", "apass")]
    todo = [j for j in jobs if not path(*j).exists()]
    print(len(jobs), "plate tables,", len(todo), "to fetch", flush=True)
    failed = in_parallel(one, todo)
    print(len(failed), "plate tables unavailable")
    return []


if __name__ == "__main__":
    parts = [vsx, curves, visual, gaia, cutouts, plates]
    asked = sys.argv[1:]
    missing = [j for p in parts if not asked or p.__name__ in asked for j in p()]
    if missing:
        sys.exit(f"{len(missing)} downloads failed. Run this again to retry them.")
