"""Shared paths, the DASCH web API and the light-curve reader."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import local
import csv
import gzip
import io
import warnings

import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from erfa import ErfaWarning
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

warnings.filterwarnings("ignore", category=ErfaWarning)  # dates before UTC existed

ROOT = Path(__file__).resolve().parent.parent
INPUTS = ROOT / "inputs"  # frozen lists: what was searched and measured
DATA = ROOT / "data"  # downloads, never redistributed
RESULTS = ROOT / "results"  # everything the programs compute

API = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"
J2000 = 2451545.0
CURVE_COLUMNS = (
    "date_jd series plate_number solution_number limiting_mag_local magcal_local "
    "magcal_local_rms magcal_local_error reject_flag aflags ra_deg dec_deg"
).split()
_thread = local()


def session():
    if not hasattr(_thread, "session"):
        _thread.session = requests.Session()
        retry = Retry(
            total=4,
            backoff_factor=1.5,
            status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=["GET", "POST"],
        )
        _thread.session.mount("https://", HTTPAdapter(max_retries=retry))
    return _thread.session


def post(endpoint, **body):
    reply = session().post(API + endpoint, json=body, timeout=60)
    reply.raise_for_status()
    return reply.json()


def pack(path, text):
    """Write a compressed file in one step, so an interrupted run leaves no stub."""
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(".part")
    part.write_bytes(gzip.compress(text.encode(), compresslevel=6, mtime=0))
    part.replace(path)


def project(lines, columns):
    """Keep the named columns of a CSV reply, with every value as the archive sent it."""
    rows = csv.reader(io.StringIO("\n".join(lines)))
    head = next(rows)
    take = [head.index(c) for c in columns]
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(columns)
    for row in rows:
        if row:
            writer.writerow([row[i] for i in take])
    return out.getvalue()


def in_parallel(function, jobs, workers=3):
    """Run downloads three at a time and return the ones that failed."""

    def guarded(job):
        try:
            function(job)
        except Exception as error:  # report every failure, keep going
            print("failed:", job, str(error)[:150], flush=True)
            return job

    with ThreadPoolExecutor(workers) as pool:
        return [job for job in pool.map(guarded, jobs) if job is not None]


def curve_path(ref_number):
    return DATA / "curves" / f"{int(ref_number)}.csv.gz"


def curve(ref_number):
    d = pd.read_csv(curve_path(ref_number))
    d = d[d.date_jd.notna()].copy()
    d["plate"] = d.series + d.plate_number.astype(str).str.zfill(5)
    return d


def cutout_path(key, plate, solution, tile):
    return DATA / "cutouts" / f"{key}_{plate}_{int(solution)}_{tile}.fits.gz"


def offsets(ra_deg, dec_deg, jd, star):
    """East and north distance in arcsec from a moving star given at epoch 2000."""
    years = (jd - J2000) / 365.25
    east = (ra_deg - star.ra) * 3600 * np.cos(np.deg2rad(star.dec))
    north = (dec_deg - star.dec) * 3600
    return east - years * star.pmra / 1000, north - years * star.pmdec / 1000


def when(jd):
    return np.array(Time(np.asarray(jd), format="jd").iso, dtype="U16")


def save(table, name):
    RESULTS.mkdir(exist_ok=True)
    packed = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
    table.to_csv(RESULTS / name, index=False, compression=packed)
