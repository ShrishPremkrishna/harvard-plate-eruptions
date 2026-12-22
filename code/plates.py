"""Measure where the bright image lies on every plate named in the paper.

Each cutout is fitted with the same model: an elliptical Gaussian on a tilted background.
Isolated Gaia stars on the same plate give the local position error, which is subtracted.
"""

from multiprocessing import Pool
import re

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist

from archive import DATA, INPUTS, J2000, cutout_path, offsets, save, when

PIXEL = 1.44  # arcsec
# Typical image size on each camera series, in pixels
WIDTH = dict(
    rh=6, rl=6, rb=11, ai=21, fa=21, bi=21, kd=17, i=5, ir=4, mc=3, md=4, mf=5, b=5, dsb=9
)
jobs = list(pd.read_csv(INPUTS / "plates.csv").itertuples(index=False))


def gaia():
    d = pd.concat([pd.read_csv(DATA / f"gaia_{x}.csv") for x in ("near", "wide")])
    return d.drop_duplicates("source_id").reset_index(drop=True)


def sky(t, catalogue):
    """Gaia stars around the target, moved to the date of the plate. Row 0 is the target."""
    a = catalogue.copy()
    cos = np.cos(np.deg2rad(t.dec))
    x = (a.ra - t.ra) * 3600 * cos - 0.016 * a.pmra.fillna(0)
    y = (a.dec - t.dec) * 3600 - 0.016 * a.pmdec.fillna(0)
    a["gap"] = np.hypot(x, y)
    a = a[a.gap < 2940].copy()
    j = a.gap.idxmin()
    if a.gap[j] > 1:  # no Gaia star at this position: keep the VSX coordinate, fixed
        extra = dict(source_id=-1, ra=t.ra, dec=t.dec, pmra=0, pmdec=0)
        a = pd.concat([a, pd.DataFrame([extra])], ignore_index=True)
        j = a.index[-1]
    years = (t.jd - J2000) / 365.25 - 16
    a["ra_then"] = a.ra + a.pmra.fillna(0) * years / 3.6e6 / np.cos(np.deg2rad(a.dec))
    a["dec_then"] = a.dec + a.pmdec.fillna(0) * years / 3.6e6
    cos = np.cos(np.deg2rad(a.dec_then[j]))
    a["E"] = (a.ra_then - a.ra_then[j]) * 3600 * cos
    a["N"] = (a.dec_then - a.dec_then[j]) * 3600
    a["dist"] = np.hypot(a.E, a.N)
    a["blue"] = a.phot_bp_mean_mag + 0.45 * (a.phot_bp_mean_mag - a.phot_rp_mean_mag)
    return a.sort_values("dist").reset_index(drop=True)


def fit(image, ix, iy, s):
    """Free position, size, tilt and brightness; returns offsets in arcsec."""
    k, step = int(4.5 * s), max(1, round(s / 4))
    if min(ix, iy, image.shape[0] - 1 - iy, image.shape[1] - 1 - ix) < k + 0.5:
        return {}
    j, i = np.mgrid[
        round(iy) - k : round(iy) + k + 1 : step, round(ix) - k : round(ix) + k + 1 : step
    ]
    inside = np.hypot(j - iy, i - ix) < 4.5 * s
    x, y = (ix - i[inside]) / s, (j[inside] - iy) / s
    data = image[j[inside], i[inside]]
    if not np.isfinite(data).all():
        return {}
    base = np.median(data)
    height = max(50, np.percentile(data, 99) - base)

    def residual(p):
        b, bx, by, a, u, v, sx, sy, rho = p
        q, r = (x - u) / sx, (y - v) / sy
        shape = np.exp(-0.5 * (q * q + r * r - 2 * rho * q * r) / (1 - rho * rho))
        return b + bx * x + by * y + a * shape - (data - base) / height

    low = [-2, -1, -1, 0, -2, -2, 0.34, 0.34, -0.9]
    high = [2, 1, 1, 4, 2, 2, 2.5, 2.5, 0.9]
    p = least_squares(residual, [0, 0, 0, 1, 0, 0, 1, 1, 0], bounds=(low, high), max_nfev=60).x
    sx, sy, cross = p[6], p[7], p[6] * p[7] * p[8]
    minor, major = np.sqrt(np.linalg.eigvalsh([[sx * sx, cross], [cross, sy * sy]]))
    return dict(
        dE=p[4] * s * PIXEL,
        dN=p[5] * s * PIXEL,
        major=2.355 * major * s * PIXEL,
        minor=2.355 * minor * s * PIXEL,
    )


def tile_stars(t, tile, a):
    """Contrast and centre for the target and for usable reference stars on one cutout."""
    path = cutout_path(t.key, t.plate, t.solution, tile)
    if not path.exists():
        return []
    image, header = fits.getdata(path, header=True)
    image = image.astype(float)
    ix, iy = WCS(header).world_to_pixel_values(a.ra_then.to_numpy(), a.dec_then.to_numpy())
    on = (abs(ix - 417) < 520) & (abs(iy - 417) < 520)
    a, ix, iy = a[on].reset_index(drop=True), ix[on], iy[on]
    s = WIDTH.get(re.sub(r"\d", "", t.plate), 12)
    margin = int(4.5 * s) + 2
    target = a.dist.to_numpy() == 0
    blue = a.blue.to_numpy()
    gap = cdist(np.c_[ix, iy], np.c_[ix, iy]) * PIXEL
    rival = np.where((gap > 0.01) & (blue[None] < blue[:, None] + 1.7), gap, np.inf).min(1)
    usable = (a.dist > 105) & (rival > max(23, s * 4.5)) & (a.blue < 14.3)
    chosen = np.flatnonzero(
        (np.maximum(abs(ix - 417), abs(iy - 417)) < 417 - margin) & (target | usable)
    )
    if not len(chosen):
        return []
    step = 2 if s >= 6 else 1
    z = image[::step, ::step]
    smooth = gaussian_filter(z, s / step) - gaussian_filter(z, 2.5 * s / step)
    cut = slice(margin // step, -margin // step, max(1, s // step))
    field = smooth[cut, cut]
    if not np.isfinite(field).any():
        return []
    base = np.nanmedian(field)
    noise = 1.4826 * np.nanmedian(abs(field - base))
    signal = map_coordinates(smooth, [iy[chosen] / step, ix[chosen] / step], order=1) - base
    rows = []
    for value, i in zip(signal, chosen):
        contrast = value / noise
        if not np.isfinite(contrast):
            continue
        shape = fit(image, ix[i], iy[i], s) if target[i] or contrast >= 5 else {}
        rows.append(
            dict(
                key=t.key,
                plate=t.plate,
                tile=tile,
                star=a.source_id[i],
                target=target[i],
                x=ix[i],
                y=iy[i],
                contrast=contrast,
                **shape,
            )
        )
    return rows


def measure(number):
    t = jobs[number]
    a = sky(t, measure.gaia)
    rows = pd.DataFrame([r for tile in "CABDE" for r in tile_stars(t, tile, a)])
    out = dict(key=t.key, event=t.event, use=t.use, plate=t.plate, time=when([t.jd])[0])
    if not len(rows) or "dE" not in rows:
        return out, rows
    rows = rows.drop_duplicates("star").copy()
    field = rows[~rows.target & (rows.contrast >= 5) & rows.dE.notna()]
    if not rows.target.any():
        return out, rows
    q = rows[rows.target].iloc[0]
    out.update(contrast=q.contrast, references=len(field), x=q.x, y=q.y)
    out.update(size=q.major, reference_size=field.major.median())
    if len(field) < 2:
        return out, rows
    shift_e, shift_n = field.dE.median(), field.dN.median()
    east, north = q.dE - shift_e, q.dN - shift_n
    scatter = np.hypot(field.dE - shift_e, field.dN - shift_n)
    other = np.hypot(east - a.E[1:], north - a.N[1:])
    out.update(
        shift_e=shift_e,
        shift_n=shift_n,
        E=east,
        N=north,
        off=np.hypot(east, north),
        scatter90=scatter.quantile(0.9),
        nearest_other=a.dist[1],
        nearest_other_G=a.phot_g_mean_mag[1],
        off_other=other.min(),
    )
    # Move each reference star by the vector to the nearest rival. How often does the
    # method still prefer the true position? Each star is left out of its own correction.
    if len(field) >= 3:
        wins, held = 0, []
        for k in field.index:
            rest = field.drop(k)
            e = field.dE[k] - rest.dE.median()
            n = field.dN[k] - rest.dN.median()
            held.append(np.hypot(e, n))
            wins += np.hypot(e, n) < np.hypot(e - a.E[1], n - a.N[1])
        out.update(held_out90=np.quantile(held, 0.9), references_right=wins)
    return out, rows


def begin():
    measure.gaia = gaia()


if __name__ == "__main__":
    with Pool(3, initializer=begin) as pool:
        done = pool.map(measure, range(len(jobs)), chunksize=4)
    d = pd.DataFrame([a for a, _ in done])
    save(d, "plate_positions.csv")
    save(pd.concat([b for _, b in done]), "plate_reference_stars.csv.gz")
    show = d[(d.use == "event") & d.off.notna()]
    show = show["key plate time contrast references off scatter90 off_other".split()]
    print(show.round(2).to_string(index=False))

    # Every DASCH measurement within 30 arcsec of each star on these plates, whichever
    # catalogue star, if any, it is listed with
    found = []
    for t in jobs:
        for catalogue in ("atlas", "apass"):
            path = DATA / "plates" / f"{t.plate}_{catalogue}.csv.gz"
            if not path.exists():
                continue
            z = pd.read_csv(path)
            z["E"], z["N"] = offsets(z.ra_deg, z.dec_deg, t.jd, t)
            z["dist"] = np.hypot(z.E, z.N)
            z = z[z.dist < 30].assign(
                key=t.key, event=t.event, use=t.use, plate=t.plate, jd=t.jd, cal=catalogue
            )
            found.append(z)
    d = pd.concat(found)
    save(
        d[
            "key event use plate jd cal ref_number E N dist magcal_local magcal_local_rms "
            "limiting_mag_local reject_flag aflags".split()
        ],
        "plate_measurements.csv",
    )
