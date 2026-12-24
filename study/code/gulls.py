"""Gull tracks as boxes, and questions about them. Segments between two position fixes of lesser black-backed gulls (Wikelski et al., Movebank Data Repository, 2015; sample of the
MovingPandas examples): time, x, y, speed, course. prep_gulls.py calls these functions."""
import datetime
import math
import sqlite3

import numpy as np

DATA = "data"                                                             # prep_gulls.py sets the folder of gulls.gpkg


def _gull_rows():
    con = sqlite3.connect(f"{DATA}/gulls.gpkg")
    tab = con.execute("select table_name from gpkg_contents").fetchone()[0]
    rows = con.execute(f'select timestamp, "location-long", "location-lat", "individual-local-identifier" '
                       f"from '{tab}'").fetchall()
    t = np.array([datetime.datetime.fromisoformat(r[0]).replace(tzinfo=datetime.timezone.utc).timestamp()
                  for r in rows])
    lon = np.array([r[1] for r in rows], float)
    lat = np.array([r[2] for r in rows], float)
    ind = np.array([r[3] for r in rows])
    o = np.lexsort((t, ind))
    return t[o], lon[o], lat[o], ind[o]


def gull(dims=6, seed=2, max_gap_h=48.0, gps_err_km=0.05):
    """Segment boxes between consecutive fixes of the same bird (gap <= 48 h). x, y in km on a sinusoidal
    projection; speed in km/h with 10% error; course (cos, sin) with +/-10 degrees, any course below 1 km/h."""
    t, lon, lat, ind = _gull_rows()
    x = np.radians(lon) * np.cos(np.radians(lat)) * 6371.0
    y = np.radians(lat) * 6371.0
    same = ind[1:] == ind[:-1]
    gap = np.diff(t)
    i = np.flatnonzero(same & (gap > 0) & (gap <= max_gap_h * 3600))
    j = i + 1
    dist = np.hypot(x[j] - x[i], y[j] - y[i])
    v = dist / ((t[j] - t[i]) / 3600)
    course = np.degrees(np.arctan2(x[j] - x[i], y[j] - y[i])) % 360
    cols_lo = [t[i], np.minimum(x[i], x[j]) - gps_err_km, np.minimum(y[i], y[j]) - gps_err_km]
    cols_hi = [t[j], np.maximum(x[i], x[j]) + gps_err_km, np.maximum(y[i], y[j]) + gps_err_km]
    if dims == 6:
        cols_lo.append(v * 0.9)
        cols_hi.append(v * 1.1 + 0.1)
        th = np.radians(course[:, None] + np.linspace(-10, 10, 9)[None])
        still = v < 1.0
        clo, chi = np.cos(th).min(1), np.cos(th).max(1)
        slo, shi = np.sin(th).min(1), np.sin(th).max(1)
        clo[still], chi[still], slo[still], shi[still] = -1, 1, -1, 1
        cols_lo += [clo, slo]
        cols_hi += [chi, shi]
    lo, hi = np.stack(cols_lo, 1), np.stack(cols_hi, 1)
    vmax = np.percentile(hi[:, 3], 99.9) if dims == 6 else None
    rg = [(t.min(), t.max()), (x.min() - 1, x.max() + 1), (y.min() - 1, y.max() + 1)]
    if dims == 6:
        rg += [(0.0, float(vmax)), (-1.0, 1.0), (-1.0, 1.0)]
    a = np.array([r[0] for r in rg])
    s = np.array([r[1] - r[0] for r in rg])
    lo, hi = np.clip((lo - a) / s, 0, 1), np.clip((hi - a) / s, 0, 1)
    rng = np.random.default_rng(seed)
    p = rng.permutation(len(lo))
    return lo[p], hi[p], dict(name=f"GULL-{dims}D", n=len(lo), d=dims, rg=rg, speed_kmh=v[p], seg_hours=(gap[i] / 3600)[p])


def gull_workload(lo, hi, rg, n, seed, p_space=0.7, p_speed=0.4, p_course=0.3):
    """GULL-W: questions an ecologist asks of gull migration segments: a time window of 1 day to 2 months,
    a spatial window of 50 to 1,000 km, migrating (>= 20 km/h) or resting (<= 2 km/h) birds, a heading sector."""
    rng = np.random.default_rng(seed)
    d = lo.shape[1]
    T = rg[0][1] - rg[0][0]
    X, Y = rg[1][1] - rg[1][0], rg[2][1] - rg[2][0]
    ql, qh = np.zeros((n, d)), np.ones((n, d))
    rels = []
    for k in range(n):
        j = rng.integers(len(lo))
        c = (lo[j] + hi[j]) / 2
        w = rng.uniform(1, 60) * 86400 / T
        ql[k, 0] = c[0] - w * rng.random()
        qh[k, 0] = ql[k, 0] + w
        if rng.random() < p_space:
            s = rng.uniform(50, 1000)
            ql[k, 1], qh[k, 1] = c[1] - s / X / 2, c[1] + s / X / 2
            ql[k, 2], qh[k, 2] = c[2] - s / Y / 2, c[2] + s / Y / 2
        if d == 6 and rng.random() < p_speed:
            V = rg[3][1] - rg[3][0]
            if rng.random() < 0.5:
                ql[k, 3] = 20.0 / V
            else:
                qh[k, 3] = 2.0 / V
        if d == 6 and rng.random() < p_course:
            mid, width = rng.uniform(0, 360), rng.uniform(30, 120)
            th = np.radians(np.linspace(mid - width / 2, mid + width / 2, 181))
            ql[k, 4], qh[k, 4] = (np.cos(th).min() + 1) / 2, (np.cos(th).max() + 1) / 2
            ql[k, 5], qh[k, 5] = (np.sin(th).min() + 1) / 2, (np.sin(th).max() + 1) / 2
        u = rng.random()
        rels.append("not_disjoint" if u < 0.7 else "covered_by" if u < 0.9 else "covers")
        if rels[-1] == "covers":
            ql[k], qh[k] = c - 1e-6, c + 1e-6
    return np.clip(ql, 0, 1), np.clip(qh, 0, 1), np.array(rels)
