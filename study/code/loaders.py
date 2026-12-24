#!/usr/bin/env python3
"""loaders.py: public real data -> axis-parallel boxes (BOX paper, data sets of 2026-12-23).

Every loader returns a BoxSet: float32 lows and highs of shape (d, n), one contiguous row per dimension.
Values keep their physical unit. A per-dimension float64 offset is subtracted before rounding, and the
rounding goes outward (low down, high up), so a float32 box always contains the float64 box.
Missing values use a sentinel ("null") below the valid domain of the dimension; a query that constrains the
dimension must start at the valid minimum ("vmin"), then a missing value never qualifies (SQL semantics).

Loaders
  read_ais, ais_piece_boxes, ais_window_boxes   NOAA Marine Cadastre daily AIS files (CSV, CSV.zst, zip, Parquet)
  gbif_boxes, gbif_query_box                    GBIF monthly snapshot (Parquet) and the public download log (JSON)
  era5_boxes                                    WeatherBench 2 ERA5 (Zarr v2): min and max of variables per block
  footer_boxes, http_footer, zone_boxes         zone maps: Parquet footers, or blocks of any table
  flow_boxes                                    CSE-CIC-IDS2018 network flows (CICFlowMeter CSV)
  gaia_boxes, cluster_windows, cluster_table    Gaia DR3 sources with 3-sigma error boxes; Hunt and Reffert clusters
  changeset_boxes                               OpenStreetMap changesets (XML.bz2, also a truncated prefix)
  av2_boxes                                     Argoverse 2 cuboids in the city frame
  smart_boxes                                   Backblaze drive statistics, one box per drive and week
  scene_boxes                                   Landsat and Sentinel-2 scene catalogues
  read_numbers, gmrqb_boxes, gmrqb_queries      genomic benchmark GMRQB (19 dimensions, points): zone boxes, eight templates
  sky2d_queries                                 published range queries of SkyServer users (2 dimensions, points)
Tools: BoxSet, concat_boxes, write_boxes, read_boxes, describe, eval_queries, UnitMap, write_engine_files.

Binary file (little endian), read by read_boxes and by any C or C++ program:
  0 char[8] magic "BOXF32\\0\\1" | 8 u32 header bytes (64) | 12 u32 d | 16 u64 n | 24 u64 offset of lows |
  32 u64 offset of highs | 40 u64 offset of JSON | 48 u64 JSON bytes | 56 u32 layout (0 row-major n x d,
  1 dimension-major d x n) | 60 u32 CRC-32 of lows then highs; then lows, highs (float32), JSON (UTF-8).
Needs numpy and pyarrow; numcodecs for Zarr; requests only where a URL is given.
"""
import bisect
import bz2
import datetime as _dt
import gzip
import hashlib
import io
import json
import os
import re
import struct
import zipfile
import zlib

import numpy as np

MAGIC = b"BOXF32\x00\x01"
_HDR = struct.Struct("<8sIIQQQQQII")
INF = float("inf")


# ------------------------------------------------------------------------------------------------ basics
def f32_down(x):
    """Largest float32 <= x (elementwise)."""
    x = np.asarray(x, np.float64)
    y = x.astype(np.float32)
    bad = y.astype(np.float64) > x
    if bad.any():
        y[bad] = np.nextafter(y[bad], np.float32(-INF))
    return y


def f32_up(x):
    """Smallest float32 >= x (elementwise)."""
    x = np.asarray(x, np.float64)
    y = x.astype(np.float32)
    bad = y.astype(np.float64) < x
    if bad.any():
        y[bad] = np.nextafter(y[bad], np.float32(INF))
    return y


def dim(name, unit, offset=0.0, vmin=None, null=None, kind="interval"):
    """Description of one dimension. vmin and null are given in stored units (after the offset)."""
    return dict(name=name, unit=unit, offset=float(offset), vmin=vmin, null=null, kind=kind)


class BoxSet:
    def __init__(self, name, dims, lo, hi, meta=None):
        self.name, self.dims, self.lo, self.hi, self.meta = name, dims, lo, hi, dict(meta or {})
        assert lo.shape == hi.shape == (len(dims), lo.shape[1]) and lo.dtype == hi.dtype == np.float32
        self.d, self.n = lo.shape

    def index(self, name):
        return [x["name"] for x in self.dims].index(name)

    def check(self):
        """No NaN, and low <= high everywhere."""
        for j in range(self.d):
            if np.isnan(self.lo[j]).any() or np.isnan(self.hi[j]).any() or (self.lo[j] > self.hi[j]).any():
                raise ValueError(f"bad box in dimension {self.dims[j]['name']}")
        return True


def concat_boxes(name, parts, meta=None):
    """Join box sets with the same dimensions and offsets; valid minimum and sentinel become common to all."""
    dims = [dict(x) for x in parts[0].dims]
    lo, hi = np.concatenate([p.lo for p in parts], 1), np.concatenate([p.hi for p in parts], 1)
    for j, D in enumerate(dims):
        if any(p.dims[j]["name"] != D["name"] or p.dims[j]["offset"] != D["offset"] for p in parts):
            raise ValueError("different dimensions")
        v = [p.dims[j]["vmin"] for p in parts]
        D["vmin"] = None if None in v else min(v)
        z = [p.dims[j]["null"] for p in parts if p.dims[j]["null"] is not None]
        if z:
            D["null"] = min(z)
            s = 0
            for p in parts:
                e = s + p.n
                if p.dims[j]["null"] is not None:
                    m = p.lo[j] == np.float32(p.dims[j]["null"])
                    lo[j, s:e][m] = hi[j, s:e][m] = np.float32(D["null"])
                s = e
    return BoxSet(name, dims, lo, hi, meta)


class _Build:
    """Collects dimensions one by one; missing values (NaN) become the sentinel."""

    def __init__(self, n):
        self.n, self.dims, self.lo, self.hi = n, [], [], []

    def add(self, name, unit, lo, hi=None, offset=0.0, vmin=None, null=None, kind=None):
        hi = lo if hi is None else hi
        a, b = np.asarray(lo, np.float64) - offset, np.asarray(hi, np.float64) - offset
        miss = np.isnan(a) | np.isnan(b)
        l, h = f32_down(np.where(miss, 0.0, a)), f32_up(np.where(miss, 0.0, b))
        if miss.any():
            if null is None:
                raise ValueError(f"{name}: missing values but no sentinel")
            l[miss] = h[miss] = np.float32(null)
        self.dims.append(dim(name, unit, offset, vmin, null, kind or ("point" if hi is lo else "interval")))
        self.lo.append(l)
        self.hi.append(h)

    def done(self, name, meta=None):
        out = []
        for parts in (self.lo, self.hi):
            A = np.empty((len(self.dims), self.n), np.float32)
            for j in range(len(parts)):
                A[j] = parts[j]
                parts[j] = None                                      # free each row at once
            out.append(A)
        return BoxSet(name, self.dims, out[0], out[1], meta)


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                return h.hexdigest()
            h.update(b)


def write_boxes(path, box, layout="row", chunk=1 << 18):
    """Write the binary file; returns dict(path, bytes, sha256)."""
    d, n = box.d, box.n
    js = json.dumps(dict(name=box.name, dims=box.dims, meta=box.meta), sort_keys=True).encode()
    size = 4 * d * n
    crc = 0
    with open(path, "wb") as f:
        f.write(b"\0" * 64)
        for A in (box.lo, box.hi):
            if layout == "row":
                for s in range(0, n, chunk):
                    b = np.ascontiguousarray(A[:, s:s + chunk].T).tobytes()
                    crc = zlib.crc32(b, crc)
                    f.write(b)
            else:
                for j in range(d):
                    b = A[j].tobytes()
                    crc = zlib.crc32(b, crc)
                    f.write(b)
        f.write(js)
        f.seek(0)
        f.write(_HDR.pack(MAGIC, 64, d, n, 64, 64 + size, 64 + 2 * size, len(js), 0 if layout == "row" else 1, crc))
    return dict(path=path, bytes=os.path.getsize(path), sha256=sha256_file(path))


def read_boxes(path, check_crc=False):
    """Returns (lo, hi, header dict). Arrays are memory-mapped, shape (n, d) for row layout, (d, n) otherwise."""
    with open(path, "rb") as f:
        magic, hb, d, n, ol, oh, oj, lj, lay, crc = _HDR.unpack(f.read(64))
        if magic != MAGIC or hb != 64:
            raise ValueError("not a BOXF32 file")
        f.seek(oj)
        head = json.loads(f.read(lj))
    shape = (n, d) if lay == 0 else (d, n)
    lo = np.memmap(path, np.float32, "r", ol, shape) if n * d else np.zeros(shape, np.float32)
    hi = np.memmap(path, np.float32, "r", oh, shape) if n * d else np.zeros(shape, np.float32)
    if check_crc:
        c = zlib.crc32(hi.tobytes(), zlib.crc32(lo.tobytes()))
        if c != crc:
            raise ValueError("CRC mismatch")
    head.update(d=d, n=n, layout="row" if lay == 0 else "dim", crc32=crc)
    return lo, hi, head


def _norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def _pick(names, wanted):
    """Map {field: (normalised candidates)} to the real column names of a file."""
    have = {}
    for x in names:
        have.setdefault(_norm(x), x)
    out = {}
    for k, cands in wanted.items():
        for c in cands:
            if c in have:
                out[k] = have[c]
                break
    return out


def _np(col, dtype=np.float64):
    """Arrow column -> numpy; nulls become NaN for floats."""
    import pyarrow as pa
    import pyarrow.compute as pc
    if pa.types.is_dictionary(col.type):
        col = pc.cast(col, col.type.value_type)
    want = {np.float64: pa.float64(), np.float32: pa.float32()}.get(dtype)
    if want is not None and col.type != want:
        col = pc.cast(col, want, safe=False)
    a = col.to_numpy(zero_copy_only=False) if isinstance(col, pa.Array) else col.to_numpy()
    return a.astype(dtype, copy=False)


# ------------------------------------------------------------------------------------------------ AIS
_AIS = dict(mmsi=("mmsi",), t=("basedatetime", "timestamp"), lat=("lat", "latitude"), lon=("lon", "longitude"),
            sog=("sog",), cog=("cog",), length=("length",), draft=("draft", "draught"),
            vtype=("vesseltype", "shiptype"))


def _wkb_points(a):
    """Arrow binary array of little-endian WKB points (21 bytes each) -> (n, 2) float64."""
    import pyarrow as pa
    if isinstance(a, pa.ExtensionArray):
        a = a.storage
    if len(a) == 0:
        return np.zeros((0, 2))
    if a.null_count:
        raise ValueError("null geometry")
    wide = pa.types.is_large_binary(a.type)
    off = np.frombuffer(a.buffers()[1], np.int64 if wide else np.int32)[a.offset:a.offset + len(a) + 1]
    raw = np.frombuffer(a.buffers()[2], np.uint8)[off[0]:off[-1]].reshape(-1, 21)
    return raw[:, 5:].copy().view("<f8")


def _ais_stream(path):
    import pyarrow as pa
    if path.endswith(".zst"):
        return pa.input_stream(path, compression="zstd")
    if path.endswith(".gz"):
        return pa.input_stream(path, compression="gzip")
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        return z.open([x for x in z.namelist() if x.lower().endswith(".csv")][0])
    return open(path, "rb")


def read_ais(path, bbox=None, time_formats=None):
    """Read one AIS file; returns a dict of numpy arrays sorted by (mmsi, t) without duplicate time stamps.
    t in s since 1970 (int64), lon and lat in degrees, sog in knots, cog in degrees, length and draft in m,
    vtype = AIS ship-type code; NaN = missing (sog above 102.2, cog of 360 or more, length or draft 0)."""
    import pyarrow as pa
    import pyarrow.csv as pc
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        f = pq.ParquetFile(path)
        col = _pick(f.schema_arrow.names, _AIS)
        if "lat" not in col:                                       # GeoParquet with WKB points only
            geo = _pick(f.schema_arrow.names, dict(g=("geometry", "geom")))["g"]
            tab = f.read(columns=[c for c in col.values()] + [geo])
            xy = np.concatenate([_wkb_points(c) for c in tab[geo].chunks])
            lonlat = (xy[:, 0], xy[:, 1])
        else:
            tab, lonlat = f.read(columns=list(col.values())), None
        schema = list(f.schema_arrow.names)
    else:
        with _ais_stream(path) as s:
            head = s.read(4096).split(b"\n")[0].decode("utf-8-sig").strip()
        schema = [x.strip().strip('"') for x in head.split(",")]
        col, lonlat = _pick(schema, _AIS), None
        types = {c: pa.float64() if k in ("lat", "lon") else pa.float32() for k, c in col.items()}
        types[col["mmsi"]] = pa.int64()
        types[col["t"]] = pa.timestamp("s")
        opt = dict(include_columns=list(col.values()), column_types=types, strings_can_be_null=True)
        if time_formats:
            opt["timestamp_parsers"] = time_formats
        try:
            with _ais_stream(path) as s:
                tab = pc.read_csv(s, read_options=pc.ReadOptions(block_size=1 << 24), convert_options=pc.ConvertOptions(**opt))
        except pa.ArrowInvalid:                                      # odd values: read text, turn what is no number into null
            import pandas as pd
            opt["column_types"] = {c: pa.string() for c in types}
            with _ais_stream(path) as s:
                tab = pc.read_csv(s, read_options=pc.ReadOptions(block_size=1 << 24), convert_options=pc.ConvertOptions(**opt))
            put = {}
            for k, c in col.items():
                x = tab[c].to_pandas()
                if k == "t":
                    y = pd.to_datetime(x.str.slice(0, 19).str.replace(" ", "T"), errors="coerce", format="%Y-%m-%dT%H:%M:%S")
                    put[c] = pa.array(y.fillna(pd.Timestamp(0)).to_numpy().astype("datetime64[s]"))
                else:
                    y = pd.to_numeric(x, errors="coerce")
                    put[c] = pa.array(y.fillna(0).astype("int64")) if k == "mmsi" else pa.array(y.to_numpy(np.float64), from_pandas=True)
            tab = pa.table(put)
    n_raw = tab.num_rows
    g = {}
    tcol = tab[col["t"]]
    if pa.types.is_string(tcol.type) or pa.types.is_large_string(tcol.type):
        import pyarrow.compute as pcc
        tcol = pcc.strptime(pcc.replace_substring(tcol, " ", "T"), format="%Y-%m-%dT%H:%M:%S", unit="s")
    g["t"] = tcol.cast(pa.timestamp("s"), safe=False).cast(pa.int64()).to_numpy()
    g["mmsi"] = tab[col["mmsi"]].cast(pa.int64()).to_numpy()
    for k in ("lat", "lon", "sog", "cog", "length", "draft", "vtype"):
        if k in col:
            g[k] = _np(tab[col[k]], np.float64 if k in ("lat", "lon") else np.float32)
    if lonlat is not None:
        g["lon"], g["lat"] = lonlat
    del tab
    for k in ("sog", "cog", "length", "draft", "vtype"):
        g.setdefault(k, np.full(n_raw, np.nan, np.float32))
    nan = np.float32(np.nan)
    ok = (np.abs(g["lat"]) <= 90) & (np.abs(g["lon"]) <= 180) & (g["mmsi"] > 0) & (g["t"] > 0)
    if bbox:
        ok &= (g["lon"] >= bbox[0]) & (g["lat"] >= bbox[1]) & (g["lon"] <= bbox[2]) & (g["lat"] <= bbox[3])
    if not ok.all():
        g = {k: v[ok] for k, v in g.items()}
    t0 = int(g["t"].min()) // 86400 * 86400
    span = int(g["t"].max()) - t0 + 1
    key = g["mmsi"] * span + (g["t"] - t0)
    o = np.argsort(key, kind="stable")
    key = key[o]
    o = o[np.concatenate([[True], key[1:] != key[:-1]])]
    del key
    for k in list(g):
        g[k] = g[k][o]
    del o
    g["sog"][(g["sog"] < 0) | (g["sog"] > np.float32(102.25))] = nan
    g["cog"][(g["cog"] < 0) | (g["cog"] >= 360)] = nan
    for k in ("length", "draft", "vtype"):
        g[k][g[k] <= 0] = nan
    g["info"] = dict(schema=schema, rows=int(n_raw), kept=int(len(g["t"])), vessels=int(len(np.unique(g["mmsi"]))),
                     t0=t0, t_min=int(g["t"].min()), t_max=int(g["t"].max()))
    return g


def _ais_pieces(tr, max_gap=600, max_speed_kn=60.0):
    """Indices i of consecutive reports (i, i+1) of one vessel that form a valid piece of track."""
    t, lat, lon = tr["t"], tr["lat"], tr["lon"]
    dt = np.diff(t)
    ok = (tr["mmsi"][1:] == tr["mmsi"][:-1]) & (dt > 0) & (dt <= max_gap)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.diff(lon) * np.cos(np.radians((lat[1:] + lat[:-1]) / 2))
        nm = 60.0 * np.hypot(x, np.diff(lat))
        slow = nm * 3600.0 / np.maximum(dt, 1) <= max_speed_kn
    return np.flatnonzero(ok & slow), int((ok & ~slow).sum())


def arc_cos_sin(c1, c2):
    """Range of cosine and sine over the shorter arc between two courses (degrees); NaN = unknown = [-1, 1]."""
    dlt = (c2 - c1 + 180.0) % 360.0 - 180.0
    a = np.where(dlt < 0, c1 + dlt, c1) % 360.0
    b = a + np.abs(dlt)
    ra, rb = np.radians(a), np.radians(b)
    clo, chi = np.minimum(np.cos(ra), np.cos(rb)), np.maximum(np.cos(ra), np.cos(rb))
    slo, shi = np.minimum(np.sin(ra), np.sin(rb)), np.maximum(np.sin(ra), np.sin(rb))

    def has(p):
        return ((a <= p) & (p <= b)) | ((a <= p + 360.0) & (p + 360.0 <= b))
    chi = np.where(has(0.0), 1.0, chi)
    clo = np.where(has(180.0), -1.0, clo)
    shi = np.where(has(90.0), 1.0, shi)
    slo = np.where(has(270.0), -1.0, slo)
    u = np.isnan(dlt)
    return (np.where(u, -1.0, clo), np.where(u, 1.0, chi), np.where(u, -1.0, slo), np.where(u, 1.0, shi))


def ais_piece_boxes(tr, max_gap=600, max_speed_kn=60.0, err_m=10.0, still_kn=0.5):
    """One box per pair of consecutive reports of a vessel (gap at most max_gap seconds, implied speed at most
    max_speed_kn). Nine dimensions: time, longitude and latitude (widened by err_m, the 95 percent accuracy that
    NOAA states), speed, cosine and sine of the course (unknown when both speeds are below still_kn), and the
    static attributes length, draught and ship type of the vessel."""
    i, jumps = _ais_pieces(tr, max_gap, max_speed_kn)
    j = i + 1
    b = _Build(len(i))
    t0 = tr["info"]["t0"]
    day = _dt.datetime.fromtimestamp(t0, _dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    b.add("time", f"s since {day}", tr["t"][i], tr["t"][j], offset=t0, vmin=0.0)
    la, lb = tr["lat"][i], tr["lat"][j]
    ey = err_m / 110574.0
    ex = err_m / (111320.0 * np.maximum(np.cos(np.radians(np.maximum(np.abs(la), np.abs(lb)))), 1e-6))
    b.add("lon", "deg", np.minimum(tr["lon"][i], tr["lon"][j]) - ex, np.maximum(tr["lon"][i], tr["lon"][j]) + ex,
          vmin=-180.0)
    b.add("lat", "deg", np.minimum(la, lb) - ey, np.maximum(la, lb) + ey, vmin=-90.0)
    s1, s2 = tr["sog"][i], tr["sog"][j]
    b.add("sog", "kn", np.fmin(s1, s2), np.fmax(s1, s2), vmin=0.0, null=-1.0)
    c1, c2 = tr["cog"][i].copy(), tr["cog"][j]
    c1[(np.nan_to_num(s1, nan=0.0) < still_kn) & (np.nan_to_num(s2, nan=0.0) < still_kn)] = np.nan
    clo, chi, slo, shi = arc_cos_sin(c1, c2)
    b.add("cos_course", "1", clo, chi, vmin=-1.0)
    b.add("sin_course", "1", slo, shi, vmin=-1.0)
    for k, u in (("length", "m"), ("draft", "m"), ("vtype", "AIS code")):
        x, y = tr[k][i], tr[k][j]
        b.add(k, u, np.fmin(x, y), np.fmax(x, y), vmin=0.0, null=-1.0, kind="attribute")
    return b.done("AIS-9D", dict(source="NOAA Marine Cadastre AIS", rule="consecutive reports of one vessel",
                                 max_gap_s=max_gap, max_speed_kn=max_speed_kn, err_m=err_m, still_kn=still_kn,
                                 dropped_jumps=jumps, vessels=tr["info"]["vessels"]))


def ais_window_boxes(tr, slots=8, slot_s=120, stride=1, max_gap=600, max_speed_kn=60.0, err_m=10.0):
    """Trajectory windows: for every vessel and every run of `slots` slots of slot_s seconds that the linearly
    interpolated track covers completely, one box with 1 + 2*slots dimensions: the time of the window and the
    longitude and latitude envelope inside each slot (widened by err_m)."""
    i_all, _ = _ais_pieces(tr, max_gap, max_speed_kn)
    t0 = tr["info"]["t0"]
    v_all = np.cumsum(np.concatenate([[0], tr["mmsi"][1:] != tr["mmsi"][:-1]]))[i_all] if len(tr["mmsi"]) else np.zeros(0, np.int64)
    K = int(np.ceil((tr["info"]["t_max"] - t0) / slot_s)) + slots + 1
    keys, envs = [np.zeros(0, np.int64)], [np.zeros((4, 0))]
    s = 0
    while s < len(i_all):                                            # about a million pieces at a time, whole vessels
        e = min(s + 1_000_000, len(i_all))
        e = int(np.searchsorted(v_all, v_all[e - 1], "right"))
        i, v = i_all[s:e], v_all[s:e]
        s = e
        ts, te = (tr["t"][i] - t0).astype(np.float64), (tr["t"][i + 1] - t0).astype(np.float64)
        s0 = np.floor(ts / slot_s).astype(np.int64)
        cnt = np.ceil(te / slot_s).astype(np.int64) - s0
        p = np.repeat(np.arange(len(i)), cnt)
        sl = s0[p] + np.arange(len(p)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        a, b = np.maximum(ts[p], sl * slot_s), np.minimum(te[p], (sl + 1) * slot_s)
        fa, fb = (a - ts[p]) / (te[p] - ts[p]), (b - ts[p]) / (te[p] - ts[p])
        q = i[p]
        x0, dx = tr["lon"][q], tr["lon"][q + 1] - tr["lon"][q]
        y0, dy = tr["lat"][q], tr["lat"][q + 1] - tr["lat"][q]
        xa, xb, ya, yb = x0 + dx * fa, x0 + dx * fb, y0 + dy * fa, y0 + dy * fb
        key = v[p] * K + sl
        st = np.flatnonzero(np.concatenate([[True], key[1:] != key[:-1]]))
        ok = np.add.reduceat(b - a, st) >= slot_s - 1e-6             # the slot is covered from end to end
        envs.append(np.stack([np.minimum.reduceat(np.minimum(xa, xb), st), np.maximum.reduceat(np.maximum(xa, xb), st),
                              np.minimum.reduceat(np.minimum(ya, yb), st), np.maximum.reduceat(np.maximum(ya, yb), st)])[:, ok])
        keys.append(key[st][ok])
    k, env = np.concatenate(keys), np.concatenate(envs, 1)
    if len(k) >= slots:
        w = np.flatnonzero((k[slots - 1:] - k[:len(k) - slots + 1] == slots - 1) & (k[:len(k) - slots + 1] % K % stride == 0))
    else:
        w = np.zeros(0, np.int64)
    ey = err_m / 110574.0
    bd = _Build(len(w))
    day = _dt.datetime.fromtimestamp(t0, _dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    first = (k[w] % K) * float(slot_s)
    bd.add("time", f"s since {day}", first, first + slots * slot_s, vmin=0.0)
    for r in range(slots):
        ylo, yhi = env[2][w + r], env[3][w + r]
        ex = err_m / (111320.0 * np.maximum(np.cos(np.radians(np.maximum(np.abs(ylo), np.abs(yhi)))), 1e-6))
        bd.add(f"lon{r}", "deg", env[0][w + r] - ex, env[1][w + r] + ex, vmin=-180.0)
        bd.add(f"lat{r}", "deg", ylo - ey, yhi + ey, vmin=-90.0)
    return bd.done(f"AIS-TW{2 * slots + 1}", dict(source="NOAA Marine Cadastre AIS", slots=slots, slot_s=slot_s,
                                                  stride=stride, max_gap_s=max_gap, err_m=err_m))


# 50 CFR 224.105 (eCFR, read 2026-12-23): speed over ground of 10 knots or less for vessels of 65 ft (19.8 m) or
# more. Bounding boxes (lon0, lat0, lon1, lat1) of the ten areas; where the text says "charted mean high water
# line" the western edge is our reading of the coast. Circles have a radius of 20 nautical miles.
def _circle(lat, lon, nm=20.0):
    dy = nm / 60.0
    dx = dy / float(np.cos(np.radians(abs(lat) + dy)))
    return (lon - dx, lat - dy, lon + dx, lat + dy)


def _dms(d, m, s):
    return d + m / 60.0 + s / 3600.0


SMA_ZONES = {
    "southeast": (-81.6, _dms(29, 45, 0), -_dms(80, 51, 36), _dms(31, 27, 0)),
    "midatlantic_coast": (-81.5, _dms(31, 27, 0), -_dms(77, 31, 30), 34.25),
    "new_york": _circle(_dms(40, 29, 42.2), -_dms(73, 55, 57.6)),
    "delaware_bay": _circle(_dms(38, 52, 27.4), -_dms(75, 1, 32.1)),
    "chesapeake": _circle(_dms(37, 0, 36.9), -_dms(75, 57, 50.5)),
    "morehead_city": _circle(_dms(34, 41, 32.0), -_dms(76, 40, 8.3)),
    "block_island": (-_dms(71, 51, 21.0), _dms(40, 35, 56.5), -_dms(70, 36, 44.9), _dms(41, 20, 14.1)),
    "cape_cod_bay": (-70.75, 41.70, -70.0, _dms(42, 12, 0)),
    "race_point": (-_dms(70, 30, 0), _dms(41, 40, 0), -_dms(69, 45, 0), _dms(42, 30, 0)),
    "great_south_channel": (-_dms(69, 45, 0), _dms(41, 0, 0), -_dms(67, 8, 24.0), _dms(42, 30, 0)),
}


class Queries:
    """A set of box queries. ql, qh: (m, d) float64, infinite where unconstrained; rel: (m, d) uint8 with
    0 = intersect, 1 = box inside the query interval, 2 = box covers the query interval; family: list of names."""

    def __init__(self, box):
        self.box, self.ql, self.qh, self.rel, self.family, self.tags = box, [], [], [], [], []

    def add(self, family, cons, tag=None):
        """cons: {dimension name: (low, high) or (low, high, relation)} in physical units (offset not removed);
        None = open end. An open lower end becomes the valid minimum, so that missing values never qualify."""
        d = self.box.d
        a, b, r = np.full(d, -INF), np.full(d, INF), np.zeros(d, np.uint8)
        for k, c in cons.items():
            j = self.box.index(k)
            D = self.box.dims[j]
            lo = c[0] if c[0] is not None and np.isfinite(c[0]) else None
            a[j] = (lo - D["offset"]) if lo is not None else (D["vmin"] if D["vmin"] is not None else -INF)
            b[j] = (c[1] - D["offset"]) if c[1] is not None else INF
            if D["vmin"] is not None and not (D["null"] is not None and lo is not None and lo - D["offset"] == D["null"]):
                a[j] = max(a[j], D["vmin"])
            r[j] = c[2] if len(c) > 2 else 0
        self.ql.append(a)
        self.qh.append(b)
        self.rel.append(r)
        self.family.append(family)
        self.tags.append(tag)

    def arrays(self):
        d = self.box.d
        if not self.ql:
            return np.zeros((0, d)), np.zeros((0, d)), np.zeros((0, d), np.uint8)
        return np.stack(self.ql), np.stack(self.qh), np.stack(self.rel)


def read_query_list(path, box):
    """Frozen list of real GBIF requests (gbif_queries.json.gz, written from run BOX-DATA-06) as Queries of the set gbif8.
    Returns (Queries, rows), oldest first; rows: key, created, page of the log, records delivered, equal requests.
    The taxon numbers hold only for the 27 snapshot files of that run, so the number of boxes must agree."""
    with gzip.open(path, "rt") as f:
        J = json.load(f)
    if J["boxes"] != box.n or J["dimensions"] != [D["name"] for D in box.dims]:
        raise ValueError(f"the list belongs to {J['boxes']} boxes with dimensions {J['dimensions']}")
    Q, rows = Queries(box), []
    for key, created, page, delivered, cons, m, *more in J["queries"]:
        Q.add("download_log", {k: tuple(v) for k, v in cons.items()}, key)
        rows.append(dict(key=key, created=created, page=page, delivered=delivered, equal_requests=m))
    return Q, rows


def ais_queries(box, day0, hours=range(24)):
    """Three families per zone and hour. 'speed' is the text of 50 CFR 224.105 (over 10 kn, 19.8 m or longer);
    'stopped' (cargo and tanker codes 70 to 89 at 0.5 kn or less) and 'deep' (draught 10 m or more) are ours."""
    Q = Queries(box)
    for z, (x0, y0, x1, y1) in SMA_ZONES.items():
        for h in hours:
            w = dict(time=(day0 + 3600 * h, day0 + 3600 * (h + 1)), lon=(x0, x1), lat=(y0, y1))
            Q.add("speed", dict(w, sog=(10.0, None), length=(19.8, None)), f"{z}/{h}")
            Q.add("stopped", dict(w, sog=(0.0, 0.5), vtype=(70, 89)), f"{z}/{h}")
            Q.add("deep", dict(w, draft=(10.0, None)), f"{z}/{h}")
    return Q


# ------------------------------------------------------------------------------------------------ GBIF
_GBIF = dict(lon=("decimallongitude",), lat=("decimallatitude",), unc=("coordinateuncertaintyinmeters",),
             elev=("elevation",), eacc=("elevationaccuracy",), depth=("depth",), dacc=("depthaccuracy",),
             year=("year",), month=("month",), day=("day",), country=("countrycode",), taxonkey=("taxonkey",),
             kingdom=("kingdom",), phylum=("phylum",), cls=("class",), order=("order",), family=("family",),
             genus=("genus",), species=("species",))
_RANKS = ("kingdom", "phylum", "cls", "order", "family", "genus", "species")
_EPOCH = np.datetime64("1700-01-01", "D")


def _codes(col):
    """Arrow string column -> (int64 codes, list of strings); null = -1."""
    import pyarrow as pa
    import pyarrow.compute as pc
    col = col.combine_chunks()
    if isinstance(col, pa.ChunkedArray):
        col = col.chunk(0) if col.num_chunks == 1 else pa.concat_arrays(col.chunks)
    if not pa.types.is_dictionary(col.type):
        if not (pa.types.is_string(col.type) or pa.types.is_large_string(col.type)):
            col = pc.cast(col, pa.string())
        col = pc.dictionary_encode(col)
    idx = pc.fill_null(col.indices, -1).to_numpy(zero_copy_only=False).astype(np.int64)
    val = col.dictionary.to_pylist()
    bad = [k for k, x in enumerate(val) if x is None or x == ""]
    for k in bad:
        idx[idx == k] = -1
    return idx, val


def _ymd(y, m, d):
    """First and last day (days since 1700-01-01) of a date known to the day, month or year; NaN if no year."""
    n = len(y)
    a, b = np.full(n, np.nan), np.full(n, np.nan)
    hy = ~np.isnan(y) & (y >= 1) & (y <= 9999)
    hm = hy & (m >= 1) & (m <= 12)
    hd = hm & (d >= 1) & (d <= 31)
    Y = (np.where(hy, y, 1970) - 1970).astype("int64").astype("datetime64[Y]")
    M = Y.astype("datetime64[M]") + np.where(hm, m - 1, 0).astype("int64").astype("timedelta64[M]")
    D = M.astype("datetime64[D]") + np.where(hd, d - 1, 0).astype("int64").astype("timedelta64[D]")
    one = np.timedelta64(1, "D")
    e_y = (Y + np.timedelta64(1, "Y")).astype("datetime64[D]") - one
    e_m = (M + np.timedelta64(1, "M")).astype("datetime64[D]") - one
    end = np.where(hd, D, np.where(hm, e_m, e_y))
    a[hy] = (D[hy] - _EPOCH).astype("int64")
    b[hy] = (end[hy] - _EPOCH).astype("int64")
    return a, b


class Taxa:
    """Pre-order numbers of all taxa seen: a taxon is the interval [id, last descendant]."""

    def __init__(self, paths):
        nodes = set()
        for p in paths:
            for k in range(1, len(p) + 1):
                nodes.add(p[:k])
        self.nodes = sorted(nodes)
        self.id = {p: k for k, p in enumerate(self.nodes)}
        self.key = {}

    def by_name(self, depth, name):
        """Path of the only taxon with this name at this depth (1 kingdom ... 7 species), or None."""
        if not hasattr(self, "_names"):
            self._names = {}
            for p in self.nodes:
                k = (len(p), p[-1])
                self._names[k] = None if k in self._names else p
        return self._names.get((depth, name))

    def interval(self, path):
        a = self.id[path]
        return a, bisect.bisect_right(self.nodes, path + ("\U0010ffff",)) - 1


def gbif_boxes(files, max_rows=12_000_000, with_taxon=True, verbose=None):
    """One box per occurrence record. Eight dimensions:
      lon, lat   the coordinate +/- coordinateUncertaintyInMeters (110,574 m per degree of latitude and
                 111,320 m times cos(lat) per degree of longitude; zero extent if the uncertainty is not given)
      date       first to last day that the record allows (day, month or year known), days since 1700-01-01
      month      the month, or 1 to 12 if only the year is known
      elevation, depth   value +/- accuracy in m
      uncertainty        coordinateUncertaintyInMeters itself (attribute)
      taxon      pre-order number of the taxon in the tree of the loaded records (attribute)
    Returns (BoxSet, info); info has countries {code: (lon0, lat0, lon1, lat1)} and taxa (class Taxa)."""
    import pyarrow.parquet as pq
    parts, paths_all, keymaps, countries, schema = [], {}, {}, {}, None
    n = 0
    for f in files:
        pf = pq.ParquetFile(f)
        names = pf.schema_arrow.names
        schema = schema or [f"{x.name}: {x.type}" for x in pf.schema_arrow]
        col = _pick(names, _GBIF)
        text = [col[k] for k in _RANKS + ("country", "taxonkey") if k in col]
        tab = pq.read_table(f, columns=list(col.values()), read_dictionary=[c for c in text if c in names
                            and str(pf.schema_arrow.field(c).type) in ("string", "large_string")])
        take = min(tab.num_rows, max_rows - n)
        if take < tab.num_rows:
            tab = tab.slice(0, take)
        g = {k: _np(tab[col[k]]) if k in col else np.full(take, np.nan)
             for k in ("lon", "lat", "unc", "elev", "eacc", "depth", "dacc", "year", "month", "day")}
        a = np.full((8, take), np.nan)
        b = np.full((8, take), np.nan)
        r = np.where(g["unc"] > 0, g["unc"], 0.0)
        ok = (np.abs(g["lon"]) <= 180) & (np.abs(g["lat"]) <= 90)
        dy = r / 110574.0
        top = np.abs(g["lat"]) + dy
        dx = r / (111320.0 * np.maximum(np.cos(np.radians(np.minimum(top, 90.0))), 1e-9))
        x0, x1 = g["lon"] - dx, g["lon"] + dx
        wide = (top >= 90) & (r > 0) | (x0 < -180) | (x1 > 180)     # pole or date line inside: whole circle of latitude
        a[0], b[0] = np.where(wide, -180.0, x0), np.where(wide, 180.0, x1)
        a[1], b[1] = np.maximum(g["lat"] - dy, -90.0), np.minimum(g["lat"] + dy, 90.0)
        a[0:2, ~ok] = b[0:2, ~ok] = np.nan
        a[2], b[2] = _ymd(g["year"], g["month"], g["day"])
        hm = (g["month"] >= 1) & (g["month"] <= 12)
        hy = ~np.isnan(a[2])
        a[3] = np.where(hm, g["month"], np.where(hy, 1.0, np.nan))
        b[3] = np.where(hm, g["month"], np.where(hy, 12.0, np.nan))
        for j, (v, e) in ((4, ("elev", "eacc")), (5, ("depth", "dacc"))):
            acc = np.where(g[e] > 0, g[e], 0.0)
            a[j], b[j] = g[v] - acc, g[v] + acc
        a[6] = b[6] = np.where(g["unc"] >= 0, g["unc"], np.nan)
        lo, hi = np.empty((8, take), np.float32), np.empty((8, take), np.float32)
        for j in range(8):
            lo[j], hi[j] = f32_down(a[j]), f32_up(b[j])
        del a, b, g
        code = None
        if with_taxon and all(k in col for k in _RANKS):
            code, uniq = _path_codes([_codes(tab[col[k]]) for k in _RANKS], take)
            for p in uniq:
                if p:
                    paths_all[p] = 1
            if "taxonkey" in col:
                kc, kv = _codes(tab[col["taxonkey"]])
                u, first = np.unique(kc, return_index=True)
                for c, i in zip(u.tolist(), first.tolist()):
                    if c >= 0 and uniq[code[i]]:
                        keymaps.setdefault(str(kv[c]), uniq[code[i]])
        if "country" in col:
            cc, cv = _codes(tab[col["country"]])
            sel = ok & (cc >= 0)
            for c in np.unique(cc[sel]).tolist():
                m = sel & (cc == c)
                x = [float(lo[0, m].min()), float(lo[1, m].min()), float(hi[0, m].max()), float(hi[1, m].max())]
                y = countries.get(cv[c])
                countries[cv[c]] = x if y is None else [min(x[0], y[0]), min(x[1], y[1]), max(x[2], y[2]), max(x[3], y[3])]
        parts.append((lo, hi, code, uniq if code is not None else None))
        n += take
        if verbose:
            verbose(f"  {os.path.basename(f)}: {take} records, total {n}")
        del tab
        if n >= max_rows:
            break
    taxa = Taxa(paths_all) if paths_all else None
    if taxa:
        taxa.key = {k: p for k, p in keymaps.items()}
    lo = np.empty((8, n), np.float32)
    hi = np.empty((8, n), np.float32)
    s = 0
    while parts:
        a, b, code, uniq = parts.pop(0)
        e = s + a.shape[1]
        lo[:, s:e], hi[:, s:e] = a, b
        if taxa and code is not None:
            m = np.array([taxa.id[p] if p else np.nan for p in uniq], np.float64)
            lo[7, s:e] = hi[7, s:e] = m[code]
        s = e
        del a, b, code
    dims = [dim("lon", "deg", vmin=-180.0, null=-999.0), dim("lat", "deg", vmin=-90.0, null=-999.0),
            dim("date", "day since 1700-01-01", vmin=-621000.0, null=-1e7), dim("month", "1", vmin=1.0, null=0.0),
            dim("elevation", "m", vmin=-20000.0, null=-1e6), dim("depth", "m", vmin=-20000.0, null=-1e6),
            dim("uncertainty", "m", vmin=0.0, null=-1.0, kind="attribute"),
            dim("taxon", "pre-order number", vmin=0.0, null=-1.0, kind="attribute")]
    for j in range(8):
        miss = np.isnan(lo[j]) | np.isnan(hi[j])
        lo[j, miss] = hi[j, miss] = np.float32(dims[j]["null"])
        if j in (4, 5):                                             # keep absurd values above the sentinel
            np.maximum(lo[j], np.float32(dims[j]["vmin"]), out=lo[j], where=~miss)
            np.maximum(hi[j], lo[j], out=hi[j])
    box = BoxSet("GBIF-8D", dims, lo, hi, dict(source="GBIF occurrence snapshot", rule="value +/- stated uncertainty"))
    return box, dict(schema=schema, countries=countries, taxa=taxa, rows=n)


def _path_codes(cols, n):
    """Combine rank columns into one code per row; returns (codes, list of path tuples). A path stops at the
    deepest known rank; unknown ranks above it are ''."""
    key = np.zeros(n, np.int64)
    for idx, val in cols:
        key = key * (len(val) + 1) + (idx + 1)
        _, key = np.unique(key, return_inverse=True)
        key = key.astype(np.int64)
    m = int(key.max()) + 1 if n else 0
    first = np.zeros(m, np.int64)
    first[key[::-1]] = np.arange(n - 1, -1, -1)
    out = []
    for i in first.tolist():
        p = [cols[r][1][cols[r][0][i]] if cols[r][0][i] >= 0 else "" for r in range(len(cols))]
        while p and p[-1] == "":
            p.pop()
        out.append(tuple(p))
    return key, out


_WKT = re.compile(r"(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s+(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)")
_TAXKEYS = {"TAXON_KEY", "ACCEPTED_TAXON_KEY", "KINGDOM_KEY", "PHYLUM_KEY", "CLASS_KEY", "ORDER_KEY", "FAMILY_KEY",
            "GENUS_KEY", "SPECIES_KEY"}


def _date_iv(s):
    p = re.match(r"\s*(\d{4})(?:-(\d{1,2}))?(?:-(\d{1,2}))?", str(s))
    if not p:
        return None
    y, m, d = (float(x) if x else np.nan for x in p.groups())
    a, b = _ymd(np.array([y]), np.array([m]), np.array([d]))
    return float(a[0]), float(b[0])


def gbif_query_box(pred, info, stat):
    """Conservative bounding box of a GBIF download predicate: {dimension: (low, high)}, or None if the predicate
    names a taxon or country that the loaded records do not contain. AND = intersection, OR and IN = hull,
    NOT = no constraint. Unsupported keys stay residual. stat (dict) counts keys. Values of a list that the loaded
    records do not contain are left out and counted (values_not_in_sample); the caller must first translate the taxon
    numbers of the older backbone, or such a number is taken for an absent taxon and the box may be too small."""
    taxa, countries = info["taxa"], info["countries"]

    def both(a, b):
        out = dict(a)
        for k, (x, y) in b.items():
            u, v = out.get(k, (-INF, INF))
            out[k] = (max(x, u), min(y, v))
        return out

    def hull(L):
        keys = set(L[0])
        for z in L[1:]:
            keys &= set(z)
        return {k: (min(z[k][0] for z in L), max(z[k][1] for z in L)) for k in keys}

    def leaf(key, op, val):
        stat[key] = stat.get(key, 0) + 1
        v = str(val)
        if key in _TAXKEYS:
            p = taxa.key.get(v) if taxa else None
            if p is None:
                raise KeyError("taxon")
            a, b = taxa.interval(p)
            return {"taxon": (float(a), float(b))}
        if key in ("COUNTRY", "COUNTRY_CODE"):
            c = countries.get(v.upper())
            if c is None:
                raise KeyError("country")
            return {"lon": (c[0], c[2]), "lat": (c[1], c[3])}
        if key == "HAS_COORDINATE":
            return {"lon": (-180.0, 180.0), "lat": (-90.0, 90.0)} if v.lower() == "true" else {}
        name = dict(YEAR="date", EVENT_DATE="date", MONTH="month", ELEVATION="elevation", DEPTH="depth",
                    COORDINATE_UNCERTAINTY_IN_METERS="uncertainty", DECIMAL_LATITUDE="lat",
                    DECIMAL_LONGITUDE="lon").get(key)
        if name is None:
            stat["residual"] = stat.get("residual", 0) + 1
            return {}
        parts = [x for x in re.split(r"[,/]", v)] if re.search(r"[,/]", v) else [v]
        iv = []
        for x in parts:
            if x.strip() in ("", "*"):
                iv.append(None)
            elif name == "date":
                iv.append(_date_iv(x))
            else:
                iv.append((float(x), float(x)))
        if len(iv) == 2:                                             # "a,b" is a closed range, "*" is open
            return {name: (iv[0][0] if iv[0] else -INF, iv[1][1] if iv[1] else INF)}
        if iv[0] is None:
            return {}
        a, b = iv[0]
        if op in ("greaterthanorequals", "gte"):
            return {name: (a, INF)}
        if op in ("greaterthan", "gt"):
            return {name: (b, INF)}
        if op in ("lessthanorequals", "lte"):
            return {name: (-INF, b)}
        if op in ("lessthan", "lt"):
            return {name: (-INF, a)}
        return {name: (a, b)}

    def geo(w):
        xy = np.array([(float(a), float(b)) for a, b in _WKT.findall(w)])
        stat["GEOMETRY"] = stat.get("GEOMETRY", 0) + 1
        if len(xy) == 0:
            return {}
        return {"lon": (float(xy[:, 0].min()), float(xy[:, 0].max())), "lat": (float(xy[:, 1].min()), float(xy[:, 1].max()))}

    def walk(p):
        t = p.get("type", "").lower()
        key = str(p.get("key", p.get("parameter", ""))).upper()
        if t == "and":
            out, miss = {}, None
            for q in p["predicates"]:
                out = both(out, walk(q))
            return out
        if t == "or":
            L = []
            for q in p["predicates"]:
                L.append(walk(q))
            return hull(L)
        if t == "not":
            stat["NOT"] = stat.get("NOT", 0) + 1
            return {}
        if t == "in":
            L, bad = [], 0
            for v in p["values"]:
                try:
                    L.append(leaf(key, "equals", v))
                    stat[key] -= 1
                except KeyError:
                    stat[key] -= 1
                    bad += 1
            stat[key] = stat.get(key, 0) + 1
            stat["values_not_in_sample"] = stat.get("values_not_in_sample", 0) + bad
            if not L:
                raise KeyError(key)
            return hull(L)                                           # values that no loaded record has cannot match
        if t == "within":
            return geo(p["geometry"])
        if t == "geodistance":
            stat["GEOMETRY"] = stat.get("GEOMETRY", 0) + 1
            m = re.match(r"\s*([\d.]+)\s*([a-z]*)", str(p["distance"]).lower())
            r = float(m.group(1)) * dict(km=1000.0, m=1.0, mi=1609.344).get(m.group(2) or "m", 1.0)
            la, lo = float(p["latitude"]), float(p["longitude"])
            dy = r / 110574.0
            dx = r / (111320.0 * max(float(np.cos(np.radians(min(abs(la) + dy, 90.0)))), 1e-6))
            return {"lon": (lo - dx, lo + dx), "lat": (la - dy, la + dy)}
        if t == "range":
            out = {}
            for op, v in p["value"].items():
                if v is not None:
                    out = both(out, leaf(key, op.lower(), v))
            return out
        if t in ("isnull", "isnotnull"):
            stat["NULLTEST"] = stat.get("NULLTEST", 0) + 1
            return {}
        if t in ("equals", "like", "greaterthan", "greaterthanorequals", "lessthan", "lessthanorequals"):
            return leaf(key, t, p.get("value"))
        stat["residual"] = stat.get("residual", 0) + 1
        return {}

    return walk(pred)


# ------------------------------------------------------------------------------------------------ Zarr, ERA5
class Zarr2:
    """Minimal reader of a Zarr v2 group. get(path) returns bytes, or None if the object does not exist."""

    def __init__(self, get):
        self.get, self.meta = get, {}

    def info(self, name):
        if name not in self.meta:
            z = json.loads(self.get(f"{name}/.zarray"))
            a = self.get(f"{name}/.zattrs")
            z["attrs"] = json.loads(a) if a else {}
            self.meta[name] = z
        return self.meta[name]

    def decode(self, name, raw):
        """Bytes of one chunk -> array of the full chunk shape."""
        z = self.info(name)
        dt = np.dtype(z["dtype"])
        if raw is None:
            fv = z["fill_value"]
            return np.full(z["chunks"], np.nan if fv in ("NaN", None) else fv, dt)
        if z["compressor"]:
            import numcodecs
            raw = numcodecs.get_codec(z["compressor"]).decode(raw)
        for flt in reversed(z.get("filters") or []):
            import numcodecs
            raw = numcodecs.get_codec(flt).decode(raw)
        return np.frombuffer(raw, dt).reshape(z["chunks"], order=z["order"])

    def full(self, name):
        """Small arrays (coordinates)."""
        z = self.info(name)
        out = np.empty(z["shape"], np.dtype(z["dtype"]))
        for c in np.ndindex(*[-(-s // k) for s, k in zip(z["shape"], z["chunks"])]):
            a = self.decode(name, self.get(f"{name}/" + ".".join(map(str, c))))
            sl = tuple(slice(i * k, min((i + 1) * k, s)) for i, k, s in zip(c, z["chunks"], z["shape"]))
            out[sl] = a[tuple(slice(0, s.stop - s.start) for s in sl)]
        return out


def _block_minmax(A, bt, by, bx):
    """A: (..., T, Y, X) with sizes divisible by the block; NaN ignored; all-NaN blocks give NaN."""
    T, Y, X = A.shape[-3:]
    B = A.reshape(A.shape[:-3] + (T // bt, bt, Y // by, by, X // bx, bx))
    lo = np.fmin.reduce(np.fmin.reduce(np.fmin.reduce(B, axis=-1), axis=-2), axis=-3)
    hi = np.fmax.reduce(np.fmax.reduce(np.fmax.reduce(B, axis=-1), axis=-2), axis=-3)
    return lo, hi


def rel_humidity(t_k, td_k):
    """Relative humidity in percent from temperature and dew point in K (Magnus form, Alduchov and Eskridge 1996)."""
    t, td = t_k - np.float32(273.15), td_k - np.float32(273.15)
    return np.float32(100.0) * np.exp(np.float32(17.625) * (td / (np.float32(243.04) + td) - t / (np.float32(243.04) + t)))


def era5_boxes(store, variables, t_start, t_stop, block=(4, 4, 4), derive_rh=True, fetch_many=None, verbose=None):
    """Zone map of a climate array: one box per block of (time steps, latitudes, longitudes). block may also be a list
    of blocks with the same number of time steps; then the data are read once and a list of box sets comes back.
    Dimensions: time (hours since the start), lat, lon (degrees, first to last grid point of the block) and the
    minimum and maximum of every variable in the block; missing (for example sea-surface temperature on land) = null.
    A variable may be 'name' or 'name@level' for arrays with a level axis ('name@*' = all levels, each chunk read
    once; then t_start must lie on a chunk border). t_start, t_stop: indices of time steps
    (stop exclusive), a multiple of the block. A last latitude row that does not fill a block is dropped.
    fetch_many(list of paths) -> list of bytes lets the caller download in parallel and hash."""
    blocks = block if isinstance(block, list) else [block]
    if any((t_stop - t_start) % b[0] for b in blocks):
        raise ValueError("time range is not a multiple of the block")
    fetch_many = fetch_many or (lambda P: [store.get(p) for p in P])
    lat, lon = store.full("latitude").astype(np.float64), store.full("longitude").astype(np.float64)
    order = np.argsort(lat)
    lat_s = lat[order]
    res, units, keep = [{} for _ in blocks], {}, {}

    def reduce_all(v, A):
        for r, (bt, by, bx) in zip(res, blocks):
            r[v] = _block_minmax(A[:, :len(lat) // by * by, :len(lon) // bx * bx], bt, by, bx)
    level = store.full("level").tolist() if any("@" in v for v in variables) else []

    def cube(name, lev):
        """(T, Y, X) of the time range, latitude ascending."""
        z = store.info(name)
        ax = z["attrs"]["_ARRAY_DIMENSIONS"]
        it, iy, ix = ax.index("time"), ax.index("latitude"), ax.index("longitude")
        ct = z["chunks"][it]
        c0, c1 = t_start // ct, -(-t_stop // ct)
        idx = []
        others = [range(-(-s // k)) for s, k in zip(z["shape"], z["chunks"])]
        others[it] = range(c0, c1)
        if lev is not None:
            il = ax.index("level")
            p = level.index(lev)
            others[il] = [p // z["chunks"][il]]
        grid = np.array(np.meshgrid(*others, indexing="ij")).reshape(len(ax), -1).T
        raws = fetch_many([f"{name}/" + ".".join(map(str, g)) for g in grid.tolist()])
        out = np.full((t_stop - t_start, len(lat), len(lon)), np.nan, np.float32)
        for g, raw in zip(grid.tolist(), raws):
            a = store.decode(name, raw)
            if lev is not None:
                a = np.take(a, p % z["chunks"][il], axis=il)
                rest = [k for k in range(len(ax)) if k != il]
            else:
                rest = list(range(len(ax)))
            a = np.transpose(a, [rest.index(it), rest.index(iy), rest.index(ix)])
            s = [g[k] * z["chunks"][k] for k in (it, iy, ix)]
            t0, t1 = max(s[0], t_start), min(s[0] + a.shape[0], t_stop)
            y1, x1 = min(s[1] + a.shape[1], len(lat)), min(s[2] + a.shape[2], len(lon))
            out[t0 - t_start:t1 - t_start, s[1]:y1, s[2]:x1] = a[t0 - s[0]:t1 - s[0], :y1 - s[1], :x1 - s[2]]
        return out[:, order]

    def stack(name):
        """All levels of a variable, chunk by chunk, so that memory stays small."""
        z = store.info(name)
        ax = z["attrs"]["_ARRAY_DIMENSIONS"]
        it, il, iy, ix = (ax.index(a) for a in ("time", "level", "latitude", "longitude"))
        ct = z["chunks"][it]
        if t_start % ct or any(ct % b[0] for b in blocks) or [z["chunks"][k] for k in (il, iy, ix)] != [len(level), len(lat), len(lon)]:
            raise ValueError(f"{name}: chunks do not fit the blocks")
        out = [tuple(np.full((len(level), (t_stop - t_start) // bt, len(lat) // by, len(lon) // bx), np.nan, np.float32) for _ in (0, 1)) for bt, by, bx in blocks]
        C = list(range(t_start // ct, -(-t_stop // ct)))
        for s in range(0, len(C), 32):
            for c, raw in zip(C[s:s + 32], fetch_many([f"{name}/" + ".".join(str(c if k == it else 0) for k in range(4)) for c in C[s:s + 32]])):
                a = np.transpose(store.decode(name, raw), [il, it, iy, ix])[:, :t_stop - c * ct, order]
                t = c * ct - t_start
                for (lo, hi), (bt, by, bx) in zip(out, blocks):
                    x, y = _block_minmax(a[:, :, :len(lat) // by * by, :len(lon) // bx * bx], bt, by, bx)
                    lo[:, t // bt:t // bt + x.shape[1]], hi[:, t // bt:t // bt + x.shape[1]] = x, y
        for q, p in enumerate(level):
            v = f"{name}@{int(p)}"
            units[v] = str(z["attrs"].get("units", ""))
            for r, (lo, hi) in zip(res, out):
                r[v] = (lo[q], hi[q])

    for v in variables:
        name, _, lev = v.partition("@")
        if lev == "*":
            stack(name)
            if verbose:
                verbose(f"  {v} [{store.info(name)['attrs'].get('units', '')}] done")
            continue
        A = cube(name, int(lev) if lev else None)
        units[v] = str(store.info(name)["attrs"].get("units", ""))
        reduce_all(v, A)
        if derive_rh and v in ("2m_temperature", "2m_dewpoint_temperature"):
            keep[v] = A
            if len(keep) == 2:
                rh = rel_humidity(keep["2m_temperature"], keep["2m_dewpoint_temperature"]).astype(np.float32)
                reduce_all("rh2m", rh)
                del rh
                units["rh2m"] = "% (derived)"
                keep = {}
        if verbose:
            verbose(f"  {v} [{units[v]}] done")
        del A
    done = []
    for r, (bt, by, bx) in zip(res, blocks):
        shape = ((t_stop - t_start) // bt, len(lat) // by, len(lon) // bx)
        N = int(np.prod(shape))
        b = _Build(N)
        I = np.unravel_index(np.arange(N), shape)
        hrs = 6.0
        b.add("time", "h since the first step", I[0] * bt * hrs, (I[0] * bt + bt - 1) * hrs, vmin=0.0)
        b.add("lat", "deg", lat_s[I[1] * by], lat_s[I[1] * by + by - 1], vmin=-90.0)
        b.add("lon", "deg east", lon[I[2] * bx], lon[I[2] * bx + bx - 1], vmin=0.0)
        del I
        for v in list(r):
            a, c = (x.ravel().astype(np.float64) for x in r.pop(v))
            m = np.isnan(a)
            if m.any():
                f = a[~m]
                low, rng = (float(f.min()), float(max(c[~m].max() - f.min(), 1.0))) if len(f) else (0.0, 1.0)
                b.add(v, units[v], a, c, vmin=low, null=float(np.float32(low - rng)))
            else:
                b.add(v, units[v], a, c, vmin=float(a.min()))
        done.append(b.done(f"ERA5-{len(b.dims)}D", dict(source="WeatherBench 2 ERA5", block=[bt, by, bx], shape=list(shape), t_start=t_start,
                                                        t_stop=t_stop, dropped_latitude_rows=len(lat) - shape[1] * by)))
    return done if isinstance(block, list) else done[0]


# Event definitions with a published threshold (page read on 2026-12-23): {name: ({dimension: (low, high[, 1])}, source)}.
# WeatherBench 2 integrates the vapour transport over pressure in hPa (class IntegratedWaterTransport of its
# derived_variables.py), so the stored number is the transport in kg/m/s divided by 100: 250 is stored as 2.5.
_KN, _MPH = 0.514444, 0.44704
ERA5_EVENTS = {
    "red_flag": ({"rh2m": (None, 15.0), "10m_wind_speed": (25 * _MPH, None)}, "weather.gov/gjt/firewxcriteria"),
    "gale": ({"10m_wind_speed": (34 * _KN, 47 * _KN)}, "weather.gov/gyx/Warning_Criteria"),
    "storm": ({"10m_wind_speed": (48 * _KN, 63 * _KN)}, "weather.gov/gyx/Warning_Criteria"),
    "blizzard_wind_snow": ({"10m_wind_speed": (35 * _MPH, None), "2m_temperature": (None, 273.15),
                            "total_precipitation_24hr": (0.001, None)}, "wind limit of weather.gov/gyx; snow proxy ours"),
    "frost_day_FD": ({"2m_temperature": (None, 273.15)}, "ETCCDI FD: daily minimum below 0 C"),
    "summer_day_SU": ({"2m_temperature": (298.15, None)}, "ETCCDI SU: daily maximum above 25 C"),
    "tropical_night_TR": ({"2m_temperature": (293.15, None, 1)}, "ETCCDI TR: daily minimum above 20 C"),
    "icing_day_ID": ({"2m_temperature": (None, 273.15, 1)}, "ETCCDI ID: daily maximum below 0 C"),
    "heavy_rain_R20": ({"total_precipitation_24hr": (0.020, None)}, "ETCCDI R20mm"),
    "atm_river_cat1": ({"integrated_vapor_transport": (2.5, None)}, "Ralph et al. 2019, USGS page"),
    "atm_river_cat3": ({"integrated_vapor_transport": (7.5, None)}, "Ralph et al. 2019, USGS page"),
    "red_flag_1000hPa": ({"relative_humidity@1000": (None, 0.15), "10m_wind_speed": (25 * _MPH, None)}, "limits of weather.gov/gjt/firewxcriteria; humidity at 1000 hPa in place of the surface"),
    "icing_expected_700hPa": ({"temperature@700": (258.15, 271.15), "relative_humidity@700": (0.87, None)}, "NOAA Technical Memorandum OAR GSD-58, 2016, section 3.4: -15 to -2 C, above 87 percent"),
    "icing_possible_500hPa": ({"temperature@500": (248.15, 273.15), "relative_humidity@500": (0.50, None)}, "same memorandum: -25 to 0 C, above 50 percent"),
    "jet_stream_250hPa": ({"wind_speed@250": (50 * _KN, None)}, "AMS Glossary of Meteorology: 50 knots or more"),
    "warm_sea": ({"sea_surface_temperature": (299.82, None)}, "80 F, AOML hurricane FAQ"),
    "sea_ice": ({"sea_ice_cover": (0.15, None)}, "NSIDC 15 percent"),
}


def ipcc_regions(text):
    """Bounding boxes of the IPCC AR6 reference regions from the CSV of the ATLAS repository: {acronym: list of
    (lon0, lat0, lon1, lat1) with longitudes 0 to 360 and lon0 < lon1}."""
    out = {}
    for line in text.splitlines()[1:]:
        c = line.split(",")
        v = [tuple(map(float, x.split("|"))) for x in c[4:] if "|" in x]
        if not v:
            continue
        x0, x1, y0, y1 = min(a for a, _ in v), max(a for a, _ in v), min(b for _, b in v), max(b for _, b in v)
        L = [(x0, x1)] if x0 >= 0 else [(x0 + 360, x1 + 360)] if x1 <= 0 else [(x0 + 360, 360.0), (0.0, x1)]
        for a, b in L:
            out.setdefault(c[3].strip().rstrip("*"), []).append((a, y0, b, y1))
    return out


def era5_queries(box, regions, window_h=24 * 30):
    """Every event x every region part x every window of window_h hours (default 30 days)."""
    Q = Queries(box)
    names = {x["name"] for x in box.dims}
    T = float(box.hi[box.index("time")].max())
    for ev, (cons, _) in ERA5_EVENTS.items():
        if not set(cons) <= names:
            continue
        for r, parts in regions.items():
            for k, (x0, y0, x1, y1) in enumerate(parts):
                s = 0.0
                while s <= T:
                    c = dict(cons, time=(s, s + window_h - 1), lon=(x0, x1), lat=(y0, y1))
                    Q.add(ev, c, f"{r}.{k}/{int(s)}")
                    s += window_h
    return Q


# ------------------------------------------------------------------------------------------------ zone maps
def http_footer(url, get_range):
    """Parquet footer of a remote file as bytes that pyarrow opens as a file, and the size of the remote file.
    get_range(url, start or None, length) -> (bytes, total size); start None = the last `length` bytes."""
    tail, total = get_range(url, None, 65536)
    if tail[-4:] != b"PAR1":
        raise ValueError("no Parquet footer")
    m = struct.unpack("<I", tail[-8:-4])[0]
    if m + 8 > len(tail):
        tail, total = get_range(url, total - m - 8, m + 8)
    return b"PAR1" + tail[-(m + 8):], total


def _stat_num(x):
    if x is None:
        return None
    if isinstance(x, (bool, int, float, np.integer, np.floating)):
        return float(x)
    if isinstance(x, _dt.datetime):
        return x.replace(tzinfo=x.tzinfo or _dt.timezone.utc).timestamp()
    if isinstance(x, _dt.date):
        return float((x - _dt.date(1970, 1, 1)).days)
    if isinstance(x, _dt.time):
        return x.hour * 3600 + x.minute * 60 + x.second + x.microsecond / 1e6
    try:
        return float(x)                                              # Decimal
    except (TypeError, ValueError):
        return None


def footer_boxes(metadatas, name="ZONE", columns=None, verbose=None):
    """One box per row group from Parquet metadata (a list of FileMetaData, all with the same schema). Dimensions:
    the numeric, date and time columns that carry statistics. Row groups without statistics for a column get the
    whole range of the column; columns that are null in the whole row group get the sentinel."""
    md = metadatas[0]
    cols = []
    for j in range(md.num_columns):
        c = md.schema.column(j)
        phys, logi = c.physical_type, str(c.logical_type)
        if phys in ("INT32", "INT64", "FLOAT", "DOUBLE", "BOOLEAN", "INT96") and "String" not in logi and c.max_repetition_level == 0:
            if columns is None or c.path in columns:
                cols.append((j, c.path))
    R = sum(m.num_row_groups for m in metadatas)
    lo, hi = np.full((len(cols), R), np.nan), np.full((len(cols), R), np.nan)
    state = np.zeros((len(cols), R), np.uint8)                       # 0 no statistics, 1 range, 2 all null
    rows = np.zeros(R, np.int64)
    r = 0
    for m in metadatas:
        same = all(m.schema.column(j).path == p for j, p in cols) if m is not md else True
        where = None if same else {m.schema.column(j).path: j for j in range(m.num_columns)}
        for g in range(m.num_row_groups):
            rg = m.row_group(g)
            rows[r] = rg.num_rows
            for k, (j, p) in enumerate(cols):
                jj = j if same else where.get(p)
                if jj is None:
                    continue
                s = rg.column(jj).statistics
                if s is None:
                    continue
                if s.has_min_max:
                    a, b = _stat_num(s.min), _stat_num(s.max)
                    if a is not None and b is not None and a == a and b == b and a <= b:
                        lo[k, r], hi[k, r], state[k, r] = a, b, 1
                elif s.has_null_count and s.null_count == rg.num_rows:
                    state[k, r] = 2
            r += 1
            if verbose and r % 5000 == 0:
                verbose(f"  {r} of {R} row groups")
    use = [k for k in range(len(cols)) if (state[k] == 1).any()]
    b = _Build(R)
    for k in use:
        ok = state[k] == 1
        a0, b0 = float(lo[k, ok].min()), float(hi[k, ok].max())
        off = a0 if abs(a0) > 1e6 else 0.0                           # keep float32 resolution for keys and times
        l, h = np.where(state[k] == 0, a0, lo[k]), np.where(state[k] == 0, b0, hi[k])
        l[state[k] == 2] = np.nan
        rng = max(b0 - a0, 1.0)
        b.add(cols[k][1], "", l, h, offset=off, vmin=float(f32_down(a0 - off)),
              null=float(np.float32(a0 - off - rng)) if (state[k] == 2).any() else None)
    stat = {cols[k][1]: dict(no_stats=int((state[k] == 0).sum()), all_null=int((state[k] == 2).sum())) for k in use}
    return b.done(name, dict(source="Parquet footers", files=len(metadatas), rows=int(rows.sum()),
                             rows_per_group=[int(x) for x in np.quantile(rows, [0, 0.5, 1])], columns_total=md.num_columns,
                             columns_with_statistics=len(use), incomplete={k: v for k, v in stat.items() if v["no_stats"] or v["all_null"]}))


def zone_boxes(columns, block, name="ZONE", offsets=None):
    """Zone map of a table in its stored order: one box per `block` consecutive rows, minimum and maximum of every
    column. columns: {name: 1-D array}; NaN = null and is ignored (a zone of nulls gets the sentinel)."""
    n = len(next(iter(columns.values())))
    st = np.arange(0, n, block)
    b = _Build(len(st))
    for k, x in columns.items():
        x = np.asarray(x)
        if x.dtype.kind in "iub":
            lo, hi = np.minimum.reduceat(x, st).astype(np.float64), np.maximum.reduceat(x, st).astype(np.float64)
        else:
            lo, hi = np.fmin.reduceat(x, st).astype(np.float64), np.fmax.reduceat(x, st).astype(np.float64)
        ok = ~np.isnan(lo)
        a0, b0 = (float(lo[ok].min()), float(hi[ok].max())) if ok.any() else (0.0, 0.0)
        off = (offsets or {}).get(k, a0 if abs(a0) > 1e6 else 0.0)
        b.add(k, "", lo, hi, offset=off, vmin=float(f32_down(a0 - off)),
              null=None if ok.all() else float(np.float32(a0 - off - max(b0 - a0, 1.0))))
    return b.done(name, dict(source="blocks of a table", block=block, rows=n))


# NEOWISE: constraints that the Explanatory Supplement, section 2.3, recommends (page read on 2026-12-23).
NEOWISE_CUTS = {"qual_frame": (1, None), "qi_fact": (0.5, None), "saa_sep": (1e-3, None), "w1rchi2": (None, 2.0)}


def neowise_queries(box, m=200, seed=7):
    """Boxes on the sky at random positions (uniform on the sphere) with the recommended quality cuts.
    cone3as: 3 arcsec around a position; field1deg: 1 degree with w1mpro < 15; moving: 10 degrees, 30 days,
    possible solar-system objects (sso_flg = 1); quality: the quality cuts alone. Sizes and dates are ours."""
    rng = np.random.default_rng(seed)
    names = {x["name"] for x in box.dims}
    Q = Queries(box)
    cuts = {k: v for k, v in NEOWISE_CUTS.items() if k in names}
    tj = box.index("mjd") if "mjd" in names else None
    if tj is not None:
        o = box.dims[tj]["offset"]
        t0, t1 = float(box.lo[tj][box.lo[tj] >= box.dims[tj]["vmin"]].min()) + o, float(box.hi[tj].max()) + o
    ra, dec = rng.uniform(0, 360, m), np.degrees(np.arcsin(rng.uniform(-1, 1, m)))
    for k in range(m):
        def sky(r):
            dx = min(r / max(np.cos(np.radians(min(abs(dec[k]) + r, 89.999))), 1e-6), 180.0)
            return dict(ra=(max(ra[k] - dx, 0.0), min(ra[k] + dx, 360.0)), dec=(dec[k] - r, dec[k] + r))
        Q.add("cone3as", dict(sky(3 / 3600.0), **cuts))
        Q.add("field1deg", dict(sky(0.5), w1mpro=(None, 15.0), **cuts))
        if tj is not None:
            s = rng.uniform(t0, max(t1 - 30, t0))
            Q.add("moving", dict(sky(5.0), mjd=(s, s + 30), sso_flg=(1, 1)))
    Q.add("quality", dict(cuts))
    return Q


# ------------------------------------------------------------------------------------------------ published point sets
# Column order and query templates of the genomic benchmark GMRQB (Sprenger, Schaefer and Leser, arXiv 1801.03644), taken from
# src/data/generators/genome_generator.cpp of github.com/pholanda/MultidimensionalAdaptiveIndexing (read on 2026-12-23).
GMRQB_DIMS = ["sample_id", "population", "gender", "family_id", "relationship", "chromosome", "position", "mutation_id", "qual", "depth",
              "allele_freq", "allele_count", "filter", "ref_base", "alt_base", "variant_type", "ancestral_allele", "genotype", "reference_genome"]
_SAME, _HALF = ("gender", "population", "relationship"), ("family_id", "mutation_id")
GMRQB_TEMPLATES = {1: (), 2: ("qual", "depth", "allele_freq"), 3: _SAME[:1], 4: _SAME[:2], 5: _SAME, 6: _SAME + _HALF[:1], 7: _SAME + _HALF,
                   8: tuple(x for x in GMRQB_DIMS if x not in ("chromosome", "position"))}


def read_numbers(path, columns, sep=" ", header=False, max_rows=None):
    """Text table of numbers -> float64 array (len(columns), rows). columns: positions of the wanted columns."""
    import pyarrow as pa
    import pyarrow.csv as pc
    with open(path, "rb") as f:
        k = len(f.readline().rstrip(b"\r\n").split(sep.encode()))      # a blank at the end of a line gives one empty column
    names = [f"c{i}" for i in range(k)]
    want = [names[i] for i in columns]
    rd = pc.open_csv(path, read_options=pc.ReadOptions(column_names=names, skip_rows=int(header), block_size=1 << 24),
                     parse_options=pc.ParseOptions(delimiter=sep),
                     convert_options=pc.ConvertOptions(column_types={c: pa.float64() for c in want}, include_columns=want))
    out, n = [], 0
    for b in rd:
        A = np.stack([b.column(i).to_numpy(zero_copy_only=False) for i in range(len(want))])
        out.append(A if max_rows is None else A[:, :max_rows - n])
        n += out[-1].shape[1]
        if max_rows is not None and n >= max_rows:
            break
    return np.concatenate(out, axis=1)


def gmrqb_boxes(X, block=128, order="file"):
    """Zone boxes over the points of GMRQB: minimum and maximum of the 19 attributes over `block` consecutive rows, in the order
    of the file or sorted by position and sample. Text attributes are hash values, so their order has no meaning."""
    if order == "position":
        X = X[:, np.lexsort((X[0], X[6]))]
    B = zone_boxes({k: X[j] for j, k in enumerate(GMRQB_DIMS)}, block, f"GMRQB-19D-{order}{block}")
    B.meta["order"] = order
    return B


def gmrqb_queries(box, X, genes, m=100, seed=20):
    """The eight templates with values drawn by us, m queries each; read_gmrqb_queries gives the published ones. genes: list of
    (start, end) of genes inside the loaded rows (the first 10 million rows end at position 18.8 million). Every query limits the
    chromosome and a gene region (100,000 before to 200,000 bases after); the other values come from a random row, as in the
    source: equal for text, 0.5 to 1.5 times the value for numbers, value to value + 0.3 for the allele frequency."""
    rng, Q = np.random.default_rng(seed), Queries(box)
    half = ("family_id", "mutation_id", "qual", "depth", "allele_count")
    for t, names in GMRQB_TEMPLATES.items():
        for i in range(m):
            a, b = genes[int(rng.integers(len(genes)))]
            r = X[:, int(rng.integers(X.shape[1]))]
            q = dict(chromosome=(22.0, 22.0), position=(a - 1e5, b + 2e5))
            for k in names:
                v = float(r[GMRQB_DIMS.index(k)])
                q[k] = tuple(sorted((0.5 * v, 1.5 * v))) if k in half else (v, v + 0.3) if k == "allele_freq" else (v, v)
            Q.add(f"template{t}", q)
    return Q


def read_gmrqb_queries(path, box, family):
    """One published query file of GMRQB (gmrqb-query1.queries and so on in the archive, layout read on 2026-12-23): two lines
    per query, first the 19 lows, then the 19 highs; "min" and "max" mean no limit. Any other layout is refused."""
    L = [x.split() for x in open(path) if x.strip()]
    for i, t in enumerate(L):
        if len(t) != 19 or ("max" if i % 2 == 0 else "min") in t or float(t[5]) != 22:
            raise ValueError(f"{path}, line {i + 1}: unknown layout with {len(t)} values: {' '.join(t)[:160]!r}")
    if len(L) % 2 or not L:
        raise ValueError(f"{path}: {len(L)} lines, not two per query")
    Q = Queries(box)
    for i in range(0, len(L), 2):
        q = {}
        for k, a, b in zip(GMRQB_DIMS, L[i], L[i + 1]):
            a, b = None if a == "min" else float(a), None if b == "max" else float(b)
            if a is not None and b is not None and a > b:
                raise ValueError(f"{path}, line {i + 1}: low above high for {k}")
            if a is not None or b is not None:
                q[k] = (a, b)
        Q.add(family, q)
    return Q


def sky2d_queries(box, R):
    """Distinct rows of the published list (low and high of ra, low and high of dec) as Queries; returns (Queries, multiplicity)."""
    U, c = np.unique(R.T, axis=0, return_counts=True)
    Q = Queries(box)
    for a, b, u, v in U:
        Q.add("skyserver_log", dict(ra=(a, b), dec=(u, v)))
    return Q, c


# ------------------------------------------------------------------------------------------------ further sets
_FLOW = [("fwd_pkt_len", "B", "fwdpktlenmin", "fwdpktlenmax"), ("bwd_pkt_len", "B", "bwdpktlenmin", "bwdpktlenmax"),
         ("pkt_len", "B", "pktlenmin", "pktlenmax"), ("flow_iat", "us", "flowiatmin", "flowiatmax"),
         ("fwd_iat", "us", "fwdiatmin", "fwdiatmax"), ("bwd_iat", "us", "bwdiatmin", "bwdiatmax"),
         ("active", "us", "activemin", "activemax"), ("idle", "us", "idlemin", "idlemax")]
_FLOWP = [("dst_port", "1", "dstport"), ("protocol", "IANA", "protocol"), ("fwd_pkts", "1", "totfwdpkts"),
          ("bwd_pkts", "1", "totbwdpkts"), ("fwd_bytes", "B", "totlenfwdpkts"), ("bwd_bytes", "B", "totlenbwdpkts")]


def flow_boxes(path, t0=None):
    """CSE-CIC-IDS2018: one box per flow. Nine true intervals (time from start to start + duration; packet lengths
    and inter-arrival, active and idle times from their minimum to their maximum) and six attributes."""
    import pyarrow as pa
    import pyarrow.csv as pc
    with open(path, "rb") as f:
        data = f.read()
    head = data[:data.index(b"\n") + 1]
    data = head + data[len(head):].replace(head, b"").replace(head.rstrip(b"\r\n") + b"\n", b"")   # repeated header lines
    names = [x.strip() for x in head.decode("utf-8-sig").strip().split(",")]
    have = {_norm(x): x for x in names}
    num = [have[x] for q in _FLOW for x in q[2:]] + [have[q[2]] for q in _FLOWP] + [have["flowduration"]]
    types = {c: pa.float64() for c in num}
    types[have["timestamp"]] = pa.timestamp("s")
    tab = pc.read_csv(pa.BufferReader(data), read_options=pc.ReadOptions(block_size=1 << 24),
                      convert_options=pc.ConvertOptions(include_columns=list(types), column_types=types,
                                                        timestamp_parsers=["%d/%m/%Y %H:%M:%S", pc.ISO8601]))
    del data
    t = tab[have["timestamp"]].cast(pa.int64()).to_numpy().astype(np.float64)
    dur = _np(tab[have["flowduration"]])
    ok = (dur >= 0) & (t > 1.4e9)
    t0 = float(np.floor(t[ok].min() / 86400) * 86400) if t0 is None else float(t0)
    b = _Build(int(ok.sum()))
    b.add("time", "s", t[ok], t[ok] + dur[ok] / 1e6, offset=t0, vmin=0.0)
    for k, u, x, y in _FLOW:
        a, c = _np(tab[have[x]])[ok], _np(tab[have[y]])[ok]
        b.add(k, u, np.minimum(a, c), np.maximum(a, c), vmin=0.0, null=-1e9)
    for k, u, x in _FLOWP:
        b.add(k, u, _np(tab[have[x]])[ok], vmin=0.0, null=-1.0, kind="attribute")
    return b.done("FLOW-15D", dict(source="CSE-CIC-IDS2018", rows=tab.num_rows, dropped=int((~ok).sum()), t0=t0))


def gaia_boxes(tab, k=3.0):
    """Gaia DR3 table (Arrow) -> 9-D boxes value +/- k standard errors: ra, dec (deg), parallax (mas), proper motions
    (mas/yr), radial velocity (km/s), G, BP and RP magnitudes (error = 1.0857 / flux_over_error)."""
    n = tab.num_rows
    c = {x: _np(tab[x]) for x in tab.column_names}
    b = _Build(n)
    cosd = np.maximum(np.cos(np.radians(c["dec"])), 1e-6)
    b.add("ra", "deg", c["ra"] - k * c["ra_error"] / 3.6e6 / cosd, c["ra"] + k * c["ra_error"] / 3.6e6 / cosd, vmin=-1.0)
    b.add("dec", "deg", c["dec"] - k * c["dec_error"] / 3.6e6, c["dec"] + k * c["dec_error"] / 3.6e6, vmin=-91.0)
    for v, u in (("parallax", "mas"), ("pmra", "mas/yr"), ("pmdec", "mas/yr"), ("radial_velocity", "km/s")):
        e = c[v + "_error"]
        b.add(v, u, c[v] - k * e, c[v] + k * e, vmin=-1e5, null=-1e6)
    for v in ("g", "bp", "rp"):
        e = 1.0857362 / c[f"phot_{v}_mean_flux_over_error"]
        b.add(f"mag_{v}", "mag", c[f"phot_{v}_mean_mag"] - k * e, c[f"phot_{v}_mean_mag"] + k * e, vmin=-1e4, null=-1e5)
    return b.done("GAIA-9D", dict(source="Gaia DR3", k_sigma=k))


def cluster_windows(lines, k=3.0):
    """Query windows of open clusters from clusters.dat of Hunt and Reffert (2023, CDS J/A+A/673/A114): list of
    {dimension: (low, high)}: position +/- total radius, proper motions and parallax +/- k standard deviations."""
    out = []
    for s in lines:
        try:
            ra, de = float(s[312:324]), float(s[325:337])
            r = float(s[399:410])
            pr, sr, pd, sd, px, sx = (float(s[a:b]) for a, b in ((467, 480), (481, 492), (504, 516), (517, 528), (540, 552), (553, 564)))
        except ValueError:
            continue
        dx = r / max(np.cos(np.radians(min(abs(de) + r, 89.9))), 1e-6)
        out.append(dict(ra=(ra - dx, ra + dx), dec=(de - r, de + r), parallax=(px - k * sx, px + k * sx),
                        pmra=(pr - k * sr, pr + k * sr), pmdec=(pd - k * sd, pd + k * sd)))
    return out


def cluster_table(text, k=3.0):
    """The same windows from a CSV or TSV answer of VizieR (columns found by name): RA_ICRS or RAdeg, DE_ICRS or DEdeg,
    rTot, pmRA, s_pmRA, pmDE, s_pmDE, Plx, s_Plx."""
    import csv
    L_ = [x for x in text.splitlines() if x and not x.startswith("#")]
    R = list(csv.reader(L_, delimiter="\t" if "\t" in L_[0] else ","))
    col = _pick(R[0], dict(ra=("raicrs", "radeg"), de=("deicrs", "dedeg"), r=("rtot",), pr=("pmra",), sr=("spmra",), pd=("pmde",), sd=("spmde",), px=("plx",), sx=("splx",)))
    at = {a: R[0].index(b) for a, b in col.items()}
    out = []
    for x in R[1:]:
        try:
            v = {a: float(x[i]) for a, i in at.items()}
        except (ValueError, IndexError):
            continue
        dx = v["r"] / max(np.cos(np.radians(min(abs(v["de"]) + v["r"], 89.9))), 1e-6)
        out.append(dict(ra=(v["ra"] - dx, v["ra"] + dx), dec=(v["de"] - v["r"], v["de"] + v["r"]), parallax=(v["px"] - k * v["sx"], v["px"] + k * v["sx"]),
                        pmra=(v["pr"] - k * v["sr"], v["pr"] + k * v["sr"]), pmdec=(v["pd"] - k * v["sd"], v["pd"] + k * v["sd"])))
    return out


_CS = [b" %s=" % k for k in (b"created_at", b"closed_at", b"min_lat", b"min_lon", b"max_lat", b"max_lon", b"num_changes", b"comments_count")]


def changeset_boxes(path, max_n=10_000_000, chunk=1 << 23):
    """OpenStreetMap changesets -> 5-D boxes: lon, lat, time (created to closed), number of changes, number of
    comments. Reads a complete or truncated .osm.bz2 file from the start (oldest changesets first). Changesets
    without a bounding box, open ones and the few whose stored minimum exceeds the maximum are left out."""
    dec, rest, out, n = bz2.BZ2Decompressor(), b"", [], 0
    seen = bad = 0
    with open(path, "rb") as f:
        last = False
        while n < max_n and not last:
            raw = f.read(chunk)
            last = not raw
            txt = [b"\n"] if last and rest.endswith(b">") else []     # a complete last line without a line end
            while raw:
                txt.append(dec.decompress(raw))
                raw = dec.unused_data
                if dec.eof:
                    dec = bz2.BZ2Decompressor()
                else:
                    break
            lines = (rest + b"".join(txt)).split(b"\n")
            rest = lines.pop()
            V = [[] for _ in _CS]
            for s in lines:
                if b"<changeset " not in s:
                    continue
                seen += 1
                if b' min_lat="' not in s or b' closed_at="' not in s:
                    continue
                q = s.split(b'"')
                d = dict(zip(q[0::2], q[1::2]))
                for k, L_ in zip(_CS, V):
                    L_.append(d.get(k, b"0"))
            if not V[0]:
                continue
            A = np.empty((8, len(V[0])))
            for j in range(8):
                x = np.array([t[:19] for t in V[j]] if j < 2 else V[j])
                A[j] = x.astype("datetime64[s]").astype(np.int64) if j < 2 else x.astype(np.float64)
            ok = (A[3] <= A[5]) & (A[2] <= A[4]) & (A[0] <= A[1]) & (np.abs(A[3:6:2]) <= 180).all(0) & (np.abs(A[2:5:2]) <= 90).all(0)
            bad += int((~ok).sum())
            A = A[:, ok][:, :max_n - n]
            out.append(A)
            n += A.shape[1]
    A = np.concatenate(out, 1) if out else np.zeros((8, 0))
    b = _Build(A.shape[1])
    t0 = float(np.datetime64("2005-01-01", "s").astype("int64"))
    b.add("lon", "deg", A[3], A[5], vmin=-180.0)
    b.add("lat", "deg", A[2], A[4], vmin=-90.0)
    b.add("time", "s since 2005-01-01", A[0], A[1], offset=t0, vmin=0.0)
    b.add("num_changes", "1", A[6], vmin=0.0, kind="attribute")
    b.add("comments", "1", A[7], vmin=0.0, kind="attribute")
    return b.done("OSMCS-5D", dict(source="OpenStreetMap changesets", changesets_read=seen, inconsistent=bad))


def _quat(q):
    w, x, y, z = q.T
    return np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], -1),
                     np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], -1),
                     np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], -1)], -2)


def av2_boxes(ann, pose, sweep_ns=100_000_000, codes=None):
    """Argoverse 2: annotations.feather and city_SE3_egovehicle.feather of one log (Arrow tables) -> boxes in the city
    frame: x, y, z (m, axis-parallel hull of the turned cuboid), time (s, one lidar sweep), lidar points inside."""
    g = {c: ann[c].to_numpy() for c in ("timestamp_ns", "length_m", "width_m", "height_m", "qw", "qx", "qy", "qz", "tx_m", "ty_m", "tz_m", "num_interior_pts")}
    p = {c: pose[c].to_numpy() for c in ("timestamp_ns", "qw", "qx", "qy", "qz", "tx_m", "ty_m", "tz_m")}
    o = np.argsort(p["timestamp_ns"])
    i = o[np.searchsorted(p["timestamp_ns"][o], g["timestamp_ns"])]
    if not (p["timestamp_ns"][i] == g["timestamp_ns"]).all():
        raise ValueError("annotation without a pose")
    Rp = _quat(np.stack([p[c][i] for c in ("qw", "qx", "qy", "qz")], 1))
    Rb = _quat(np.stack([g[c] for c in ("qw", "qx", "qy", "qz")], 1))
    tb = np.stack([g[c] for c in ("tx_m", "ty_m", "tz_m")], 1)
    tp = np.stack([p[c][i] for c in ("tx_m", "ty_m", "tz_m")], 1)
    c = np.einsum("nij,nj->ni", Rp, tb) + tp
    half = np.stack([g["length_m"], g["width_m"], g["height_m"]], 1) / 2
    h = np.einsum("nij,nj->ni", np.abs(np.einsum("nij,njk->nik", Rp, Rb)), half)
    b = _Build(len(c))
    for k, x in enumerate("xyz"):
        b.add(x, "m (city frame)", c[:, k] - h[:, k], c[:, k] + h[:, k], vmin=-1e6)
    t0 = float(g["timestamp_ns"].min())
    b.add("time", "s since the first sweep", (g["timestamp_ns"] - t0) / 1e9, (g["timestamp_ns"] - t0 + sweep_ns) / 1e9, vmin=0.0)
    b.add("points", "1", g["num_interior_pts"], vmin=0.0, kind="attribute")
    if codes is not None:                                            # {category name: number}, extended when needed
        b.add("category", "code", np.array([codes.setdefault(x, len(codes)) for x in ann["category"].to_pylist()], np.float64), vmin=0.0, kind="attribute")
    return b.done(f"AV2-{len(b.dims)}D", dict(source="Argoverse 2 sensor", t0_ns=t0))


SMART = (1, 3, 4, 5, 7, 9, 10, 12, 187, 188, 190, 192, 193, 194, 197, 198, 199, 240, 241, 242)


def smart_boxes(path, attrs=SMART, days=7, max_weeks=None, verbose=None):
    """Backblaze drive statistics (quarter zip of daily CSV files): one box per drive and week with the minimum and
    maximum of the raw and normalised value of the SMART attributes, the days covered, capacity (TB) and the failure
    flag. An attribute that a drive model does not report is missing."""
    import pyarrow as pa
    import pyarrow.csv as pc
    z = zipfile.ZipFile(path)
    files = sorted((x for x in z.namelist() if x.lower().endswith(".csv") and "MACOSX" not in x), key=lambda x: x.rsplit("/", 1)[-1])
    want = [f"smart_{a}_{k}" for a in attrs for k in ("raw", "normalized")]
    d0, parts, rows = None, [], 0
    for g in range(0, len(files), days):
        if max_weeks and g // days >= max_weeks:
            break
        T = []
        for f in files[g:g + days]:
            with z.open(f) as h:
                head = h.readline().decode("utf-8-sig").strip().split(",")
            have = [c for c in want if c in head]
            types = {c: pa.float64() for c in have + ["capacity_bytes", "failure"]}
            types["serial_number"] = pa.string()
            with z.open(f) as h:
                t = pc.read_csv(h, read_options=pc.ReadOptions(block_size=1 << 24), convert_options=pc.ConvertOptions(
                    include_columns=list(types), column_types=types))
            for c in want:
                if c not in have:
                    t = t.append_column(c, pa.nulls(t.num_rows, pa.float64()))
            d = np.datetime64(re.search(r"(\d{4}-\d{2}-\d{2})\.csv$", f).group(1), "D").astype(np.int64)
            t = t.append_column("day", pa.array(np.full(t.num_rows, float(d))))      # one file per day; some files write 2/25/18
            T.append(t.select(["day", "serial_number", "capacity_bytes", "failure"] + want))
        t = pa.concat_tables(T)
        rows += t.num_rows
        code = _codes(t["serial_number"])[0]
        o = np.argsort(code, kind="stable")
        st = np.flatnonzero(np.concatenate([[True], np.diff(code[o]) != 0]))
        day = t["day"].to_numpy()
        d0 = float(day.min()) if d0 is None else d0
        b = _Build(len(st))

        def mm(x):
            x = x[o]
            return np.fmin.reduceat(x, st), np.fmax.reduceat(x, st)
        b.add("day", "d", *mm(day), offset=d0, vmin=0.0)
        cap = _np(t["capacity_bytes"]) / 1e12
        b.add("capacity", "TB", mm(np.where(cap > 0, cap, np.nan))[1], vmin=0.0, null=-1.0, kind="attribute")
        b.add("failure", "0/1", *mm(_np(t["failure"])), vmin=0.0, null=-1.0)
        for c in want:
            b.add(c, "", *mm(_np(t[c])), vmin=0.0, null=-1.0)
        parts.append(b.done("w"))
        if verbose:
            verbose(f"  week {g // days + 1}: {len(st)} drives, {t.num_rows} rows")
        del t, T
    return concat_boxes(f"SMART-{3 + len(want)}D", parts, dict(source="Backblaze drive statistics", rows=rows, days_per_box=days))


_SCENE = dict(north=("northlat",), south=("southlat",), west=("westlon",), east=("eastlon",), t=("sensingtime",), cloud=("cloudcover",), size=("totalsize",))


def scene_boxes(path, max_rows=10_000_000):
    """Scene catalogue of Landsat or Sentinel-2 (index.csv.gz of the public Google buckets; a truncated file is read as
    far as it goes): footprint in longitude and latitude, sensing time, cloud cover (percent), product size."""
    import pyarrow as pa
    import pyarrow.csv as pc
    dec, buf, n = zlib.decompressobj(31), [], 0
    head, rest, tabs = None, b"", []
    names = col = None

    def parse(raw):
        types = {col[k]: pa.float64() for k in ("north", "south", "west", "east", "cloud", "size") if k in col}
        types[col["t"]] = pa.string()
        return pc.read_csv(pa.BufferReader(head + raw), convert_options=pc.ConvertOptions(include_columns=list(types), column_types=types))
    with open(path, "rb") as f:
        while n < max_rows:
            raw = f.read(1 << 24)
            if not raw:
                break
            txt = rest + dec.decompress(raw)
            if head is None:
                k = txt.index(b"\n") + 1
                head, txt = txt[:k], txt[k:]
                names = head.decode("utf-8-sig").strip().split(",")
                col = _pick(names, _SCENE)
            k = txt.rfind(b"\n") + 1
            rest, txt = txt[k:], txt[:k]
            if txt:
                tabs.append(parse(txt))
                n += tabs[-1].num_rows
    t = pa.concat_tables(tabs).slice(0, max_rows)
    w, e, s, nn = (_np(t[col[k]]) for k in ("west", "east", "south", "north"))
    import pandas as pd
    ts = pd.to_datetime(t[col["t"]].to_pandas().str.slice(0, 19), errors="coerce", format="%Y-%m-%dT%H:%M:%S").to_numpy().astype("datetime64[s]").astype("int64").astype(np.float64)
    ts[ts < -1e10] = np.nan
    ok = ~(np.isnan(w) | np.isnan(e) | np.isnan(s) | np.isnan(nn) | np.isnan(ts))
    wrap = w > e                                                     # the footprint crosses the date line
    b = _Build(int(ok.sum()))
    b.add("lon", "deg", np.where(wrap, -180.0, w)[ok], np.where(wrap, 180.0, e)[ok], vmin=-180.0)
    b.add("lat", "deg", np.minimum(s, nn)[ok], np.maximum(s, nn)[ok], vmin=-90.0)
    b.add("time", "d since 1970-01-01", ts[ok] / 86400.0, vmin=0.0)
    c = _np(t[col["cloud"]])[ok]
    b.add("cloud", "%", np.where((c < 0) | (c > 100), np.nan, c), vmin=0.0, null=-1.0, kind="attribute")
    if "size" in col:
        b.add("size", "MB", _np(t[col["size"]])[ok] / 1e6, vmin=0.0, null=-1.0, kind="attribute")
    return b.done(f"SCENES-{len(b.dims)}D", dict(source="scene index", rows=t.num_rows, dropped=int((~ok).sum()), date_line=int(wrap.sum()), columns=names))


# ------------------------------------------------------------------------------------------------ statistics
def _rank(x):
    _, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    e = np.cumsum(cnt)
    return (e - (cnt - 1) / 2.0)[inv]


def describe(box, sample=200_000, seed=1, full_matrix=40):
    """Per-dimension extents and pairwise correlation of the centres (Spearman and Pearson, on a sample). Minimum,
    maximum and core (0.1 to 99.9 percent of the centres) are in stored units, that is after the offset."""
    rng = np.random.default_rng(seed)
    n, d = box.n, box.d
    idx = np.sort(rng.choice(n, min(n, sample), replace=False)) if n else np.zeros(0, int)
    out = dict(name=box.name, n=int(n), d=int(d), bytes_f32=int(8 * n * d), dims=[], meta=box.meta)
    C, V, W = [], [], []
    for j in range(d):
        D, lo, hi = box.dims[j], box.lo[j], box.hi[j]
        ok = np.ones(n, bool) if D["null"] is None else lo != np.float32(D["null"])
        r = dict(name=D["name"], unit=D["unit"], kind=D["kind"], missing=round(float(1 - ok.mean()), 5) if n else 0.0)
        if ok.any():
            l, h = (lo, hi) if ok.all() else (lo[ok], hi[ok])
            e = (h.astype(np.float64) - l) if n < 3_000_000 else (h - l)
            a, b = float(l.min()), float(h.max())
            q = np.quantile(e, [0.1, 0.5, 0.9, 0.99, 1.0])
            c1, c2 = np.quantile((l[:: max(1, len(l) // 1_000_000)].astype(np.float64) + h[:: max(1, len(l) // 1_000_000)]) / 2, [0.001, 0.999])
            rg, core = max(b - a, 1e-300), max(float(c2 - c1), 1e-300)
            tiny = e <= 2.4e-7 * np.maximum(np.abs(l), np.abs(h))     # a point that outward rounding made one step wide
            r.update(offset=D["offset"], min=_sig(a, 7), max=_sig(b, 7), core=[_sig(float(c1), 7), _sig(float(c2), 7)],
                     zero_extent=round(float(tiny.mean()), 5), ext_q10_50_90_99_max=[_sig(float(x)) for x in q],
                     ext_mean=_sig(float(e.mean())), rel_ext_p50=_sig(float(q[1]) / rg), rel_ext_mean=_sig(float(e.mean()) / rg),
                     rel_core_p50=_sig(min(float(q[1]) / core, 1e9)), rel_core_mean=_sig(min(float(e.mean()) / core, 1e9)))
        out["dims"].append(r)
        s = ok[idx]
        c = (lo[idx].astype(np.float64) + hi[idx]) / 2
        V.append(s)
        C.append(np.where(s, c, 0.0))
        rk = np.zeros(len(idx))
        if s.any():
            rk[s] = _rank(c[s])
        W.append(rk)
    pairs = []
    M = np.full((d, d), np.nan)
    for a in range(d):
        for b in range(a + 1, d):
            s = V[a] & V[b]
            m = int(s.sum())
            if m < 100:
                continue
            x, y = W[a][s], W[b][s]
            u, v = C[a][s], C[b][s]
            sx, sy, su, sv = x.std(), y.std(), u.std(), v.std()
            if sx == 0 or sy == 0 or su == 0 or sv == 0:
                continue
            rho = float(((x - x.mean()) * (y - y.mean())).mean() / (sx * sy))
            prs = float(((u - u.mean()) * (v - v.mean())).mean() / (su * sv))
            M[a, b] = rho
            pairs.append((abs(rho), box.dims[a]["name"], box.dims[b]["name"], round(rho, 3), round(prs, 3)))
    ab = np.array([p[0] for p in pairs]) if pairs else np.zeros(0)
    out["correlation"] = dict(sample=int(len(idx)), pairs=len(pairs), mean_abs_spearman=_sig(float(ab.mean())) if len(ab) else None,
                              share_above_0_3=_sig(float((ab > 0.3).mean())) if len(ab) else None,
                              share_above_0_7=_sig(float((ab > 0.7).mean())) if len(ab) else None,
                              top=[p[1:] for p in sorted(pairs, reverse=True)[:12]])
    if d <= full_matrix:
        out["correlation"]["spearman_x1000_upper"] = [[None if np.isnan(M[a, b]) else int(round(1000 * M[a, b])) for b in range(a + 1, d)] for a in range(d - 1)]
    return out


def _sig(x, k=5):
    return float(f"{x:.{k}g}") if np.isfinite(x) else None


def eval_queries(box, Q, progress=None):
    """Number of boxes that qualify, per query. Returns dict(count, constrained, rate); rate[i, j] is the share of
    boxes that pass the test in dimension j alone. Query bounds are rounded to float32 in the same outward way as the
    boxes; rounding is monotone, so no qualifying box is lost under any of the three relations."""
    ql, qh, rel = Q.arrays()
    m, d, n = len(ql), box.d, box.n
    con = np.isfinite(ql) | np.isfinite(qh)
    L, H = f32_down(ql), f32_up(qh)
    rate = np.full((m, d), np.nan)
    for j in range(d):
        w = np.flatnonzero(con[:, j])
        if len(w) == 0:
            continue
        z = w[rel[w, j] == 0]
        if len(z):
            a, b = np.sort(box.lo[j]), np.sort(box.hi[j])
            rate[z, j] = (np.searchsorted(a, H[z, j], "right") - np.searchsorted(b, L[z, j], "left")) / max(n, 1)
        for i in w[rel[w, j] != 0]:
            rate[i, j] = _test(box.lo[j], box.hi[j], L[i, j], H[i, j], rel[i, j]).mean()
    cnt = np.zeros(m, np.int64)
    for i in range(m):
        J = sorted(np.flatnonzero(con[i]).tolist(), key=lambda j: rate[i, j])
        if not J:
            cnt[i] = n
            continue
        s = np.flatnonzero(_test(box.lo[J[0]], box.hi[J[0]], L[i, J[0]], H[i, J[0]], rel[i, J[0]]))
        for j in J[1:]:
            if len(s) == 0:
                break
            s = s[_test(box.lo[j][s], box.hi[j][s], L[i, j], H[i, j], rel[i, j])]
        cnt[i] = len(s)
        if progress and (i + 1) % 200 == 0:
            progress(f"  {i + 1} of {m} queries")
    return dict(count=cnt, constrained=con, rate=rate)


def _test(lo, hi, a, b, rel):
    if rel == 0:
        return (lo <= b) & (hi >= a)
    if rel == 1:
        return (lo >= a) & (hi <= b)
    return (lo <= a) & (hi >= b)


def query_summary(box, Q, R):
    """JSON-ready summary of eval_queries, per family and in total."""
    n, m = max(box.n, 1), len(R["count"])
    sh = R["count"] / n
    k = R["constrained"].sum(1)
    fam = np.array(Q.family)

    def one(w):
        q = np.quantile(sh[w], [0.1, 0.5, 0.9])
        return dict(queries=int(len(w)), constrained_mean=_sig(float(k[w].mean()), 3), empty=int((R["count"][w] == 0).sum()),
                    share_q10_50_90=[_sig(float(x)) for x in q], share_mean=_sig(float(sh[w].mean())), share_max=_sig(float(sh[w].max())),
                    count_median=int(np.median(R["count"][w])))
    out = dict(total=one(np.arange(m)) if m else None, families={f: one(np.flatnonzero(fam == f)) for f in dict.fromkeys(Q.family)},
               constrained_histogram={int(a): int(b) for a, b in zip(*np.unique(k, return_counts=True))}, per_dimension={})
    for j in range(box.d):
        c = R["constrained"][:, j]
        if c.any():
            r = R["rate"][c, j]
            out["per_dimension"][box.dims[j]["name"]] = dict(constrained_share=_sig(float(c.mean()), 4), pass_rate_median=_sig(float(np.median(r))),
                                                             pass_rate_mean=_sig(float(r.mean())))
    return out


# ------------------------------------------------------------------------------------------------ unit cube, engine files
class UnitMap:
    """Monotone map of every dimension to [0, 1]. how = "linear": valid minimum to maximum; "rank": the empirical
    distribution of all interval ends (4,096 knots), for heavy tails. Missing values go to 0 and the valid part to
    [0.05, 1]. A monotone map keeps every comparison, and rounding goes outward again."""

    def __init__(self, box, how="linear", knots=4096):
        self.box, self.knots = box, []
        for j in range(box.d):
            D, lo, hi = box.dims[j], box.lo[j], box.hi[j]
            ok = np.ones(box.n, bool) if D["null"] is None else lo != np.float32(D["null"])
            base = 0.0 if D["null"] is None else 0.05
            if not ok.any():
                self.knots.append((np.array([0.0, 1.0]), np.array([base, 1.0])))
                continue
            l, h = (lo, hi) if ok.all() else (lo[ok], hi[ok])
            if how == "linear":
                a, b = float(l.min()), float(h.max())
                x = np.array([a, b if b > a else a + 1.0])
                y = np.array([base, 1.0])
            else:
                st = max(1, len(l) // 500_000)
                v = np.sort(np.concatenate([l[::st], h[::st], [l.min(), h.max()]]).astype(np.float64))
                x = np.unique(v[np.linspace(0, len(v) - 1, knots).astype(int)])
                x = x if len(x) > 1 else np.array([x[0], x[0] + 1.0])
                y = base + (1 - base) * (np.searchsorted(v, x, "left") + np.searchsorted(v, x, "right") - 1) / 2 / (len(v) - 1)
                y = np.maximum.accumulate(np.clip(y, base, 1.0))
            self.knots.append((x, y))

    def values(self, j, x):
        return np.interp(np.asarray(x, np.float64), *self.knots[j])

    def boxes(self):
        """(lo, hi) as float32 of shape (n, d) inside [0, 1]."""
        B = self.box
        lo, hi = np.empty((B.n, B.d), np.float32), np.empty((B.n, B.d), np.float32)
        for j in range(B.d):
            lo[:, j] = np.maximum(f32_down(self.values(j, B.lo[j])), 0)
            hi[:, j] = np.minimum(f32_up(self.values(j, B.hi[j])), 1)
            if B.dims[j]["null"] is not None:
                m = B.lo[j] == np.float32(B.dims[j]["null"])
                lo[m, j] = hi[m, j] = 0.0
        return lo, hi

    def queries(self, Q):
        """(ql, qh, given, rel): bounds in the unit cube; given = 1 low end, 2 high end, 3 both, 0 none."""
        ql, qh, rel = Q.arrays()
        a, b, g = np.zeros(ql.shape, np.float32), np.ones(ql.shape, np.float32), np.zeros(ql.shape, np.uint8)
        for j in range(self.box.d):
            u, v = np.isfinite(ql[:, j]), np.isfinite(qh[:, j])
            a[u, j] = np.maximum(f32_down(self.values(j, f32_down(ql[u, j]))), 0)
            b[v, j] = np.minimum(f32_up(self.values(j, f32_up(qh[v, j]))), 1)
            g[:, j] = u * 1 + v * 2
            N = self.box.dims[j]["null"]
            if N is not None:                                        # a query for "missing" itself
                z = u & (ql[:, j] == N)
                a[z, j] = b[z, j] = 0.0
        return a, b, g, rel


def write_engine_files(box, Q, prefix, how="linear", train_share=0.3, seed=0):
    """Files of the C++ engine of the BOX pilot (bbcli): <prefix>.box = int64 n, int64 d, then n rows of d lows and d
    highs (float32, unit cube); <prefix>.tr and .te = int64 q, int64 d, then per query uint8 predicate (0 intersects,
    1 contained by, 2 contains), d uint8 flags (1 low given, 2 high given), d lows, d highs. One predicate per query:
    a query that mixes relations over its dimensions is left out and counted."""
    U = UnitMap(box, how)
    lo, hi = U.boxes()
    with open(prefix + ".box", "wb") as f:
        np.array([box.n, box.d], np.int64).tofile(f)
        for s in range(0, box.n, 1 << 18):
            np.concatenate([lo[s:s + (1 << 18)], hi[s:s + (1 << 18)]], 1).tofile(f)
    a, b, g, rel = U.queries(Q)
    pred, keep = np.zeros(len(a), np.uint8), np.ones(len(a), bool)
    for i in range(len(a)):
        r = np.unique(rel[i][g[i] > 0])
        keep[i] = len(r) == 1
        pred[i] = r[0] if len(r) == 1 else 0
    k = np.random.default_rng(seed).permutation(np.flatnonzero(keep))
    m = int(round(train_share * len(k)))
    for ext, idx in ((".tr", np.sort(k[:m])), (".te", np.sort(k[m:]))):
        with open(prefix + ext, "wb") as f:
            np.array([len(idx), box.d], np.int64).tofile(f)
            for i in idx:
                f.write(pred[i:i + 1].tobytes() + g[i].tobytes() + a[i].tobytes() + b[i].tobytes())
    return dict(train=m, test=len(k) - m, mixed_left_out=int((~keep).sum()))


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 2 and os.path.exists(sys.argv[1]):
        lo, hi, h = read_boxes(sys.argv[1], check_crc=True)
        print(json.dumps({k: h[k] for k in ("name", "d", "n", "layout", "crc32")}), [x["name"] for x in h["dims"]])
    else:
        print(__doc__)
