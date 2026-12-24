#!/usr/bin/env python3
"""box_probe.py <part> <folder>: downloads a useful part of one public source, builds boxes with loaders.py, prints
URL, size, SHA-256, schema, number of boxes, dimensions, extents, correlation and the share of boxes that realistic
queries touch, and writes <folder>/<part>.json. Parts: ais gbif era5 zones census. No login, no token.
Each part runs in its own process, so its memory is given back. Environment for tests only: BOX_HTTP_MAP (local mirror),
BOX_SMALL=1 (tiny sizes)."""
import datetime
import hashlib
import json
import os
import re
import resource
import sys
import threading
import time
import traceback
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

import loaders as L

SMALL = os.environ.get("BOX_SMALL") == "1"
MAP = os.environ.get("BOX_HTTP_MAP", "")
T0 = time.time()
_loc = threading.local()


_say = threading.Lock()


def say(*a):
    with _say:
        print(f"[{time.time() - T0:7.1f} s] " + " ".join(map(str, a)), flush=True)


def U(url):
    return MAP + url.split("://", 1)[1] if MAP else url


def http():
    if not hasattr(_loc, "s"):
        s = requests.Session()
        s.headers["User-Agent"] = "box-probe/1.0 (academic data probe)"
        s.mount("https://", HTTPAdapter(max_retries=Retry(total=5, backoff_factor=1.5, status_forcelist=[429, 500, 502, 503, 504])))
        _loc.s = s
    return _loc.s


def fetch(url, dest):
    """Stream one file to disk; returns url, bytes, sha256, md5 and seconds."""
    t = time.time()
    for k in range(4):
        try:
            h, m, n = hashlib.sha256(), hashlib.md5(), 0
            with http().get(U(url), stream=True, timeout=(20, 120)) as r:
                r.raise_for_status()
                want = r.headers.get("Content-Length")
                with open(dest, "wb") as f:
                    for b in r.iter_content(1 << 20):
                        f.write(b)
                        h.update(b)
                        m.update(b)
                        n += len(b)
                if want and int(want) != n:
                    raise IOError(f"short read {n} of {want}")
                d = dict(url=url, bytes=n, sha256=h.hexdigest(), md5=m.hexdigest(), seconds=round(time.time() - t, 1), etag=r.headers.get("ETag"),
                         last_modified=r.headers.get("Last-Modified"))
            say(f"{url}\n            {n} bytes, sha256 {d['sha256']}, {d['seconds']} s")
            return d
        except (requests.RequestException, IOError) as e:
            if k == 3 or getattr(getattr(e, "response", None), "status_code", 0) in (401, 403, 404):
                raise
            time.sleep(3 * (k + 1))


def get_range(url, start, length):
    h = {"Range": f"bytes=-{length}" if start is None else f"bytes={start}-{start + length - 1}"}
    r = http().get(U(url), headers=h, timeout=(20, 120), stream=True)
    r.raise_for_status()
    if r.status_code != 206:
        n = int(r.headers.get("Content-Length", 0))
        r.close()
        if start is None and n:                                      # Azure knows no range that counts from the end
            return get_range(url, max(n - length, 0), min(length, n))
        raise IOError("server ignores Range")
    return r.content, int(r.headers["Content-Range"].split("/")[1])


def s3_list(host, prefix, limit=100000, delimiter=None):
    """Anonymous listing of a public S3 bucket: [(key, bytes, etag)] or common prefixes."""
    out, tok = [], None
    while True:
        q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if delimiter:
            q["delimiter"] = delimiter
        if tok:
            q["continuation-token"] = tok
        r = http().get(U(f"https://{host}/?" + urllib.parse.urlencode(q)), timeout=(20, 120))
        r.raise_for_status()
        x = r.text
        if delimiter:
            out += re.findall(r"<CommonPrefixes>\s*<Prefix>([^<]*)</Prefix>", x)
        else:
            for c in re.findall(r"<Contents>(.*?)</Contents>", x, re.S):
                out.append((re.search(r"<Key>([^<]*)</Key>", c).group(1), int(re.search(r"<Size>(\d+)</Size>", c).group(1)),
                            re.search(r"<ETag>([^<]*)</ETag>", c).group(1).replace("&quot;", "").strip('"')))
        m = re.search(r"<NextContinuationToken>([^<]*)</NextContinuationToken>", x)
        if not m or len(out) >= limit:
            return out
        tok = m.group(1)


def show(D, Qs=None):
    say(f"{D['name']}: n = {D['n']:,} boxes, d = {D['d']} dimensions, {D['bytes_f32'] / 1e6:.0f} MB as float32")
    print(f"  {'dimension':32s} {'unit':22s} {'minimum':>11s} {'maximum':>11s} {'missing':>8s} {'zero ext':>8s} {'ext p50':>10s} {'ext p90':>10s} {'ext p99':>10s} {'mean/range':>10s}")
    for x in D["dims"][:60]:
        if "min" not in x:
            print(f"  {x['name'][:32]:32s} all missing")
            continue
        q = x["ext_q10_50_90_99_max"]
        print(f"  {x['name'][:32]:32s} {x['unit'][:22]:22s} {x['min']:11.5g} {x['max']:11.5g} {x['missing']:8.3f} {x['zero_extent']:8.3f} {q[1]:10.4g} {q[2]:10.4g} {q[3]:10.4g} {x['rel_ext_mean']:10.3g}")
    if len(D["dims"]) > 60:
        print(f"  ... {len(D['dims']) - 60} more dimensions in the JSON")
    c = D["correlation"]
    print(f"  Spearman correlation of centres, {c['pairs']} pairs: mean |rho| {c['mean_abs_spearman']}, share above 0.3 {c['share_above_0_3']}, above 0.7 {c['share_above_0_7']}")
    print("  strongest:", "; ".join(f"{a} ~ {b} {r}" for a, b, r, _ in c["top"][:6]))
    if Qs:
        print(f"  queries: {'family':22s} {'number':>7s} {'constrained':>11s} {'empty':>6s} {'share p10':>10s} {'share p50':>10s} {'share p90':>10s} {'mean':>10s}")
        for f, x in list(Qs["families"].items()) + [("ALL", Qs["total"])]:
            q = x["share_q10_50_90"]
            print(f"           {f[:22]:22s} {x['queries']:7d} {x['constrained_mean']:11.2f} {x['empty']:6d} {q[0]:10.3g} {q[1]:10.3g} {q[2]:10.3g} {x['share_mean']:10.3g}")
        print("  constrained dimensions per query:", Qs["constrained_histogram"])
        print("  per dimension (share of queries that constrain it, median pass rate):",
              "; ".join(f"{k} {v['constrained_share']:.2f}/{v['pass_rate_median']:.3g}" for k, v in Qs["per_dimension"].items()), flush=True)


def checkpoint(res):
    """Write what is known so far; a part that is stopped by its time limit still leaves its finished steps."""
    if "json_path" in res:
        res["seconds"] = round(time.time() - T0, 1)
        res["peak_rss_mb"] = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
        with open(res["json_path"] + ".tmp", "w") as f:
            json.dump(res, f)
        os.replace(res["json_path"] + ".tmp", res["json_path"])


def finish(box, Q, out, res, tag, keep_matrix=40, write=True):
    t = time.time()
    D = L.describe(box, full_matrix=keep_matrix)
    t1 = time.time()
    S = None
    if Q is not None and Q.family:
        S = L.query_summary(box, Q, L.eval_queries(box, Q, say))
    t2 = time.time()
    show(D, S)
    r = dict(describe=D, queries=S, seconds=dict(statistics=round(t1 - t, 1), queries=round(t2 - t1, 1)))
    res[tag] = r
    if write:
        w = L.write_boxes(os.path.join(out, tag + ".box"), box)
        w["path"] = os.path.basename(w["path"])
        say(f"binary file {w['path']}: {w['bytes']} bytes, sha256 {w['sha256']}")
        r["binary"] = w
    checkpoint(res)


# -------------------------------------------------------------------------------------------- AIS
def part_ais(out, res):
    day = "2024-04-10"                                               # all ten speed zones are in season
    res["source"] = dict(name="NOAA Marine Cadastre AIS broadcast points", licence="CC0 1.0 (NOAA OCM repository), no access constraint (InPort 73064)", day=day)
    urls = [f"https://noaaocm.blob.core.windows.net/ais/csv2/csv2024/ais-{day}.csv.zst",
            f"https://coast.noaa.gov/htdata/CMSP/AISDataHandler/2024/AIS_{day.replace('-', '_')}.zip"]
    res["errors"] = []
    for u in urls:
        f = os.path.join(out, u.rsplit("/", 1)[1])
        try:
            res["files"] = [fetch(u, f)]
            t = time.time()
            tr = L.read_ais(f)
            break
        except Exception as e:                                       # next source
            res["errors"].append(f"{u}: {type(e).__name__}: {str(e)[:200]}")
            say("failed:", res["errors"][-1])
    res["schema"], res["read"] = tr["info"]["schema"], {k: v for k, v in tr["info"].items() if k != "schema"}
    say("columns:", ", ".join(res["schema"]))
    say("rows and vessels:", res["read"], f"read in {time.time() - t:.1f} s")
    t = time.time()
    B = L.ais_piece_boxes(tr)
    res["build_seconds"] = round(time.time() - t, 1)
    B.check()
    t0 = tr["info"]["t0"]
    finish(B, L.ais_queries(B, t0, range(2) if SMALL else range(24)), out, res, "ais9")
    del B
    t = time.time()
    W = L.ais_window_boxes(tr, slots=8, slot_s=120, stride=2)
    del tr
    res["window_build_seconds"] = round(time.time() - t, 1)
    if W.n:
        W.check()
        rng = np.random.default_rng(11)
        Q = L.Queries(W)
        move = np.abs(W.lo[W.index("lat0")] - W.lo[W.index("lat7")]) + np.abs(W.lo[W.index("lon0")] - W.lo[W.index("lon7")])
        c = np.flatnonzero(move > 1 / 60)                            # windows of vessels that really travel
        for i in rng.choice(c, min(300, len(c)), replace=False) if len(c) else []:
            m = {k: (float(W.lo[W.index(k), i]) + float(W.hi[W.index(k), i])) / 2 for k in ("time", "lon0", "lat0", "lon7", "lat7")}
            Q.add("gate_to_gate", dict(time=(m["time"] - 1800, m["time"] + 1800), **{k: (m[k] - 0.01, m[k] + 0.01) for k in ("lon0", "lat0", "lon7", "lat7")}))
        finish(W, Q, out, res, "ais_tw17")
    res["workload"] = "speed: 50 CFR 224.105 (over 10 kn, 19.8 m or longer, ten zones, each hour); stopped, deep and gate_to_gate are ours"


# -------------------------------------------------------------------------------------------- GBIF
INAT = "50c9509d-22c7-4a22-a47d-8c48425ef4a7"


def gbif_log(n_want, seconds):
    """Newest public downloads that contain records of the iNaturalist data set: [(key, created, predicate)]."""
    out, off, t, info = [], 0, time.time(), dict(listed=0, sql=0, no_predicate=0)
    while len(out) < n_want and time.time() - t < seconds:
        u = f"https://api.gbif.org/v1/occurrence/download/dataset/{INAT}?limit=100&offset={off}"
        try:
            r = http().get(U(u), timeout=(20, 90))
            r.raise_for_status()
            j = r.json()
        except (requests.RequestException, ValueError) as e:
            info["error"] = f"{type(e).__name__} at offset {off}"
            say("log page failed:", info["error"])
            off += 500
            if info.get("fails", 0) > 5:
                break
            info["fails"] = info.get("fails", 0) + 1
            continue
        info.setdefault("log_total", j.get("count"))
        R = j.get("results", [])
        for x in R:
            d = x.get("download", {})
            q = d.get("request", {})
            info["listed"] += 1
            c = str(q.get("checklistKey"))
            info.setdefault("checklists", {})[c] = info.setdefault("checklists", {}).get(c, 0) + 1
            if q.get("predicate"):
                out.append((d.get("key"), str(d.get("created"))[:19], q["predicate"]))
            elif q.get("sql"):
                info["sql"] += 1
            else:
                info["no_predicate"] += 1
        off += 500 if not SMALL else 100                             # every fifth page: about three weeks of the log
        if j.get("endOfRecords") or not R:
            break
    info.update(url=f"https://api.gbif.org/v1/occurrence/download/dataset/{INAT}", seconds=round(time.time() - t, 1), with_predicate=len(out),
                newest=out[0][1] if out else None, oldest=out[-1][1] if out else None)
    return out, info


def leaf_keys(p, acc):
    if isinstance(p, dict):
        if p.get("type") in ("within", "geoDistance"):
            acc.add("GEOMETRY")
        k = p.get("key") or (p.get("parameter") if isinstance(p.get("parameter"), str) else None)
        if k:
            acc.add(k)
        for v in p.values():
            if isinstance(v, (list, dict)):
                leaf_keys(v, acc)
    elif isinstance(p, list):
        for x in p[:200]:
            leaf_keys(x, acc)
    return acc


def taxon_values(p, acc):
    """All taxon keys named in a predicate."""
    if isinstance(p, dict):
        if p.get("key") in L._TAXKEYS:
            acc.update(str(v) for v in (p.get("values") or [p.get("value")])[:200])
        for v in p.values():
            if isinstance(v, (list, dict)):
                taxon_values(v, acc)
    elif isinstance(p, list):
        for x in p:
            taxon_values(x, acc)
    return acc


def old_keys(taxa, log, limit, seconds):
    """Integer keys of the older GBIF backbone: ask the public species API for name and rank, find them in our tree."""
    need = {}
    for _, _, p in log:
        for v in taxon_values(p, set()):
            if v.isdigit() and v not in taxa.key:
                need[v] = need.get(v, 0) + 1
    todo, t = sorted(need, key=lambda k: -need[k])[:limit], time.time()
    depth = dict(KINGDOM=1, PHYLUM=2, CLASS=3, ORDER=4, FAMILY=5, GENUS=6, SPECIES=7, SUBSPECIES=7, VARIETY=7, FORM=7)

    def ask(k):
        if time.time() - t > seconds:
            return k, None
        try:
            r = http().get(U(f"https://api.gbif.org/v1/species/{k}"), timeout=(10, 30))
            j = r.json() if r.status_code == 200 else {}
        except (requests.RequestException, ValueError):
            return k, None
        d = depth.get(str(j.get("rank")))
        n = j.get(["kingdom", "phylum", "class", "order", "family", "genus", "species"][d - 1]) if d else None
        return k, taxa.by_name(d, n) if n else None
    with ThreadPoolExecutor(4) as ex:
        R = [x for x in ex.map(ask, todo) if x[1]]
    taxa.key.update(R)
    return dict(integer_keys_missing=len(need), asked=len(todo), found_by_name=len(R), seconds=round(time.time() - t, 1))


def part_gbif(out, res):
    snap, host = "2026-12-01", "gbif-open-data-us-east-1.s3.us-east-1.amazonaws.com"
    res["source"] = dict(name=f"GBIF occurrence snapshot {snap}", licence="per record CC0 1.0, CC BY 4.0 or CC BY-NC 4.0", doi="10.15468/dl.kbnnz3")
    keys = [k for k in s3_list(host, f"occurrence/{snap}/occurrence.parquet/") if k[1] > 0]
    res["listing"] = dict(files=len(keys), bytes=sum(k[1] for k in keys))
    say("snapshot:", res["listing"])
    rng = np.random.default_rng(20261223)
    pick, tot = [], 0
    for i in rng.permutation(len(keys)):
        pick.append(keys[i])
        tot += keys[i][1]
        if tot >= (3e6 if SMALL else 7.0e8):
            break
    t = time.time()
    with ThreadPoolExecutor(4) as ex:
        res["files"] = list(ex.map(lambda k: fetch(f"https://{host}/{k[0]}", os.path.join(out, "g_" + k[0].rsplit("/", 1)[1] + ".parquet")), pick))
    res["download_seconds"] = round(time.time() - t, 1)
    fs = [os.path.join(out, "g_" + k[0].rsplit("/", 1)[1] + ".parquet") for k in pick]
    t = time.time()
    B, info = L.gbif_boxes(fs, max_rows=12_000_000, verbose=say)
    res["build_seconds"] = round(time.time() - t, 1)
    res["schema"] = info["schema"]
    say("columns:", "; ".join(info["schema"]))
    B.check()
    tx = info["taxa"]
    res["taxa"] = dict(nodes=len(tx.nodes) if tx else 0, keys=len(tx.key) if tx else 0, countries=len(info["countries"]))
    say("taxon tree:", res["taxa"])
    log, li = gbif_log(60 if SMALL else 4000, 150)
    say("download log:", li)
    if tx:
        res["old_taxon_keys"] = old_keys(tx, log, 20 if SMALL else 600, 60)
        say("integer taxon keys of the older backbone:", res["old_taxon_keys"])
    attr, nk, stat, Q, why, seen = {}, {}, {}, L.Queries(B), dict(taxon_or_country_not_in_sample=0, no_box_dimension=0, repeated=0, empty_intersection=0, error=0), set()
    keep = []
    for key, created, p in log:
        ks = leaf_keys(p, set())
        for k in ks:
            attr[k] = attr.get(k, 0) + 1
        nk[len(ks)] = nk.get(len(ks), 0) + 1
        try:
            c = L.gbif_query_box(p, info, stat)
        except KeyError:
            why["taxon_or_country_not_in_sample"] += 1
            continue
        except Exception:
            why["error"] += 1
            continue
        c = {k: (None if a == -L.INF else a, None if b == L.INF else b) for k, (a, b) in c.items() if a > -L.INF or b < L.INF}
        c = {k: v for k, v in c.items() if not (k in ("lon", "lat") and v == ((-180.0, 180.0) if k == "lon" else (-90.0, 90.0)))}
        if not c:
            why["no_box_dimension"] += 1
            continue
        s = json.dumps(c, sort_keys=True)
        if s in seen:
            why["repeated"] += 1
            continue
        seen.add(s)
        if any(a is not None and b is not None and a > b for a, b in c.values()):
            why["empty_intersection"] += 1
            continue
        keep.append((key, c))
    if len(keep) > 1000:
        keep = [keep[i] for i in sorted(rng.choice(len(keep), 1000, replace=False))]
    for key, c in keep:
        Q.add("download_log", c, key)
    res["log"] = dict(li, attributes=dict(sorted(attr.items(), key=lambda x: -x[1])[:40]), attributes_per_query=dict(sorted(nk.items())), left_out=why, used=len(keep))
    say("attributes in the real queries:", res["log"]["attributes"])
    say("attributes per query:", res["log"]["attributes_per_query"], "left out:", why, "used:", len(keep))
    finish(B, Q, out, res, "gbif8")
    r5 = lambda v: None if v is None else float(f"{v:.8g}")
    res["workload_boxes"] = [[k, {d: [r5(a), r5(b)] for d, (a, b) in c.items()}] for k, c in keep]
    res["workload"] = "predicates of real user downloads from the public GBIF API; conservative bounding box of each predicate"


# -------------------------------------------------------------------------------------------- ERA5
ERA5 = "https://storage.googleapis.com/weatherbench2/datasets/era5/1959-2023_01_10-6h-240x121_equiangular_with_poles_conservative.zarr"
ERA5_VARS = ["2m_temperature", "2m_dewpoint_temperature", "10m_u_component_of_wind", "10m_v_component_of_wind", "10m_wind_speed", "mean_sea_level_pressure",
             "surface_pressure", "sea_surface_temperature", "sea_ice_cover", "total_cloud_cover", "total_precipitation_24hr", "total_column_water_vapour",
             "boundary_layer_height", "snow_depth", "integrated_vapor_transport", "volumetric_soil_water_layer_1", "mean_surface_latent_heat_flux",
             "mean_surface_sensible_heat_flux", "mean_surface_net_short_wave_radiation_flux", "mean_top_net_long_wave_radiation_flux"]
IPCC = "https://raw.githubusercontent.com/SantanderMetGroup/ATLAS/main/reference-regions/IPCC-WGI-reference-regions-v4_coordinates.csv"


def part_era5(out, res, levels=()):
    res["source"] = dict(name="ERA5 in WeatherBench 2 (6-hourly, 1.5 degree)", licence="CC BY 4.0 (Copernicus, since 2025-07-02); contains modified Copernicus Climate Change Service information")
    H = dict(sha=hashlib.sha256(), bytes=0, objects=0, md5_ok=0, md5_bad=0)

    def get(p):
        for k in range(5):
            try:
                r = http().get(U(f"{ERA5}/{p}"), timeout=(20, 60))
                if r.status_code == 404:
                    return None
                r.raise_for_status()
                m = re.search(r"md5=([A-Za-z0-9+/=]+)", r.headers.get("x-goog-hash", ""))
                import base64
                ok = None if not m else base64.b64encode(hashlib.md5(r.content).digest()).decode() == m.group(1)
                return r.content, ok
            except requests.RequestException:
                if k == 4:
                    raise
                time.sleep(2 * (k + 1))
    ex = ThreadPoolExecutor(16)

    def many(P):
        o = []
        for x in ex.map(get, P):
            if x is None:
                o.append(None)
                continue
            H["sha"].update(x[0])
            H["bytes"] += len(x[0])
            H["objects"] += 1
            H["md5_ok"] += x[1] is True
            H["md5_bad"] += x[1] is False
            o.append(x[0])
        return o
    S = L.Zarr2(lambda p: (lambda x: x[0] if x else None)(get(p)))
    ti = S.full("time")
    unit = S.info("time")["attrs"].get("units", "")
    base = np.datetime64(re.search(r"since (\d{4}-\d{2}-\d{2})", unit).group(1), "h")
    step = dict(h=1.0, d=24.0, m=1 / 60, s=1 / 3600)[unit.strip()[0]]
    when = base + np.round(ti.astype(np.float64) * step).astype("int64").astype("timedelta64[h]")
    vs = [v for v in ERA5_VARS if get(v + "/.zarray") is not None]
    # some variables are empty (NaN) in the newest years: look at one chunk per year and take the last two full years
    years = {}
    if not SMALL:
        def there(vy):
            v, y = vy
            k = int(np.searchsorted(when, np.datetime64(f"{y}-07-01T00", "h"))) // S.info(v)["chunks"][0]
            x = get(f"{v}/{k}.0.0")
            return v, y, bool(x) and not bool(np.isnan(S.decode(v, x[0])).all())
        for v, y, ok in ex.map(there, [(v, y) for v in vs for y in range(1990, 2023)]):
            years.setdefault(v, []).append(y) if ok else years.setdefault(v, [])
        res["years_with_data"] = {v: [min(y), max(y), len(y)] if y else None for v, y in years.items()}
        say("years 1990 to 2022 with data:", res["years_with_data"])
        res["variables_without_data"] = [v for v in vs if not years[v]]
        vs = [v for v in vs if years[v]]
        full = sorted(set.intersection(*[set(years[v]) for v in vs]))
        y0 = max(y for y in full if y - 1 in full) - 1
    a = int(np.searchsorted(when, np.datetime64("1959-01-03T00" if SMALL else f"{y0}-01-01T00", "h")))
    nt = 16 if SMALL else int(np.searchsorted(when, np.datetime64(f"{y0 + 2}-01-01T00", "h"))) - a
    say("time axis:", unit, str(when[0]), "to", str(when[-1]), "; used", str(when[a]), "to", str(when[a + nt - 1]))
    res["period"] = [str(when[a]), str(when[a + nt - 1])]
    res["schema"] = {v: dict(shape=S.info(v)["shape"], chunks=S.info(v)["chunks"], dims=S.info(v)["attrs"].get("_ARRAY_DIMENSIONS"), units=S.info(v)["attrs"].get("units"),
                             dtype=S.info(v)["dtype"], compressor=(S.info(v)["compressor"] or {}).get("id")) for v in vs}
    say("arrays:", json.dumps(res["schema"][vs[0]]), "variables:", ", ".join(vs), "missing:", sorted(set(ERA5_VARS) - set(vs)))
    t = time.time()
    BB = L.era5_boxes(S, vs + [v + "@*" for v in levels], a, a + nt, [(4, 4, 4)] if levels else [(4, 4, 4), (4, 2, 2)], fetch_many=many, verbose=say)
    for B in BB:
        B.check()
    res["build_seconds"] = round(time.time() - t, 1)
    res["files"] = [dict(url=ERA5, objects=H["objects"], bytes=H["bytes"], sha256_of_chunks_in_order=H["sha"].hexdigest(), md5_verified=H["md5_ok"], md5_wrong=H["md5_bad"])]
    say("downloaded", res["files"][0])
    r = http().get(U(IPCC), timeout=60)
    r.raise_for_status()
    res["regions"] = dict(url=IPCC, bytes=len(r.content), sha256=hashlib.sha256(r.content).hexdigest(), same_as_2026_12_23=hashlib.sha256(r.content).hexdigest() ==
                          "2f664c6d2aae07ea354641bc616bc138f4595cdae0445c5acd0aad59ec42b0b3")
    reg = L.ipcc_regions(r.content.decode())
    say("query regions:", len(reg), res["regions"])
    res["events"] = {k: v[1] for k, v in L.ERA5_EVENTS.items()}
    while BB:
        B = BB.pop(0)
        Q = L.era5_queries(B, reg, window_h=48 if SMALL else 24 * 30)
        m = len(Q.family)
        if m > 4000:                                                 # the same draw for both block sizes
            s = np.sort(np.random.default_rng(3).choice(m, 4000, replace=False)).tolist()
            for k in ("ql", "qh", "rel", "family", "tags"):
                setattr(Q, k, [getattr(Q, k)[i] for i in s])
        finish(B, Q, out, res, "era5_" + "x".join(map(str, B.meta["block"])))
    res["workload"] = f"{len(set(Q.family))} event definitions with published thresholds x IPCC AR6 regions x 30-day windows ({m} in all, 4000 drawn)"


# -------------------------------------------------------------------------------------------- zone maps
NEO = "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/catalogs/p1bs_psd/healpix_k5/year1/neowiser-healpix_k5-year1.parquet/_metadata"
HITS = "https://datasets.clickhouse.com/hits_compatible/athena_partitioned/hits_{}.parquet"
# predicates on numbers in the public ClickBench queries (file duckdb-parquet/queries.sql, lines 37 to 43, 20 and 2)
_D = lambda s: int((np.datetime64(s) - np.datetime64("1970-01-01")).astype(int))
_J = dict(CounterID=(62, 62), EventDate=(_D("2013-07-01"), _D("2013-07-31")))
CLICK = {"q37": dict(_J, DontCountHits=(0, 0), IsRefresh=(0, 0)), "q39": dict(_J, IsRefresh=(0, 0), IsLink=(1, None), IsDownload=(0, 0)), "q40": dict(_J, IsRefresh=(0, 0)),
         "q41": dict(_J, IsRefresh=(0, 0), TraficSourceID=(-1, 6), RefererHash=(3594120000172545465, 3594120000172545465)),
         "q42": dict(_J, IsRefresh=(0, 0), DontCountHits=(0, 0), URLHash=(2868770270353813622, 2868770270353813622)),
         "q43": dict(CounterID=(62, 62), EventDate=(_D("2013-07-14"), _D("2013-07-15")), IsRefresh=(0, 0), DontCountHits=(0, 0)),
         "q20": dict(UserID=(435090932899640449, 435090932899640449)), "q2": dict(AdvEngineID=(1, None))}


def click_queries(B):
    Q = L.Queries(B)
    names = {x["name"] for x in B.dims}
    for k, c in CLICK.items():
        if set(c) <= names:
            c = {a: (v if v[0] is not None else (None, v[1])) for a, v in c.items()}
            Q.add(k, c)
    return Q


def part_zones(out, res):
    import pyarrow as pa
    import pyarrow.parquet as pq
    big = dict(thrift_string_size_limit=2 ** 31 - 1, thrift_container_size_limit=2 ** 31 - 1)
    res["errors"] = []
    try:
        res["source_neowise"] = dict(name="NEOWISE-R single-exposure source table, year 1: row-group statistics", licence="NASA/IPAC public archive; acknowledgement, DOI 10.26131/IRSA144")
        f = os.path.join(out, "neo_metadata")
        res["files_neowise"] = [fetch(NEO, f)]
        res["files_neowise"][0]["md5_published"] = "3b0a241e97d64d50755a0eea47d9cd54"
        say("MD5 equals the published one:", res["files_neowise"][0]["md5"] == res["files_neowise"][0]["md5_published"])
        t = time.time()
        md = pq.ParquetFile(f, **big).metadata
        say(f"footer read in {time.time() - t:.1f} s: {md.num_row_groups} row groups, {md.num_columns} columns, {md.num_rows:,} rows, written by {md.created_by}")
        res["schema_neowise"] = [f"{md.schema.column(j).path}: {md.schema.column(j).physical_type}" for j in range(md.num_columns)]
        say("columns:", ", ".join(res["schema_neowise"]))
        B = L.footer_boxes([md], "NEOWISE-ZONES", verbose=say)
        res["neowise_seconds"] = round(time.time() - t, 1)
        del md
        B.check()
        finish(B, L.neowise_queries(B, 20 if SMALL else 500), out, res, "neowise_zones")
        del B
    except Exception as e:
        res["errors"].append(f"NEOWISE: {type(e).__name__}: {str(e)[:300]}")
        traceback.print_exc()
    try:
        res["source_clickbench"] = dict(name="ClickBench hits, 100 Parquet files", licence="CC BY-NC-SA 4.0 (LICENSE of the ClickBench repository)", queries="github.com/ClickHouse/ClickBench")
        t = time.time()
        N = 6 if SMALL else 100

        def foot(i):
            b, tot = L.http_footer(HITS.format(i), get_range)
            return pq.ParquetFile(pa.BufferReader(b), **big).metadata, len(b), tot
        with ThreadPoolExecutor(12) as ex:
            F = list(ex.map(foot, range(N)))
        M = [x[0] for x in F]
        res["clickbench_table"] = dict(files=N, bytes=sum(x[2] for x in F), footer_bytes=sum(x[1] for x in F), rows=sum(m.num_rows for m in M), row_groups=sum(m.num_row_groups for m in M))
        say("ClickBench footers:", res["clickbench_table"], f"{time.time() - t:.1f} s")
        res["schema_clickbench"] = [f"{M[0].schema.column(j).path}: {M[0].schema.column(j).physical_type}" for j in range(M[0].num_columns)]
        num = [M[0].schema.column(j).path for j in range(M[0].num_columns) if M[0].schema.column(j).physical_type in ("INT32", "INT64", "FLOAT", "DOUBLE")]
        B = L.footer_boxes(M, "CLICKBENCH-ROWGROUPS")
        have = [x["name"] for x in B.dims]
        say(f"{len(num)} numeric columns, {len(have)} of them with row-group statistics")
        hit = []
        if "CounterID" in have:
            finish(B, click_queries(B), out, res, "clickbench_rowgroups", keep_matrix=0, write=False)
            j = B.index("CounterID")
            own = np.repeat(np.arange(N), [m.num_row_groups for m in M])
            hit = np.unique(own[(B.lo[j] <= 62) & (B.hi[j] >= 62)]).tolist()
        say("files whose CounterID range contains 62:", hit)
        res["clickbench_files_with_counter_62"] = hit
        rest = [i for i in np.random.default_rng(5).permutation(N).tolist() if i not in hit]
        use = (hit[:2] + rest)[:2 if SMALL else 5]
        res["files_clickbench"] = []
        Z = {128: [], 1024: [], 8192: []}
        off = {k: 0.0 for k in num}
        off.update({x["name"]: x["offset"] for x in B.dims})
        for i in use:
            f = os.path.join(out, f"hits_{i}.parquet")
            res["files_clickbench"].append(fetch(HITS.format(i), f))
            tab = pq.read_table(f, columns=num)
            col = {}
            for k in num:
                x = tab[k]
                if pa.types.is_date(x.type):
                    x = x.cast(pa.int32())
                elif pa.types.is_timestamp(x.type):
                    x = x.cast(pa.int64())
                col[k] = x.to_numpy()
            for b in Z:
                Z[b].append(L.zone_boxes(col, b, offsets=off))
            del tab, col
        for b, P in Z.items():
            X = L.concat_boxes(f"CLICKBENCH-ZONES-{b}", P, dict(block=b, files=use, source="ClickBench hits"))
            finish(X, click_queries(X), out, res, f"clickbench_zones_{b}", keep_matrix=0, write=b == 128)
    except Exception as e:
        res["errors"].append(f"ClickBench: {type(e).__name__}: {str(e)[:300]}")
        traceback.print_exc()
    res["workload"] = "NEOWISE: cuts recommended in section 2.3 of the Explanatory Supplement, positions random; ClickBench: numeric predicates of its public queries"


# -------------------------------------------------------------------------------------------- census of public zone maps
def census_lists():
    """Name -> list of Parquet URLs (a sample) of public tables that need no login."""
    k = 2 if SMALL else 1
    T = {}

    def s3(name, host, prefix, m):
        try:
            K = [x for x in s3_list(host, prefix, 20000) if x[1] > 1000 and not x[0].rsplit("/", 1)[-1].startswith("_")]
            i = np.unique(np.linspace(0, len(K) - 1, min(m, len(K))).astype(int))
            T[name] = [f"https://{host}/{urllib.parse.quote(K[j][0])}" for j in i]
        except Exception as e:
            T[name] = f"{type(e).__name__}: {str(e)[:150]}"
    T["NYC TLC yellow taxi 2009-01 (coordinates)"] = ["https://d37ci6vzurychx.cloudfront.net/trip-data/yellow_tripdata_2009-01.parquet"]
    T["NYC TLC yellow taxi 2024"] = [f"https://d37ci6vzurychx.cloudfront.net/trip-data/yellow_tripdata_2024-{m:02d}.parquet" for m in range(1, 13)]
    T["NYC TLC high-volume for-hire 2024"] = [f"https://d37ci6vzurychx.cloudfront.net/trip-data/fhvhv_tripdata_2024-{m:02d}.parquet" for m in range(1, 13)]
    s3("GBIF occurrences 2026-12-01", "gbif-open-data-us-east-1.s3.us-east-1.amazonaws.com", "occurrence/2026-12-01/occurrence.parquet/", 60 // k)
    s3("Ethereum transactions 2024-01 (AWS public blockchain)", "aws-public-blockchain.s3.us-east-2.amazonaws.com", "v1.0/eth/transactions/date=2024-01", 40 // k)
    try:
        r = s3_list("overturemaps-us-west-2.s3.us-west-2.amazonaws.com", "release/", delimiter="/")
        s3(f"Overture buildings {r[-1].split('/')[1]}", "overturemaps-us-west-2.s3.us-west-2.amazonaws.com", r[-1] + "theme=buildings/type=building/", 40 // k)
    except Exception as e:
        T["Overture buildings"] = f"{type(e).__name__}: {str(e)[:150]}"
    try:
        J = http().get(U("https://huggingface.co/api/datasets/HuggingFaceFW/fineweb/tree/main/data/CC-MAIN-2024-10?limit=1000"), timeout=60).json()
        F = sorted(x["path"] for x in J if x["path"].endswith(".parquet"))
        T["FineWeb CC-MAIN-2024-10 (Hugging Face)"] = [f"https://huggingface.co/datasets/HuggingFaceFW/fineweb/resolve/main/{p}" for p in F[:: max(1, len(F) // 10)][:10]]
    except Exception as e:
        T["FineWeb"] = f"{type(e).__name__}: {str(e)[:150]}"
    T["AIS vessel tracks 2024-04 (NOAA)"] = ["https://ocmgeodatastor1.blob.core.windows.net/marinecadastre/aistrack/ais-track-2024-04.parquet"]
    T["Gaia DR3 (STScI, HATS _metadata)"] = ["META:https://stpubdata.s3.us-east-1.amazonaws.com/gaia/gaia_dr3/public/hats/gaia/dataset/_metadata"]
    return T


def part_census(out, res):
    import pyarrow as pa
    import pyarrow.parquet as pq
    big = dict(thrift_string_size_limit=2 ** 31 - 1, thrift_container_size_limit=2 ** 31 - 1)
    res["source"] = "row-group statistics in the footers of public Parquet tables, read with HTTP range requests"
    res["tables"] = {}
    print(f"  {'table':52s} {'files':>5s} {'groups':>7s} {'rows/group':>10s} {'num.cols':>8s} {'<1%':>5s} {'<10%':>5s} {'>90%':>5s}   narrowest columns (mean extent / range)")
    for name, urls in census_lists().items():
        try:
            if isinstance(urls, str):
                raise IOError(urls)

            def one(u):
                if u.startswith("META:"):
                    f = os.path.join(out, "meta_" + hashlib.md5(u.encode()).hexdigest()[:8])
                    x = fetch(u[5:], f)
                    return pq.ParquetFile(f, **big).metadata, x["bytes"], x["bytes"]
                b, tot = L.http_footer(u, get_range)
                return pq.ParquetFile(pa.BufferReader(b), **big).metadata, len(b), tot
            with ThreadPoolExecutor(8) as ex:
                F = list(ex.map(one, urls))
            M = [x[0] for x in F]
            B = L.footer_boxes(M, name)
            D = []
            for j in range(B.d):
                ok = B.lo[j] != np.float32(B.dims[j]["null"]) if B.dims[j]["null"] is not None else np.ones(B.n, bool)
                l, h = B.lo[j][ok].astype(float), B.hi[j][ok].astype(float)
                rg = h.max() - l.min() if len(l) else 0.0
                D.append((float((h - l).mean() / rg) if rg > 0 else 0.0, float(rg), B.dims[j]["name"]))
            v = np.array([x[0] for x in D if x[1] > 0])
            r = dict(files_read=len(M), footer_bytes=sum(x[1] for x in F), table_bytes_of_files=sum(x[2] for x in F), rows=int(sum(m.num_rows for m in M)), row_groups=B.n,
                     rows_per_group_median=B.meta["rows_per_group"][1], columns=B.meta["columns_total"], numeric_with_statistics=B.d, constant_columns=int(sum(x[1] <= 0 for x in D)),
                     share_below_1pct=round(float((v < 0.01).mean()), 3), share_below_10pct=round(float((v < 0.1).mean()), 3), share_above_90pct=round(float((v > 0.9).mean()), 3),
                     mean_extent={x[2]: float(f"{x[0]:.3g}") for x in D}, created_by=str(M[0].created_by), page_index=bool(getattr(M[0].row_group(0).column(0), "has_column_index", False)), first_url=urls[0])
            res["tables"][name] = r
            low = sorted((x for x in D if x[1] > 0))[:4]
            print(f"  {name[:52]:52s} {len(M):5d} {B.n:7d} {r['rows_per_group_median']:10d} {B.d:8d} {r['share_below_1pct']:5.2f} {r['share_below_10pct']:5.2f} {r['share_above_90pct']:5.2f}   "
                  + ", ".join(f"{c} {a:.2g}" for a, _, c in low), flush=True)
        except Exception as e:
            res["tables"][name] = dict(error=f"{type(e).__name__}: {str(e)[:250]}")
            print(f"  {name[:52]:52s} failed: {res['tables'][name]['error']}", flush=True)


def versions():
    import platform
    import pyarrow
    v = dict(python=platform.python_version(), numpy=np.__version__, pyarrow=pyarrow.__version__, requests=requests.__version__)
    try:
        import numcodecs
        v["numcodecs"] = numcodecs.__version__
    except ImportError:
        pass
    return v


PARTS = dict(ais=part_ais, gbif=part_gbif, era5=part_era5, zones=part_zones, census=part_census)


PARTS["era5levels"] = lambda out, res: part_era5(out, res, ("temperature", "relative_humidity", "wind_speed"))


def main(script=__file__):
    part, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    res = dict(part=part, started_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), loaders_sha256=L.sha256_file(L.__file__), probe_sha256=L.sha256_file(script), status="stopped before the end",
               json_path=os.path.join(out, part + ".json"), versions=versions())
    tmp = os.path.join(out, "files_" + part)                         # downloads and box files stay here
    os.makedirs(tmp, exist_ok=True)
    try:
        PARTS[part](tmp, res)
        res["status"] = "ok" if not [e for e in res.get("errors", []) if part == "zones"] else "partly"
    except Exception as e:
        traceback.print_exc()
        res["status"], res["error"] = "failed", f"{type(e).__name__}: {str(e)[:500]}"
    checkpoint(res)
    say(f"PART {part}: {res['status']}, {res['seconds']} s, peak memory {res['peak_rss_mb']} MB")


if __name__ == "__main__":
    main()
