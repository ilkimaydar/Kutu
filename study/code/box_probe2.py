#!/usr/bin/env python3
"""box_probe2.py <part> <folder>: second round of public sources for box data (parts av2 flows gaia osm smart scenes).
Same output as box_probe.py, whose helpers it uses. No login, no token."""
import csv
import io
import os
import sys
import time
import urllib.parse
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import box_probe as P
import loaders as L

say, fetch, SMALL = P.say, P.fetch, P.SMALL
D8 = np.datetime64


def head_part(urls, dest, nbytes):
    """First nbytes of a large file with ranged requests; returns the record of the prefix."""
    import hashlib
    t, err = time.time(), None
    for u in urls:
        try:
            _, total = P.get_range(u, 0, 16)
            n = min(nbytes, total)
            step = 1 << 24
            with ThreadPoolExecutor(6) as ex, open(dest, "wb") as f:
                h = hashlib.sha256()
                for b in ex.map(lambda s: P.get_range(u, s, min(step, n - s))[0], range(0, n, step)):
                    f.write(b)
                    h.update(b)
            r = dict(url=u, bytes_of_the_file=total, prefix_bytes=n, sha256_of_prefix=h.hexdigest(), seconds=round(time.time() - t, 1))
            say(r)
            return r
        except Exception as e:
            err = e
            say("failed:", u, type(e).__name__, str(e)[:150])
    raise err


def part_av2(out, res):
    import pyarrow.feather as pf
    import pyarrow as pa
    res["source"] = dict(name="Argoverse 2 sensor data set, 3-D cuboids of train and val", licence="CC BY-NC-SA 4.0")
    h = "argoverse.s3.us-east-1.amazonaws.com"
    logs = []
    for k in ("val", "train"):
        logs += P.s3_list(h, f"datasets/av2/sensor/{k}/", delimiter="/")
    say(len(logs), "logs")
    H, size = P.hashlib.sha256(), 0

    def get(p):
        r = P.http().get(P.U(f"https://{h}/{urllib.parse.quote(p)}"), timeout=(20, 60))
        r.raise_for_status()
        return r.content
    t, codes, LO, HI, dims, ego = time.time(), {}, [], [], None, []
    with ThreadPoolExecutor(16) as ex:
        for k, (a, b) in enumerate(ex.map(lambda p: (get(p + "annotations.feather"), get(p + "city_SE3_egovehicle.feather")), logs)):
            H.update(a)
            H.update(b)
            size += len(a) + len(b)
            ann, pose = pf.read_table(pa.BufferReader(a)), pf.read_table(pa.BufferReader(b))
            if k == 0:
                res["schema"] = [f"{x.name}: {x.type}" for x in ann.schema]
            B = L.av2_boxes(ann, pose, codes=codes)
            LO.append(np.vstack([np.full((1, B.n), k, np.float32), B.lo]))
            HI.append(np.vstack([np.full((1, B.n), k, np.float32), B.hi]))
            i = pose.num_rows // 2
            ego.append((float(pose["tx_m"][i].as_py()), float(pose["ty_m"][i].as_py()), float((pose["timestamp_ns"][i].as_py() - B.meta["t0_ns"]) / 1e9)))
            dims = [L.dim("log", "number", vmin=0.0, kind="attribute")] + B.dims
    B = L.BoxSet("AV2-7D", dims, np.concatenate(LO, 1), np.concatenate(HI, 1), dict(source="Argoverse 2", logs=len(logs), categories=codes))
    del LO, HI
    B.check()
    res["files"] = [dict(url=f"https://{h}/datasets/av2/sensor/", objects=2 * len(logs), bytes=size, sha256_in_order=H.hexdigest(), seconds=round(time.time() - t, 1))]
    say(res["files"][0])
    rng = np.random.default_rng(1)
    Q = L.Queries(B)
    for k in rng.choice(len(logs), min(300, len(logs)), replace=False):
        x, y, s = ego[k]
        w = dict(log=(k, k), time=(s, s + 2))
        Q.add("near_ego_50m", dict(w, x=(x - 50, x + 50), y=(y - 50, y + 50)))
        Q.add("pedestrian_20m", dict(w, x=(x - 20, x + 20), y=(y - 20, y + 20), category=(codes.get("PEDESTRIAN", 0),) * 2))
    P.finish(B, Q, out, res, "av2")
    res["workload"] = "ours: 100 m and 40 m squares around the vehicle for two seconds, with and without a category"


def part_flows(out, res):
    res["source"] = dict(name="CSE-CIC-IDS2018 flows (CICFlowMeter)", licence="free redistribution with citation (page of the Canadian Institute for Cybersecurity)")
    b = "https://cse-cic-ids2018.s3.ca-central-1.amazonaws.com/Processed%20Traffic%20Data%20for%20ML%20Algorithms/"
    names = ["Thursday-01-03-2018", "Wednesday-28-02-2018", "Wednesday-21-02-2018"][:1 if SMALL else 3]
    res["files"], parts = [], []
    for n in names:
        f = os.path.join(out, n + ".csv")
        res["files"].append(fetch(f"{b}{n}_TrafficForML_CICFlowMeter.csv", f))
        res.setdefault("schema", open(f).readline().strip().split(","))
        parts.append(L.flow_boxes(f, t0=D8("2018-02-14", "s").astype("int64")))
        say(n, parts[-1].n, "flows", parts[-1].meta)
    B = L.concat_boxes("FLOW-15D", parts, dict(source="CSE-CIC-IDS2018", files=names))
    del parts
    B.check()
    rng, Q = np.random.default_rng(1), L.Queries(B)
    t = B.lo[0].astype(float) + B.dims[0]["offset"]
    for s in t[rng.integers(0, B.n, 100)]:
        for p in (21, 22, 80, 443, 445, 3389, 8080):
            Q.add("service_hour", dict(time=(s - 1800, s + 1800), dst_port=(p, p)))
        Q.add("slow_beacon", dict(time=(s - 7200, s + 7200), idle=(6e7, None), fwd_bytes=(None, 2000), pkt_len=(None, 600, 1)))
        Q.add("udp_flood", dict(time=(s - 1800, s + 1800), protocol=(17, 17), fwd_pkts=(1000, None), flow_iat=(None, 1e5, 1)))
    P.finish(B, Q, out, res, "flow15")
    res["workload"] = "ours: service port and hour; long idle flows with few small packets; UDP floods"


def part_gaia(out, res):
    import pyarrow.parquet as pq
    res["source"] = dict(name="Gaia DR3 sources, HATS copy of STScI on AWS", licence="CC BY-NC 3.0 IGO (ESA page); acknowledgement of ESA/Gaia/DPAC")
    base = "https://stpubdata.s3.us-east-1.amazonaws.com/gaia/gaia_dr3/public/hats/gaia/"
    r = P.http().get(P.U(base + "partition_info.csv"), timeout=60)
    r.raise_for_status()
    part = [(int(x["Norder"]), int(x["Npix"])) for x in csv.DictReader(io.StringIO(r.text))]
    win = None
    q = 'SELECT * FROM "J/A+A/673/A114/clusters"'
    for u in ("https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?" + urllib.parse.urlencode(dict(request="doQuery", lang="ADQL", format="csv", maxrec=20000, query=q)),
              "https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=J/A%2bA/673/A114/clusters&-out.all&-out.max=unlimited"):
        try:
            f = os.path.join(out, "clusters.txt")
            res["clusters"] = fetch(u, f)
            win = L.cluster_table(open(f, errors="replace").read())
            res["clusters"]["windows"] = len(win)
            say(len(win), "cluster windows")
            if win:
                break
        except Exception as e:
            say("cluster catalogue failed:", u[:80], type(e).__name__, str(e)[:120])
    pick = [part[len(part) // 2]]
    if win:
        try:
            import healpy as hp
            c = {}
            ra = np.array([(w["ra"][0] + w["ra"][1]) / 2 % 360 for w in win])
            de = np.array([(w["dec"][0] + w["dec"][1]) / 2 for w in win])
            have = set(part)
            for o in {x[0] for x in part}:
                for p in hp.ang2pix(2 ** o, ra, de, nest=True, lonlat=True).tolist():
                    if (o, p) in have:
                        c[(o, p)] = c.get((o, p), 0) + 1
            pick = sorted(c, key=lambda k: -c[k])[:3]
            say("tiles", pick, "hold", [c[k] for k in pick], "cluster centres")
        except ImportError:
            say("no healpy: a tile without regard to clusters")
    res["files"], tabs = [], []
    for o, p in pick:
        f = os.path.join(out, f"gaia_{o}_{p}.parquet")
        res["files"].append(fetch(f"{base}dataset/Norder={o}/Dir={p // 10000 * 10000}/Npix={p}.parquet", f))
        pf = pq.ParquetFile(f)
        res["schema"] = [f"{x.name}: {x.type}" for x in pf.schema_arrow]
        say(pf.metadata.num_rows, "rows,", pf.metadata.num_row_groups, "row groups,", len(res["schema"]), "columns")
        tabs.append(f)
    cols = ["ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "radial_velocity", "radial_velocity_error"] + \
        [f"phot_{b}_{q}" for b in ("g", "bp", "rp") for q in ("mean_mag", "mean_flux_over_error")]
    import pyarrow as pa
    B = L.gaia_boxes(pa.concat_tables([pq.read_table(f, columns=cols) for f in tabs]))
    B.check()
    Q = L.Queries(B)
    n = 0
    for w in win or []:
        x, y = (w["ra"][0] + w["ra"][1]) / 2, (w["dec"][0] + w["dec"][1]) / 2
        if ((np.abs(B.lo[0] - x) < 0.02) & (np.abs(B.lo[1] - y) < 0.02)).any():      # a star of our tiles beside the centre
            Q.add("cluster_members", w)
            Q.add("cluster_field", dict(ra=w["ra"], dec=w["dec"]))
            n += 1
    if not n:
        rng = np.random.default_rng(1)
        for i in rng.integers(0, B.n, 300):
            m = (B.lo[:, i].astype(float) + B.hi[:, i]) / 2
            if m[2] > -1000:
                Q.add("star_field_ours", dict(ra=(m[0] - .3, m[0] + .3), dec=(m[1] - .3, m[1] + .3), parallax=(m[2] - .2, m[2] + .2), pmra=(m[3] - .5, m[3] + .5), pmdec=(m[4] - .5, m[4] + .5)))
    P.finish(B, Q, out, res, "gaia9")
    res["workload"] = f"{n} real open clusters of Hunt and Reffert 2023 inside the tile: position, proper motion and parallax windows of 3 standard deviations"


def part_osm(out, res):
    res["source"] = dict(name="OpenStreetMap changesets", licence="ODbL 1.0")
    k = "changesets/osm/2026/changesets-260525.osm.bz2"
    f = os.path.join(out, "changesets_prefix.osm.bz2")
    res["files"] = [head_part([f"https://osm-planet-us-west-2.s3.dualstack.us-west-2.amazonaws.com/{k}", f"https://osm-planet-eu-central-1.s3.dualstack.eu-central-1.amazonaws.com/{k}"], f, 220_000_000)]
    t = time.time()
    B = L.changeset_boxes(f, max_n=5_000_000)
    res["build_seconds"] = round(time.time() - t, 1)
    B.check()
    rng, Q = np.random.default_rng(1), L.Queries(B)
    for i in rng.integers(0, B.n, 600):
        c = (B.lo[:3, i].astype(float) + B.hi[:3, i]) / 2
        s, w = 10 ** rng.uniform(-2, 0.7), 86400 * 10 ** rng.uniform(0, 2)
        o = B.dims[2]["offset"]
        Q.add("api_bbox_time", dict(lon=(c[0] - s / 2, c[0] + s / 2), lat=(c[1] - s / 2, c[1] + s / 2), time=(c[2] + o - w / 2, c[2] + o + w / 2)))
    P.finish(B, Q, out, res, "osmcs5")
    res["workload"] = "semantics of the official call GET /api/0.6/changesets?bbox=&time=T1,T2; places, sizes and dates ours"


def part_smart(out, res):
    res["source"] = dict(name="Backblaze drive statistics, first quarter of 2018", licence="free with citation; the data themselves may not be sold")
    f = os.path.join(out, "data_Q1_2018.zip")
    res["files"] = [fetch("https://f001.backblazeb2.com/file/Backblaze-Hard-Drive-Data/data_Q1_2018.zip", f)]
    z = zipfile.ZipFile(f)
    n = [x for x in z.namelist() if x.endswith(".csv") and "MACOSX" not in x]
    res["schema"] = z.open(n[0]).readline().decode().strip().split(",")
    say(len(n), "daily files,", len(res["schema"]), "columns")
    t = time.time()
    B = L.smart_boxes(f, verbose=say)
    res["build_seconds"] = round(time.time() - t, 1)
    B.check()
    Q = L.Queries(B)
    five = (5, 187, 188, 197, 198)
    T = float(B.hi[0].max())
    for d in np.arange(0, T + 1, 7):
        w = {"day": (float(d) + B.dims[0]["offset"], float(d) + 6 + B.dims[0]["offset"])}
        for a in five:
            Q.add("one_of_the_five", dict(w, **{f"smart_{a}_raw": (1, None)}))
            for b in five:
                if b > a:
                    Q.add("two_of_the_five", dict(w, **{f"smart_{a}_raw": (1, None), f"smart_{b}_raw": (1, None)}))
    for a in five:
        Q.add("failed_with_warning", {"failure": (1, None), f"smart_{a}_raw": (1, None)})
    P.finish(B, Q, out, res, "smart43", keep_matrix=0)
    res["workload"] = "raw value above zero of SMART 5, 187, 188, 197, 198 (Backblaze blog on failure indicators), per week"


def part_scenes(out, res):
    res["source"] = dict(name="Landsat scene index of the public Google bucket (updated 2022-01-20)", licence="Landsat data are in the public domain (USGS)")
    f = os.path.join(out, "landsat_index_prefix.csv.gz")
    res["files"] = [head_part(["https://storage.googleapis.com/gcp-public-data-landsat/index.csv.gz"], f, 260_000_000)]
    t = time.time()
    B = L.scene_boxes(f, max_rows=6_000_000)
    res["build_seconds"] = round(time.time() - t, 1)
    res["schema"] = B.meta["columns"]
    B.check()
    rng, Q = np.random.default_rng(1), L.Queries(B)
    for i in rng.integers(0, B.n, 600):
        c = (B.lo[:3, i].astype(float) + B.hi[:3, i]) / 2
        s, w = 10 ** rng.uniform(-1, 0.7), float(rng.choice([16, 32, 90, 365]))
        q = dict(lon=(c[0] - s / 2, c[0] + s / 2), lat=(c[1] - s / 2, c[1] + s / 2), time=(c[2] - w / 2, c[2] + w / 2))
        Q.add("area_and_dates", q)
        Q.add("area_dates_cloud10", dict(q, cloud=(0, 10)))
    P.finish(B, Q, out, res, "scenes5")
    res["workload"] = "area, dates and cloud cover 0 to 10 percent (example of the STAC query extension); places, sizes and dates ours"


if __name__ == "__main__":
    P.PARTS.update(av2=part_av2, flows=part_flows, gaia=part_gaia, osm=part_osm, smart=part_smart, scenes=part_scenes)
    P.main(__file__)
