"""Many GBIF snapshot files -> engine files of one large set. usage: prep100.py OUTDIR NAME MAX_ROWS PROCESSES
The files come in the seeded order of the set gbif8, so its 27 files are the first ones. Every worker turns nine files into boxes; the taxon numbers of its own small tree are replaced by those of the tree of
all files. The frozen requests carry taxon numbers of the 27-file tree; they are carried over by the names: a request for one taxon asks for the same taxon in the large tree, a request for several taxa for the
span from the first to the last of them."""
import bisect, gzip, json, os, pickle, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import loaders as L, box_probe as P
from engine_files import raw, sha, write_queries
OUT, NAME, MAXR, NP = sys.argv[1], sys.argv[2], int(float(sys.argv[3])), int(sys.argv[4]); T0 = time.time(); TMP = os.path.join(OUT, "raw_" + NAME); os.makedirs(TMP, exist_ok=True); SMALL = os.environ.get("BOX_SMALL") == "1"
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
def part(job):
    i, files = job; B, info = L.gbif_boxes(files, max_rows=10 ** 9); B.check(); np.save(os.path.join(TMP, f"lo{i}.npy"), B.lo); np.save(os.path.join(TMP, f"hi{i}.npy"), B.hi)
    with open(os.path.join(TMP, f"tree{i}.pkl"), "wb") as f: pickle.dump(info["taxa"].nodes, f)
    return i, B.n, B.dims
def carry(T, U, a, b):
    """interval [a, b] of the small tree T -> interval of the large tree U"""
    a, b = int(a), int(b); p = T.nodes[a]
    if T.interval(p)[1] == b: return U.interval(p)
    q = T.nodes[b]
    while len(q) > 1 and T.id[q[:-1]] >= a and T.interval(q[:-1])[1] == b: q = q[:-1]
    return U.id[p], U.interval(q)[1]
def main():
    snap, host = "2026-12-01", "gbif-open-data-us-east-1.s3.us-east-1.amazonaws.com"; keys = [k for k in P.s3_list(host, f"occurrence/{snap}/occurrence.parquet/") if k[1] > 0]; order = np.random.default_rng(20261223).permutation(len(keys)); want = MAXR * 69; pick, tot, first = [], 0, None
    for i in order:
        pick.append(keys[i]); tot += keys[i][1]
        if first is None and tot >= (3e6 if SMALL else 7.0e8): first = len(pick)
        if first and tot >= want * 1.05: break
    if first is None and SMALL: first = max(1, len(pick) // 2)
    say(f"{len(pick)} files, {tot / 1e9:.2f} GB; the first {first} are those of gbif8"); loc = lambda k: os.path.join(TMP, "g_" + k[0].rsplit("/", 1)[1] + ".parquet")
    with P.ThreadPoolExecutor(12) as ex: files = list(ex.map(lambda k: P.fetch(f"https://{host}/{k[0]}", loc(k)), pick))
    say("downloaded"); cuts = list(range(0, first, 9)) + list(range(first, len(pick), 9)) + [len(pick)]; jobs = [(i, [loc(k) for k in pick[a:b]]) for i, (a, b) in enumerate(zip(cuts, cuts[1:]))]; small_jobs = {i for i, a in enumerate(cuts[:-1]) if a < first}
    with ProcessPoolExecutor(NP) as ex: got = {i: (n, dims) for i, n, dims in ex.map(part, jobs)}
    trees = {}; [trees.__setitem__(i, pickle.load(open(os.path.join(TMP, f"tree{i}.pkl"), "rb"))) for i in got]; say("read", sum(n for n, _ in got.values()), "records")
    T, U = L.Taxa(set().union(*(trees[i] for i in small_jobs))), L.Taxa(set().union(*trees.values())); n0 = sum(got[i][0] for i in small_jobs); N = min(MAXR, sum(n for n, _ in got.values())); say(f"taxon tree: {len(T.nodes)} names in the {n0} records of gbif8, {len(U.nodes)} in all files")
    lo, hi = np.empty((8, N), np.float32), np.empty((8, N), np.float32); s = 0
    for i in sorted(got):
        a, b = np.load(os.path.join(TMP, f"lo{i}.npy")), np.load(os.path.join(TMP, f"hi{i}.npy")); e = min(N, s + a.shape[1]); m = np.array([U.id[p] for p in trees[i]], np.float32); t = a[7]; ok = t >= 0; t[ok] = m[t[ok].astype(np.int64)]; b[7] = t; lo[:, s:e], hi[:, s:e] = a[:, :e - s], b[:, :e - s]; s = e
        if s >= N: break
    box = L.BoxSet("GBIF-8D", got[0][1], lo, hi); box.check(); del a, b; say("boxes", box.n)
    J = json.load(gzip.open("gbif_queries.json.gz", "rt")); assert J["dimensions"] == [D["name"] for D in box.dims]; assert SMALL or J["boxes"] == n0, "the first files do not give the set gbif8"
    Q, page, same, many = L.Queries(box), [], 0, 0; rows = J["queries"] if not SMALL else [r for r in J["queries"] if "taxon" not in r[4] or r[4]["taxon"][1] < len(T.nodes)][:400]
    for key, created, pg, delivered, cons, m, *more in rows:
        c = {k: tuple(v) for k, v in cons.items()}
        if "taxon" in c: a, b = c["taxon"]; one = T.interval(T.nodes[int(a)])[1] == int(b); same += one; many += not one; x, y = carry(T, U, a, b); c["taxon"] = (float(x), float(y))
        Q.add("download_log", c, key); page.append(pg)
    say(f"{len(page)} requests, {same} ask for one taxon, {many} for a span of taxa"); lo, hi, a, b, g, rel, info = raw(box, Q); del box; m = len(page); k = int(round(0.3 * m)); tr, te = np.arange(k), np.arange(k, m); p = os.path.join(OUT, NAME); page = np.array(page); say("scaled")
    with open(p + ".box", "wb") as f:
        np.array([N, 8], np.int64).tofile(f)
        for s in range(0, N, 1 << 18): np.concatenate([lo[s:s + (1 << 18)], hi[s:s + (1 << 18)]], 1).tofile(f)
    del lo, hi; write_queries(p + ".tr", a, b, g, rel, tr); write_queries(p + ".te", a, b, g, rel, te); say("written")
    json.dump(dict(n=int(N), d=8, dims=info, queries=m, train=int(len(tr)), test=int(len(te)), groups_test=[int(x) for x in page[te]], ndims_test=[int(x) for x in (g[te] > 0).sum(1)], bytes=os.path.getsize(p + ".box"), sha256=sha(p + ".box"), sha256_train=sha(p + ".tr"), sha256_test=sha(p + ".te"), files=len(pick), source_bytes=int(tot),
                   source_sha256=__import__("hashlib").sha256("".join(sorted(f["sha256"] for f in files)).encode()).hexdigest(), taxa_small=len(T.nodes), taxa=len(U.nodes), one_taxon=int(same), span_of_taxa=int(many), seconds=round(time.time() - T0)), open(p + ".json", "w"))
    for f in os.listdir(TMP):
        if f.endswith((".npy", ".parquet")): open(os.path.join(TMP, f), "w").close()                                                                             # the disk is needed for the page files
    say(NAME, "done:", N, "boxes, sha256", json.load(open(p + ".json"))["sha256"])
if __name__ == "__main__": main()
