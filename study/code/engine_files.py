"""Boxes and queries -> binary files of the engine (functions of prep.py)."""
import hashlib
import numpy as np
import loaders as L
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def write_queries(path, a, b, g, rel, idx):
    with open(path, "wb") as f:
        np.array([len(idx), a.shape[1]], np.int64).tofile(f)
        for i in idx:
            r = np.unique(rel[i][g[i] > 0]); one = len(r) <= 1; pred = np.uint8((r[0] if len(r) else 0) if one else 4); has = g[i] if one else (g[i] | (rel[i] << 2))
            f.write(pred.tobytes() + has.astype(np.uint8).tobytes() + a[i].astype(np.float32).tobytes() + b[i].astype(np.float32).tobytes())
def whole_scale(x):
    """smallest s in 1, 10, 100, 1000 for which all x * s are whole numbers (up to float32 rounding) below 2^24, else 0"""
    x = x.astype(np.float64)
    for s in (1.0, 10.0, 100.0, 1000.0):
        z = x[:200000] * s
        if (np.abs(z - np.rint(z)) > np.maximum(1e-9, 2.5e-7 * np.abs(z))).any(): continue                    # one value that is no whole number is enough
        y = x * s; tol = np.maximum(1e-9, 2.5e-7 * np.abs(y))
        if tol.max() < 0.02 and np.abs(y).max() < 2 ** 24 and (np.abs(y - np.rint(y)) <= tol).all(): return s
    return 0.0
def raw(box, Q):
    """boxes and queries in physical units; whole numbers exactly; missing values just below the valid range"""
    lo, hi = np.empty((box.n, box.d), np.float32), np.empty((box.n, box.d), np.float32); ql, qh, rel = Q.arrays(); g = np.zeros(ql.shape, np.uint8); info = []
    for j in range(box.d):
        D = box.dims[j]; ok = np.ones(box.n, bool) if D["null"] is None else box.lo[j] != np.float32(D["null"]); l, h = box.lo[j][ok], box.hi[j][ok]; u, v = np.isfinite(ql[:, j]), np.isfinite(qh[:, j]); g[:, j] = u * 1 + v * 2
        if not ok.any(): lo[:, j] = hi[:, j] = 0; info.append(dict(name=D["name"], unit=D["unit"], whole_scale=1.0, missing=int(box.n))); ql[u, j] = 1; qh[v, j] = 1; continue
        s = whole_scale(l); s = max(s, whole_scale(h)) if s and whole_scale(h) else 0.0
        if s: l, h = np.rint(l.astype(np.float64) * s), np.rint(h.astype(np.float64) * s); miss = l.min() - 1
        else: miss = float(l.min()) - max(1e-3, 0.05 * (float(h.max()) - float(l.min())))
        vmin = float(l.min()); lo[ok, j], hi[ok, j] = l, h; lo[~ok, j] = hi[~ok, j] = np.float32(miss)
        for q, m, f in ((ql, u, L.f32_down), (qh, v, L.f32_up)):
            x = q[m, j] * (s or 1.0); r = np.rint(x); x = np.where(np.abs(x - r) <= 1e-9 * np.maximum(1, np.abs(x)), r, x) if s else x
            q[m, j] = f(np.maximum(x, vmin) if q is ql and D["null"] is not None else x)
        if D["null"] is not None: z = v & ~u; ql[z, j] = vmin; g[z, j] |= 1                                    # an upper limit alone must not let missing values in
        info.append(dict(name=D["name"], unit=D["unit"], whole_scale=s, missing=int((~ok).sum())))
    return lo, hi, np.where(g & 1, ql, 0).astype(np.float32), np.where(g & 2, qh, 0).astype(np.float32), g, rel, info
