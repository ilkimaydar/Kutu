"""npz of prep_data.py -> binary files of bbcli. An interval end at the border of the domain (0 or 1) of an intersects or
contained-by query is written as 'not given' (all boxes lie in [0, 1], so the condition is empty)."""
import numpy as np, sys
def wbox(f, lo, hi):
    n, d = lo.shape
    with open(f, "wb") as o: np.array([n, d], np.int64).tofile(o); np.concatenate([lo, hi], 1).astype(np.float32).tofile(o)
def wq(f, ql, qh, rel, free01=True):
    q, d = ql.shape
    with open(f, "wb") as o:
        np.array([q, d], np.int64).tofile(o)
        for i in range(q):
            has = np.full(d, 3, np.uint8)
            if free01 and rel[i] in (0, 1): has -= ((ql[i] <= 0) * 1).astype(np.uint8); has -= ((qh[i] >= 1) * 2).astype(np.uint8)
            o.write(np.uint8(rel[i]).tobytes() + has.tobytes() + ql[i].astype(np.float32).tobytes() + qh[i].astype(np.float32).tobytes())
if __name__ == "__main__":
    for name in ("AIS6", "GULL6"):
        Z = np.load(f"data/{name}.npz"); wbox(f"data/{name}.box", Z["lo"], Z["hi"])
        for t in ("tr", "te"): wq(f"data/{name}.{t}", Z[t + "_ql"], Z[t + "_qh"], Z[t + "_rel"])
