"""An index for boxes in many dimensions, exact answers, few pages read.

A query names the dimensions that it limits: {dimension: (low, high)}, None for an open end. Relations between a box and the query range:
    "intersects"     the box and the range have a point in common in every limited dimension
    "inside"         the box lies in the range
    "contains"       the box covers the range
    "equals"         the box has exactly these bounds
Bounds are floats of 32 bits, as in our experiments. A box with a bound that such a float cannot hold is refused; the ends of a query may be any numbers, they are rounded
to the side that leaves the answer unchanged.
A missing value needs a mark, a number below the smallest value of its dimension. If the values are whole numbers (days, identifiers), the mark has to be a whole number, too: one
fraction makes the index treat the whole dimension as measurements, and a box whose day equals the end of a query then stays undecided. An open lower end finds the marked boxes, too."""
from __future__ import annotations

import ctypes
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import threading
from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = ["-O3", "-march=native", "-std=c++17", "-fopenmp", "-pthread", "-w"]
KIT = ("registry", "trees", "zonemap", "scan", "grid2l", "hint")
RELATIONS = {"intersects": 0, "inside": 1, "contains": 2, "equals": 3}
RULES = {"bits by cuts": ("P", "auto"), "bits by cuts, blocks along a curve": ("H", "auto"), "equal bits": ("H", "eqv"), "one weight per dimension": ("H", "col2"), "weights as published": ("H", "rot2")}
ALIAS = {"ours": "bits by cuts", "ours, blocks along a curve": "bits by cuts, blocks along a curve"}      # names of earlier versions
METHODS = {"bits by cuts": "P:auto:{S}:b", "bits by cuts, blocks along a curve": "H:auto:{S}:b", "equal bits": "H:eqv:{S}:b", "weights as published": "H:rot2:{S}:b", "one weight per dimension": "H:col2:{S}:b", "packed R-tree": "R:packed:64:{C}", "block index": "Z:zone:{M}",
           "query-driven blocks": "K:qdtree:{M}", "CR-tree": "K:crtree:{M}", "zone maps": "K:zonemap:{M}", "one byte per side": "K:colscan8:{B}"}
"""bits by cuts: the rule of this package. A side gets bits by the ends of the logged queries that fall into its range, on blocks of boxes that the same queries ask for together, which reads fewer pages if later queries resemble the log; along a curve:
the same bits on blocks along a Hilbert curve, the order that we recommend, because by time the first one was never clearly faster. The next three share the bits in another way on the same kind of index: equally, by the published rule of Rotem, Stockinger and Wu
(2006), by the best weight per dimension. The others keep no bits of the bounds and use the same memory for a directory and a page cache that the log has filled, or are published
methods in programs of our own (folder engine/kit, written after the papers): query-driven blocks (Qd-tree, 2020), CR-tree (2001), zone maps, a scan of one byte per side."""


def _built(name: str, sources: Sequence[str], make) -> str:
    """path of a compiled part; built once per version of the sources and per processor"""
    src, h = os.path.join(HERE, "engine"), hashlib.sha256(" ".join(FLAGS).encode())
    for f in sources:
        with open(os.path.join(src, f), "rb") as g:
            h.update(f.encode() + g.read())
    if os.path.isfile("/proc/cpuinfo"):
        with open("/proc/cpuinfo", encoding="utf-8", errors="ignore") as g:
            h.update(next((x for x in g if x.startswith("flags")), "").encode())
    folder = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache"), "kutu", h.hexdigest()[:16])
    target = os.path.join(folder, name)
    if not os.path.isfile(target):
        cxx = os.environ.get("CXX") or shutil.which("g++")
        if not cxx:
            raise RuntimeError("kutu needs a C++17 compiler with OpenMP (g++) to build its index once; none was found")
        os.makedirs(folder, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=folder) as d:
            for cmd in make(cxx, src, os.path.join(d, name), d):
                r = subprocess.run(cmd, capture_output=True, text=True)
                if r.returncode:
                    raise RuntimeError("the index could not be built:\n" + r.stderr[-2000:])
            os.replace(os.path.join(d, name), target)
    return target


def library() -> ctypes.CDLL:
    """the index as a shared library"""
    global _LIB
    if _LIB is None:
        os.environ.setdefault("OMP_WAIT_POLICY", "passive")               # threads that wait do not keep the processors busy
        p = _built("libkutu.so", ("api.cpp", "bbcli.cpp", "boxbits.hpp"), lambda cxx, src, out, d: [[cxx, *FLAGS, "-shared", "-fPIC", "-o", out, os.path.join(src, "api.cpp")]])
        L = ctypes.CDLL(p)
        L.kutu_error.restype = ctypes.c_char_p
        L.kutu_build.restype = ctypes.c_void_p
        L.kutu_build.argtypes = [ctypes.c_int64, ctypes.c_int64, ctypes.c_void_p, ctypes.c_int64, *[ctypes.c_void_p] * 4, ctypes.c_double, ctypes.c_char_p, ctypes.c_char_p]
        L.kutu_info.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        L.kutu_search.restype = ctypes.c_int64
        L.kutu_search.argtypes = [ctypes.c_void_p, ctypes.c_int64, *[ctypes.c_void_p] * 5, ctypes.c_int]
        L.kutu_take.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        L.kutu_free.argtypes = [ctypes.c_void_p]
        _LIB = L
    return _LIB


_LIB = None


def tool() -> str:
    """the command line tool of the experiments with the published methods (built at the first comparison, one to two minutes)"""
    files = ["bbcli.cpp", "boxbits.hpp", *sorted("kit/" + f for f in os.listdir(os.path.join(HERE, "engine", "kit")) if f.endswith((".cpp", ".hpp")))]

    def make(cxx, src, out, d):
        parts = [[cxx, *FLAGS, "-DNO_BOOST", "-c", "-o", f"{d}/{f}.o", f"{src}/kit/{f}.cpp"] for f in KIT]
        return [*parts, [cxx, *FLAGS, "-DWITH_KIT", "-o", out, f"{src}/bbcli.cpp", *[f"{d}/{f}.o" for f in KIT]]]
    return _built("bbcli", files, make)


def _boxes(low, high, rounded) -> np.ndarray:
    a, b = np.asarray(low), np.asarray(high)
    if a.ndim != 2 or a.shape != b.shape or not len(a):
        raise ValueError("low and high must be two arrays of the same shape (boxes, dimensions)")
    rows = np.empty((len(a), 2 * a.shape[1]), np.float32)
    rows[:, :a.shape[1]], rows[:, a.shape[1]:] = a, b
    if not np.isfinite(rows).all():
        raise ValueError("every bound must be a finite number")
    if not rounded and not (np.array_equal(rows[:, :a.shape[1]], a) and np.array_equal(rows[:, a.shape[1]:], b)):
        raise ValueError("some bounds need more than 32 bits; round them yourself (low.astype('float32')) or pass rounded=True, then the answers are exact for the rounded boxes")
    if (rows[:, a.shape[1]:] < rows[:, :a.shape[1]]).any():
        raise ValueError("a box has a high side below its low side")
    return rows


def _toward(x: float, up: bool) -> np.float32:
    """the smallest float of 32 bits that is not below x, or the largest that is not above it"""
    with np.errstate(over="ignore"):
        f = np.float32(x)
    if (float(f) < x) if up else (float(f) > x):
        f = np.nextafter(f, np.float32(np.inf if up else -np.inf))
    return np.float32(np.clip(f, np.finfo(np.float32).min, np.finfo(np.float32).max))


def _queries(Q: Sequence[Mapping], relation: str, d: int, names: Sequence[str]):
    if relation not in RELATIONS:
        raise ValueError(f"unknown relation {relation!r}; choose one of: {', '.join(RELATIONS)}")
    pred, has = np.full(len(Q), RELATIONS[relation], np.uint8), np.zeros((len(Q), d), np.uint8)
    a, b = np.zeros((len(Q), d), np.float32), np.zeros((len(Q), d), np.float32)
    at = {n: j for j, n in enumerate(names)}
    outward = relation == "contains"                                     # low side <= a and high side >= b: a may go down, b up; otherwise the other way round
    for i, q in enumerate(Q):
        if not isinstance(q, Mapping):
            raise TypeError(f"query {i} is no dictionary; a query looks like {{'x': (0.30, 0.32), 'time': (0.5, None)}}")
        for k, ends in q.items():
            j = at[k] if k in at else k if isinstance(k, (int, np.integer)) else -1
            if not 0 <= j < d:
                raise ValueError(f"query {i}: no dimension {k!r}; there are {', '.join(map(repr, names)) or f'the numbers 0 to {d - 1}'}")
            if not isinstance(ends, (tuple, list, np.ndarray)) or len(ends) != 2 or any(x is not None and x != x for x in ends):
                raise ValueError(f"query {i}, dimension {k!r}: give a pair (low, high), None for an open end")
            lo, hi = ends
            if lo is not None and hi is not None and hi < lo:
                raise ValueError(f"query {i}, dimension {k!r}: the upper end lies below the lower one")
            if relation == "equals" and any(x is not None and float(np.float32(x)) != float(x) for x in (lo, hi)):
                raise ValueError(f"query {i}, dimension {k!r}: no bound of 32 bits can be equal to this number")
            if lo is not None:
                a[i, j] = _toward(float(lo), not outward) if relation != "equals" else np.float32(lo)
                has[i, j] |= 1
            if hi is not None:
                b[i, j] = _toward(float(hi), outward) if relation != "equals" else np.float32(hi)
                has[i, j] |= 2
    return pred, has, a, b


@dataclass(frozen=True)
class Answers:
    counts: np.ndarray         # boxes per query
    undecided: np.ndarray      # boxes per query whose exact bounds had to be looked at
    pages: np.ndarray          # pages of 4,096 bytes that hold these boxes, if they lie on a disk, packed without loss
    ids: tuple = ()            # row numbers of the boxes, ascending, one array per query


class Index:
    """Index(low, high, log, bits=32): low and high hold one row per box; log is a list of queries that were asked before; bits is the memory for all bounds of a box together.

    Without a log every side gets the same number of bits. names: names of the dimensions, usable in queries in place of their numbers. rule: "bits by cuts", "bits by cuts, blocks along a curve" or one of the
    rivals on the same index: "equal bits", "one weight per dimension", "weights as published". The default groups the boxes by price, the order of our main comparison; for speed we recommend the one along a curve."""

    def __init__(self, low, high, log: Sequence[Mapping] = (), *, bits: float = 32, relation: str = "intersects", names: Sequence[str] = (), rule: str = "bits by cuts", rounded: bool = False):
        rows = _boxes(low, high, rounded)
        self.n, self.d = len(rows), rows.shape[1] // 2
        self.names = list(names)
        if self.names and len(self.names) != self.d:
            raise ValueError("one name per dimension, please")
        rule = ALIAS.get(rule, rule)
        if rule not in RULES:
            raise ValueError(f"unknown rule {rule!r}; choose one of: {', '.join(map(repr, RULES))}")
        if not bits > 0:
            raise ValueError("bits must be positive")
        q, L = _queries(list(log), relation, self.d, self.names), library()
        self._lock = threading.Lock()
        self._h = L.kutu_build(self.n, self.d, rows.ctypes.data, len(q[0]), *[x.ctypes.data for x in q], float(bits), RULES[rule][0].encode(), RULES[rule][1].encode())
        if not self._h:
            raise RuntimeError(L.kutu_error().decode())
        z = np.zeros(8)
        L.kutu_info(self._h, z.ctypes.data)
        self.info = {"boxes": self.n, "dimensions": self.d, "bits per box": float(z[0]), "bytes of memory per box, directory included": float(z[1]) / self.n, "pages of the exact boxes": int(z[2]),
                     "bits per exact box": float(z[3]), "seconds for the order": float(z[4]), "seconds for the build": float(z[5]), "queries used": int(z[6])}

    def search(self, queries, relation: str = "intersects", *, ids: bool = True):
        """row numbers of the boxes for one query (a dictionary), or Answers for a list of queries"""
        one = isinstance(queries, Mapping)
        q = _queries([queries] if one else list(queries), relation, self.d, self.names)
        c, L = np.zeros((len(q[0]), 3), np.int64), library()
        with self._lock:
            total = L.kutu_search(self._h, len(q[0]), *[x.ctypes.data for x in q], c.ctypes.data, int(ids))
            if total < 0:
                raise RuntimeError(L.kutu_error().decode())
            flat = np.empty(total if ids else 0, np.uint32)
            if ids:
                L.kutu_take(self._h, flat.ctypes.data)
        found = tuple(np.split(flat.astype(np.int64), np.cumsum(c[:, 0])[:-1])) if ids else ()
        return found[0] if one and ids else Answers(c[:, 0], c[:, 1], c[:, 2], found)

    def __len__(self) -> int:
        return self.n

    def __del__(self):
        h, self._h = getattr(self, "_h", None), None
        if h and _LIB is not None:
            _LIB.kutu_free(h)


def gulls() -> tuple[np.ndarray, np.ndarray]:
    """16,384 boxes in the plane (x, y): where 126 gulls may have been between two fixes about a day apart, 2009 to 2015 (M. Wikelski et al., Movebank Data Repository,
    doi 10.5441/001/1.q986rc29, CC0). Whole numbers in units of 116 m (7,600 km / 65,536); x = 0 lies 200 km east of Greenwich, y = 0 lies 300 km south of the equator."""
    b = np.fromfile(os.path.join(HERE, "data", "gulls.bin"), "<u2").reshape(-1, 4).astype(np.float32)
    return b[:, :2], b[:, 2:]


def compare(low, high, log, later, *, bits: float = 32, methods: Sequence[str] = (), relation: str = "intersects", names: Sequence[str] = (), rounded: bool = False, threads: int = 0) -> list[dict]:
    """Our comparison on your own boxes: every method learns from the log and answers the later queries. One row per method: pages of 4,096 bytes read per query, memory in
    bytes per box, and the number of wrong answers against a loop over all boxes (always 0). Every rival gets the memory that our index uses."""
    rows = _boxes(low, high, rounded)
    d, wanted = rows.shape[1] // 2, [ALIAS.get(m, m) for m in methods or METHODS]
    if set(wanted) - set(METHODS):
        raise ValueError(f"unknown methods {sorted(set(wanted) - set(METHODS))}; choose among: {', '.join(map(repr, METHODS))}")
    if not len(log) or not len(later):
        raise ValueError("a log and later queries are needed")
    exe = tool()
    with tempfile.TemporaryDirectory() as t:
        with open(f"{t}/x.box", "wb") as f:
            np.array([len(rows), d], np.int64).tofile(f)
            rows.tofile(f)
        for e, Q in (("tr", log), ("te", later)):
            pred, has, a, b = _queries(list(Q), relation, d, list(names))
            z = np.zeros(len(pred), np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))]))
            z["pred"], z["has"], z["a"], z["b"] = pred, has, a, b
            with open(f"{t}/x.{e}", "wb") as f:
                np.array([len(z), d], np.int64).tofile(f)
                z.tofile(f)

        def run(codes):
            env = {"OMP_WAIT_POLICY": "passive", **os.environ, **({"OMP_NUM_THREADS": str(threads)} if threads else {})}
            r = subprocess.run([exe, f"{t}/x.box", f"{t}/x.tr", f"{t}/x.te", ",".join(codes), "reps=0", "prof=1", "brute=1", "maxtrain=2048", f"dir={t}"], capture_output=True, text=True, env=env)
            if r.returncode:
                raise RuntimeError(r.stderr[-2000:])
            return [json.loads(x) for x in r.stdout.splitlines() if x.startswith("{")]
        S = f"{bits:g}"
        ours, tree = run([METHODS["bits by cuts"].format(S=S), "R:packed:64"])
        M = ours["mem_bytes_per_box"]
        fill = {"S": S, "M": f"{M:.3f}", "C": f"{max(.01, M - tree['dir_bytes_per_box']):.3f}", "B": f"{2 * d + M:.3f}"}
        got = dict(zip(wanted, [ours if m == "bits by cuts" else None for m in wanted]))
        for part in ([m for m in wanted if m != "bits by cuts" and METHODS[m][0] != "K"], *[[m] for m in wanted if METHODS[m][0] == "K"]):
            if part:
                got.update(zip(part, run([METHODS[m].format(**fill) for m in part])))
    out = []
    for m in wanted:
        r = got[m]
        coded = METHODS[m].endswith(":b")
        out.append({"method": m, "pages per query": min(r["packed_pages"], r["col_pages"]) if coded else r["prof_pages"], "bytes per box": round(r["mem_bytes_per_box"], 2), "wrong answers": r["wrong"]})
    return out
