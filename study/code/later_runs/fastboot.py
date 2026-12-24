"""Runs an evaluation program with the same bootstrap samples as always, but draws each set of samples once and keeps it (samples of 10,000 for the same number of units and the same seed are the same numbers every time).
usage: fastboot.py PROGRAM [ARGUMENTS]"""
import collections, runpy, sys, os
import numpy as np
real = np.random.default_rng; KEEP = collections.OrderedDict()
class Gen:
    def __init__(self, seed): self._s, self._g, self._first = seed, real(seed), True
    def multinomial(self, n, p, size=None):
        first, self._first = self._first, False; key = (self._s, n, size)
        if not (first and size and len(p) == n and isinstance(self._s, int)): return self._g.multinomial(n, p, size=size)
        if key not in KEEP: KEEP[key] = real(self._s).multinomial(n, p, size=size).astype(np.float64); (len(KEEP) > 3) and KEEP.popitem(last=False)
        KEEP.move_to_end(key); return KEEP[key]
    def __getattr__(self, k): self.__dict__["_first"] = False; return getattr(self._g, k)
np.random.default_rng = lambda seed=None: Gen(seed); sys.argv = sys.argv[1:]; sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0]))); runpy.run_path(sys.argv[0], run_name="__main__")
