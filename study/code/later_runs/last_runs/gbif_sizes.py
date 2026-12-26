"""Memory sizes of the GBIF records in bits per box, read from the results, so that no evaluation program holds them as numbers: they follow from the packed size, which changes with the marks for a missing value (PLAN_M.md). 2026-12-26
first()         first sample, from the merged result of BOX-S1a (later BOX-M1): eighth, quarter, half, threequarters
second(FOLDER)  second sample, from the rows of our index by price in FOLDER/out/result.json: [eighth, quarter, half]"""
import json
import os
MERGED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "results", "S1a", "result.json")
def first(path=MERGED): b = json.load(open(path))["budgets"]["gbif8"]; return dict(eighth=max(8, round(b["L"] / 8)), quarter=b["L/4"], half=b["L/2"], threequarters=round(.75 * b["L"]))
def second(folder): s = sorted({int(r["method"].split(":")[2]) for r in json.load(open(folder + "/result.json"))["sets"]["gbifA"] if r["method"].startswith("P:auto:")}); assert len(s) == 3, s; return s
