"""python -m pytest tests: the index against a plain loop over all boxes, on small sets of boxes and queries that hypothesis draws and makes smaller until a failure is easy to read."""
import os
import subprocess
import sys

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from kutu import METHODS, Index, compare
from kutu.index import RULES, gulls
from kutu.selftest import truth as brute_force

RELATIONS = ("intersects", "inside", "contains", "equals")


@st.composite
def boxes_and_queries(draw, least=1, most=60):
    """boxes with whole corners, so that touching, equal and empty sides are common; queries limit some dimensions, some ends stay open"""
    d, n = draw(st.integers(1, 4)), draw(st.integers(least, most))
    low = draw(arrays(np.float32, (n, d), elements=st.integers(0, 12).map(float)))
    high = low + draw(arrays(np.float32, (n, d), elements=st.integers(0, 5).map(float)))
    end = st.one_of(st.none(), st.integers(-1, 18).map(float))
    query = st.dictionaries(st.integers(0, d - 1), st.tuples(end, end).map(lambda q: q if None in q else tuple(sorted(q))), max_size=d)
    return low, high, draw(st.lists(query, max_size=8)), draw(st.lists(query, min_size=1, max_size=6))


@settings(max_examples=80, deadline=None)
@given(boxes_and_queries(), st.sampled_from(RELATIONS), st.sampled_from(sorted(RULES)), st.sampled_from((6, 16, 40)))
def test_every_answer_equals_brute_force(case, relation, rule, bits):
    low, high, log, later = case
    answers = Index(low, high, log, bits=bits, relation=relation, rule=rule).search(later, relation)
    for query, found, count in zip(later, answers.ids, answers.counts):
        expected = brute_force(low, high, query, relation)
        assert np.array_equal(found, expected)
        assert count == len(expected)


@settings(max_examples=30, deadline=None)
@given(boxes_and_queries(), st.sampled_from(RELATIONS))
def test_an_index_for_one_relation_answers_the_others(case, relation):
    low, high, log, later = case
    index = Index(low, high, log, bits=16)                               # built for boxes that meet the query
    for query in later:
        assert np.array_equal(index.search(query, relation), brute_force(low, high, query, relation))


@settings(max_examples=60, deadline=None)
@given(st.data(), st.sampled_from(RELATIONS))
def test_ends_between_two_floats_equal_brute_force(data, relation):
    """the bounds are floats of 32 bits, the ends of a query may lie just beside them; an answer must not depend on how an end is rounded"""
    tenths = arrays(np.float32, (20, 2), elements=st.integers(0, 9).map(lambda k: float(np.float32(k / 10))))
    low = data.draw(tenths)
    high = np.maximum(low, data.draw(tenths))
    beside = st.tuples(st.sampled_from(sorted({*low.ravel().tolist(), *high.ravel().tolist()})), st.sampled_from([-1e-9, 0.0, 1e-9] if relation != "equals" else [0.0])).map(sum)
    index = Index(low, high, [{0: (0.2, 0.5)}, {1: (0.3, None)}], bits=12)
    for _ in range(4):
        query = {j: tuple(sorted((data.draw(beside), data.draw(beside)))) for j in data.draw(st.sets(st.integers(0, 1), min_size=1))}
        assert np.array_equal(index.search(query, relation), brute_force(low, high, query, relation)), query


READ = {"bits by cuts": 0.600, "bits by cuts, blocks along a curve": 0.833, "equal bits": 5.233, "weights as published": 2.267, "one weight per dimension": 2.667, "packed R-tree": 2.800, "block index": 2.933,
        "query-driven blocks": 7.467, "CR-tree": 4.633, "zone maps": 6.167, "one byte per side": 5.667}


def test_all_methods_agree_with_brute_force():
    """and each reads the stored number of pages per query with the memory of our index"""
    g = np.random.default_rng(11)
    low = g.random((3_000, 3), dtype=np.float32)
    high = low + g.exponential(0.02, low.shape).astype(np.float32)
    log, later = ([{0: (a, a + 0.1), 2: (b, b + 0.2)} for a, b in g.random((k, 2))] for k in (60, 30))
    rows = compare(low, high, log, later, bits=30)
    assert [r["method"] for r in rows] == list(METHODS)
    assert all(r["wrong answers"] == 0 for r in rows)
    assert {r["method"]: r["pages per query"] for r in rows} == pytest.approx(READ, rel=0.02, abs=0.04)
    assert all(r["bytes per box"] < 5.3 for r in rows if r["method"] != "one byte per side")
    for a, b in (([], later), (log, [])):
        with pytest.raises(ValueError):
            compare(low, high, a, b)


@pytest.mark.parametrize("rule,open_boxes,pages", [("bits by cuts", 28, 10), ("bits by cuts, blocks along a curve", 60, 19), ("equal bits", 3990, 112), ("one weight per dimension", 3464, 100), ("weights as published", 4471, 106)])
def test_the_public_example_gives_the_stored_numbers(rule, open_boxes, pages):
    """16,384 boxes of gulls, 200 questions in the log and 60 later ones, 12 bits for the four sides of a box"""
    low, high = gulls()
    g = np.random.default_rng(5)
    questions = [{0: (float(x), float(x) + 900), 1: (float(y), float(y) + 1500)} for x, y in zip(g.integers(20000, 40000, 260), g.integers(20000, 60000, 260))]
    index = Index(low, high, questions[:200], bits=12, rule=rule)
    assert (len(index), index.info["pages of the exact boxes"], index.info["queries used"]) == (16384, 26, 200)
    assert (index.info["bits per box"], index.info["bytes of memory per box, directory included"], index.info["bits per exact box"]) == pytest.approx((12, 1.77, 52), abs=0.02)
    a = index.search(questions[200:])
    assert (int(a.counts.sum()), len(np.concatenate(a.ids))) == (833, 833)
    assert (int(a.undecided.sum()), int(a.pages.sum())) == pytest.approx((open_boxes, pages), rel=0.02, abs=2)


THREADS = """import numpy as np
from kutu import Index
from kutu.index import gulls
low, high = gulls()
for seed in (1, 2, 3):
    g = np.random.default_rng(seed)
    ask = [{0: (float(x), float(x) + 900), 1: (float(y), float(y) + 1500)} for x, y in zip(g.integers(20000, 40000, 120), g.integers(20000, 60000, 120))]
    for rule in ("bits by cuts", "bits by cuts, blocks along a curve"):
        a = Index(low, high, ask[:60], bits=12, rule=rule).search(ask[60:])
        print(seed, rule, a.undecided.tolist(), a.pages.tolist())
"""


def test_the_index_is_the_same_with_any_number_of_threads():
    """the cost of a trial and the mean density of the logged limits are sums over all threads. Added as fractions in the order in which the threads finish, the last digit would now and then decide between two settings that are level"""
    said = [subprocess.run([sys.executable, "-B", "-c", THREADS], env=dict(os.environ, OMP_NUM_THREADS=str(t)), capture_output=True, text=True, check=True).stdout for t in (1, 2, 3, 8)]
    assert said[0].count("\n") == 6 and len(set(said)) == 1


def test_a_fraction_among_whole_numbers_costs_reads():
    """days are whole numbers. One fraction among them, here the mark of a missing day, and the index treats all of them as measurements: the same answers, more boxes looked at"""
    g = np.random.default_rng(3)
    day, x, missing = g.integers(0, 3000, 20000), g.random(20000, dtype=np.float32), g.random(20000) < 0.1
    questions = [{0: (int(d), int(d) + 30), 1: (float(a), float(a) + 0.1)} for d, a in zip(g.integers(0, 2900, 120), g.random(120))]
    said = []
    for mark in (-0.5, -1):
        points = np.column_stack([np.where(missing, mark, day), x]).astype(np.float32)
        said.append(Index(points, points, questions[:60], bits=16).search(questions[60:]))
    assert said[0].counts.tolist() == said[1].counts.tolist() and said[0].counts.sum() > 500
    assert said[1].undecided.sum() < 0.1 * said[0].undecided.sum()


@pytest.mark.parametrize("bad", [{"bits": 0}, {"rule": "none of ours"}, {"names": ["x"]}])
def test_wrong_settings_are_refused(bad):
    low = np.zeros((3, 2), np.float32)
    with pytest.raises(ValueError):
        Index(low, low, **bad)


def test_boxes_and_queries_that_cannot_be_answered_are_refused():
    low = np.zeros((3, 2), np.float32)
    for a, b in ((low, low - 1), (low, low + np.inf), (low, low.astype(float) + 0.1000000001), (low[:0], low[:0]), (low, low[:, :1])):
        with pytest.raises(ValueError):
            Index(a, b)
    index = Index(low, low)
    for query in ({5: (0, 1)}, {0: (2, 1)}, {0: (0, float("nan"))}, {0: (0, 1, 2)}, {0: 1}, [(0, 1)], "x"):
        with pytest.raises((TypeError, ValueError)):
            index.search([query])
    with pytest.raises(ValueError):
        index.search({0: (0.1, None)}, "equals")                          # no float of 32 bits is equal to 0.1
