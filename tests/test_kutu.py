"""python -m pytest tests: the index against a plain loop over all boxes, on small sets of boxes and queries that hypothesis draws and makes smaller until a failure is easy to read."""
import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from kutu import METHODS, Index, compare
from kutu.index import RULES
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


def test_all_methods_agree_with_brute_force():
    g = np.random.default_rng(11)
    low = g.random((3_000, 3), dtype=np.float32)
    high = low + g.exponential(0.02, low.shape).astype(np.float32)
    log, later = ([{0: (a, a + 0.1), 2: (b, b + 0.2)} for a, b in g.random((k, 2))] for k in (60, 30))
    rows = compare(low, high, log, later, bits=30)
    assert [r["method"] for r in rows] == list(METHODS)
    assert all(r["wrong answers"] == 0 for r in rows)


@pytest.mark.parametrize("bad", [{"bits": 0}, {"rule": "none of ours"}, {"names": ["x"]}])
def test_wrong_settings_are_refused(bad):
    low = np.zeros((3, 2), np.float32)
    with pytest.raises(ValueError):
        Index(low, low, **bad)
