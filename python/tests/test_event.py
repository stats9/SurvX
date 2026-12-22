import numpy as np
import pytest

import survx


def test_event_print_examples_of_the_r_help_page():
    assert repr(survx.Event([5, 8, 3, 6], [1, 0, 2, 1])) == "[1] 5 (1) 8+    3 (2) 6 (1)"
    assert repr(survx.Event([5, 8, 3], [1, 0, 1])) == "[1] 5  8+ 3 "
    assert repr(survx.Event([71, 68, 80], [1, 0, 1], entry=[65, 60, 70])) == "[1] (65, 71]  (60, 68]+ (70, 80] "
    assert repr(survx.Event([4, 2.5, 7])) == "[1] 4.0 2.5 7.0"          # status missing: everybody has the event


def test_event_columns_and_missing_status_and_logical():
    e = survx.Event([3.0, 1.0], [True, False])
    assert e.columns == ["time", "status"] and list(e.status) == [1, 0]
    assert survx.Event([3, 1, 2]).status.tolist() == [1, 1, 1]
    assert survx.Event([3, 1], [1, 0], entry=[0, 0]).columns == ["time", "status", "entry"]


def test_event_factor_status_first_level_is_censoring():
    pd = pytest.importorskip("pandas")
    st = pd.Categorical(["censored", "relapse", "death"], categories=["censored", "relapse", "death"])
    assert survx.Event([4, 2, 7], st).status.tolist() == [0, 1, 2]


def test_event_timefix_merges_rounding_differences():
    t = np.array([1 / 3, 1 - 2 / 3, 0.5])
    e = survx.Event(t, [1, 1, 0])
    assert e.time[0] == e.time[1]
    raw = survx.Event(t, [1, 1, 0], timefix=False)
    assert raw.time[0] != raw.time[1] and abs(raw.time[0] - raw.time[1]) < 1e-15


def test_event_timefix_entry_equal_to_time_after_rounding_is_an_error():
    with pytest.raises(survx.InvalidInputError, match="differ only by rounding error"):
        survx.Event([1.0 + 1e-12, 2.0], [1, 1], entry=[1.0, 0.5])


def test_event_indexing_and_is_na():
    e = survx.Event([5, np.nan, 3], [1, 0, 2])
    assert len(e) == 3 and e.is_na().tolist() == [False, True, False]
    sub = e[[0, 2]]
    assert isinstance(sub, survx.Event) and len(sub) == 2 and sub.status.tolist() == [1, 2]
    assert isinstance(e[1], survx.Event)
    m = e[:, "time"]
    assert m.shape == (3, 1)                                       # drop = FALSE
    assert e[[0, 2], ["status", "time"]].tolist() == [[1.0, 5.0], [2.0, 3.0]]
    with pytest.raises(KeyError, match="no column"):
        e[:, "entry"]
    with pytest.raises(survx.InvalidInputError, match="one value per row"):
        e[[True, False]]


@pytest.mark.parametrize("args,kw,exc,text", [
    (([-1, 2], [1, 1]), {}, survx.InvalidInputError, "^negative times$"),
    (([1, 2], [1, 1, 0]), {}, survx.InvalidInputError, "time and status differ in length"),
    (([1, 2], [1, -1]), {}, survx.InvalidInputError, r"status must be 0, 1, 2, \.\.\."),
    (([1, 2], [1, 0.5]), {}, survx.InvalidInputError, r"status must be 0, 1, 2, \.\.\."),
    ((["a", "b"], [1, 1]), {}, survx.InvalidTypeError, "time must be numeric"),
    (([True, False], [1, 1]), {}, survx.InvalidTypeError, "time must be numeric, not logical"),
    (([1, 2], ["a", "b"]), {}, survx.InvalidTypeError, "status must be numeric"),
    (([1, 2], [1, 1]), {"entry": [0]}, survx.InvalidInputError, "entry must be numeric and as long as time"),
    (([1, 2], [1, 1]), {"entry": [-1, 0]}, survx.InvalidInputError, "negative entry times"),
    (([1, 2], [1, 1]), {"entry": [1, 0]}, survx.InvalidInputError, "entry must be smaller than time for every subject"),
])
def test_event_errors(args, kw, exc, text):
    with pytest.raises(exc, match=text):
        survx.Event(*args, **kw)


def test_interval_examples_of_the_r_help_page_and_columns():
    iv = survx.Interval([2, 3, 4, 0], [5, 3, None, 6])
    assert repr(iv) == "[1] (2, 5] 3      4+     (0, 6]"
    assert iv.columns == ["left", "right", "status"] and iv.status.tolist() == [1, 1, 0, 1]
    assert survx.Interval([2, 1, 4], [5, 3, np.inf], cause=[1, 2, 0]).format() == ["(2, 5] (1)", "(1, 3] (2)", "4+"]
    assert survx.Interval([2, 3.5], [5, np.inf]).format() == ["(2.0, 5]", "3.5+"]
    assert survx.Interval([np.nan], [5]).left.tolist() == [0.0]


def test_interval_indexing_na_and_as_character():
    iv = survx.Interval([2, 3], [5, 6])
    assert isinstance(iv[0], survx.Interval) and len(iv[[0, 1]]) == 2 and not iv.is_na().any()
    assert iv.as_character() == iv.format()


@pytest.mark.parametrize("args,kw,text", [
    (([1], [1, 2]), {}, "left and right differ in length"),
    (([-1], [2]), {}, "^negative times$"),
    (([np.inf], [np.inf]), {}, "left must be finite"),
    (([3], [2]), {}, "right must be at least left for every subject"),
    (([0], [0]), {}, "an event at time 0"),
    (([1, 2], [3, 4]), {"cause": [1]}, "cause must be as long as left"),
    (([1, 2], [3, 4]), {"cause": [1, 0]}, r"cause must be 1, 2, \.\.\. for every subject with an event"),
    (([1, 2], [3, 4]), {"cause": [1, 1.5]}, r"cause must be 1, 2, \.\.\."),
    (([1, 2], [3, 4]), {"cause": ["a", "b"]}, "cause must be numeric"),
])
def test_interval_errors(args, kw, text):
    with pytest.raises(survx.SurvXError, match=text):
        survx.Interval(*args, **kw)
