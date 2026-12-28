import pytest

from deeptools import parserCommon


@pytest.mark.parametrize("available, expected", [(1, 1), (2, 1), (5, 2)])
def test_half_available_processors(monkeypatch, available, expected):
    monkeypatch.setattr(parserCommon.os, "sched_getaffinity", lambda pid: set(range(available)), raising=False)
    assert parserCommon.numberOfProcessors("max/2") == expected
