from __future__ import annotations

import time

import pytest
from django.core.cache import cache

from proteins import tasks
from proteins.extrest import ga

KEY = "ga:spectra_views"


@pytest.fixture(autouse=True)
def _clear_cache():
    cache.clear()
    yield
    cache.clear()


@pytest.fixture
def queued(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Record refresh tasks instead of running them."""
    calls: list[str] = []
    monkeypatch.setattr(tasks.refresh_ga_report, "delay", calls.append)
    return calls


def test_cold_cache_returns_default_and_queues_one_refresh(queued: list[str]) -> None:
    assert ga.cached_ga_spectra_views() == {}
    assert ga.cached_ga_popular() == {"day": [], "week": [], "month": [], "year": []}
    ga.cached_ga_spectra_views()  # a refresh is already queued
    assert queued == [KEY, "ga:popular_proteins"]


def test_fresh_cache_is_served_without_refresh(queued: list[str]) -> None:
    cache.set(KEY, (time.time(), {1: 5}))
    assert ga.cached_ga_spectra_views() == {1: 5}
    assert queued == []


def test_stale_cache_is_served_and_refreshed(queued: list[str]) -> None:
    cache.set(KEY, (time.time() - ga.GA_FRESH_FOR - 1, {1: 5}))
    assert ga.cached_ga_spectra_views() == {1: 5}
    assert queued == [KEY]


def test_refresh_stores_report_and_releases_lock(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(ga.GA_REPORTS, KEY, lambda: {2: 7})
    cache.set(f"{KEY}:refreshing", 1)
    tasks.refresh_ga_report(KEY)
    assert cache.get(KEY)[1] == {2: 7}
    assert cache.get(f"{KEY}:refreshing") is None


def test_failed_refresh_keeps_stale_data(monkeypatch: pytest.MonkeyPatch) -> None:
    def boom():
        raise TimeoutError("GA is slow")

    monkeypatch.setitem(ga.GA_REPORTS, KEY, boom)
    stale = (time.time() - ga.GA_FRESH_FOR - 1, {1: 5})
    cache.set(KEY, stale)
    cache.set(f"{KEY}:refreshing", 1)
    with pytest.raises(TimeoutError):
        tasks.refresh_ga_report(KEY)
    assert cache.get(KEY) == stale
    assert cache.get(f"{KEY}:refreshing") is None
