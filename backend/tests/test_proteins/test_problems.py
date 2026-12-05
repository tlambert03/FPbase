from __future__ import annotations

import pytest
from django.core.cache import cache
from django.urls import reverse

from proteins.factories import ProteinFactory
from proteins.views import protein as protein_views

pytestmark = pytest.mark.django_db


@pytest.fixture(autouse=True)
def _clear_cache():
    cache.clear()
    yield
    cache.clear()


def test_inconsistencies_computed_once_per_data_version(
    client, monkeypatch: pytest.MonkeyPatch, django_capture_on_commit_callbacks
) -> None:
    calls: list[int] = []
    check_lineages = protein_views.check_lineages
    monkeypatch.setattr(protein_views, "get_cached_gbseqs", lambda ids: {})
    monkeypatch.setattr(
        protein_views, "check_lineages", lambda: calls.append(1) or check_lineages()
    )
    url = reverse("proteins:problems-inconsistencies")

    assert client.get(url).status_code == 200
    assert client.get(url).status_code == 200
    assert len(calls) == 1

    with django_capture_on_commit_callbacks(execute=True):
        ProteinFactory()  # any data change starts a new data version
    assert client.get(url).status_code == 200
    assert len(calls) == 2


def test_gaps_page_shows_new_data(client, django_capture_on_commit_callbacks) -> None:
    url = reverse("proteins:problems-gaps")
    client.get(url)
    with django_capture_on_commit_callbacks(execute=True):
        ProteinFactory(name="SeqlessFP", seq=None)
    assert "SeqlessFP" in client.get(url).content.decode()
