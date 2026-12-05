import re
import time
from collections import Counter
from contextlib import suppress

from django.conf import settings
from django.core.cache import cache
from google.auth.transport.requests import AuthorizedSession
from google.oauth2.service_account import Credentials

from proteins.models import Protein

PROPERTY_ID = "255212585"
# REST endpoint of the GA4 Data API (the google-analytics-data SDK pulls in grpc/protobuf)
RUN_REPORT_URL = f"https://analyticsdata.googleapis.com/v1beta/properties/{PROPERTY_ID}:runReport"


def get_client() -> AuthorizedSession:
    """Get a service that communicates to a Google API."""

    keyfile_dict = {
        "type": "service_account",
        "project_id": "fp-base",
        "private_key_id": settings.GOOGLE_API_PRIVATE_KEY_ID,
        "private_key": settings.GOOGLE_API_PRIVATE_KEY,
        "client_email": settings.GOOGLE_API_CLIENT_EMAIL,
        "client_id": "",
        "auth_uri": "https://accounts.google.com/o/oauth2/auth",
        "token_uri": "https://oauth2.googleapis.com/token",
        "auth_provider_x509_cert_url": "https://www.googleapis.com/oauth2/v1/certs",
        "client_x509_cert_url": (
            "https://www.googleapis.com/robot/v1/metadata/x509/"
            + settings.GOOGLE_API_CLIENT_EMAIL.replace("@", "%40")
        ),
        "universe_domain": "googleapis.com",
    }
    scopes = ["https://www.googleapis.com/auth/analytics.readonly"]
    credentials = Credentials.from_service_account_info(keyfile_dict, scopes=scopes)
    return AuthorizedSession(credentials)


def run_report(client: AuthorizedSession, request: dict) -> list[dict]:
    """Run a GA4 report, returning its rows (`{"dimensionValues": [...], ...}` dicts)."""
    response = client.post(RUN_REPORT_URL, json=request, timeout=30)
    response.raise_for_status()
    return response.json().get("rows", [])  # "rows" is omitted when there are none


# Results are refreshed by a Celery task, never inside a web request: a slow GA API
# used to hold web workers until gunicorn killed them, and every request retried.
GA_FRESH_FOR = 60 * 60 * 24
GA_KEEP_FOR = 60 * 60 * 24 * 30  # serve stale results this long if refreshes keep failing
GA_REFRESH_LOCK_TTL = 60 * 10


def _fetch_popular() -> dict[str, list[tuple[str, str, float]]]:
    client = get_client()
    periods = {"day": 1, "week": 7, "month": 30, "year": 365}
    return {period: ga_popular_proteins(client, days) for period, days in periods.items()}


def _fetch_spectra_views() -> dict[int, int]:
    return ga_spectra_views(get_client())


# keys differ from the pre-Celery cache entries, which held bare results
GA_REPORTS = {"ga:popular_proteins": _fetch_popular, "ga:spectra_views": _fetch_spectra_views}


def refresh_ga_report(key: str) -> None:
    """Fetch a GA report into the cache (run by the `refresh_ga_report` Celery task)."""
    try:
        cache.set(key, (time.time(), GA_REPORTS[key]()), GA_KEEP_FOR)
    finally:
        cache.delete(f"{key}:refreshing")


def _cached_report(key: str, default):
    """Return the cached report (`default` if none yet), queueing a refresh if stale."""
    entry = cache.get(key)
    if (entry is None or time.time() - entry[0] > GA_FRESH_FOR) and cache.add(
        f"{key}:refreshing", 1, GA_REFRESH_LOCK_TTL
    ):
        from proteins.tasks import refresh_ga_report as task  # circular: tasks imports ga

        task.delay(key)
    return default if entry is None else entry[1]


def cached_ga_popular() -> dict[str, list[tuple[str, str, float]]]:
    return _cached_report("ga:popular_proteins", {"day": [], "week": [], "month": [], "year": []})


def ga_popular_proteins(client: AuthorizedSession, days: int = 30) -> list[tuple[str, str, float]]:
    """Return a list of proteins with their page views in the last `days` days.

    Returns a list of tuples, each containing: `(protein slug, protein name, view percentage)`
    Sorted by view count in descending order.
    """
    slug2name: dict[str, str] = {}
    uuid2slug: dict[str, str] = {}
    for item in Protein.visible.values("slug", "name", "uuid"):
        uuid2slug[item["uuid"]] = item["slug"]
        slug2name[item["slug"]] = item["name"]
    request = {
        "dateRanges": [{"startDate": f"{days}daysAgo", "endDate": "today"}],
        "dimensions": [{"name": "pagePath"}, {"name": "pageTitle"}],
        "metrics": [{"name": "screenPageViews"}],
        "dimensionFilter": {
            "filter": {
                "fieldName": "pagePath",
                "stringFilter": {
                    "matchType": "FULL_REGEXP",
                    "value": r"^/protein/[^/]+/$",
                    "caseSensitive": False,
                },
            }
        },
    }

    slug2count: dict[str, int] = {}
    for row in run_report(client, request):
        with suppress(Exception):
            page_title = row["dimensionValues"][1]["value"]
            if "not found" in page_title.lower():
                continue
            slug = row["dimensionValues"][0]["value"].replace("/protein/", "").split("/")[0]
            slug = uuid2slug.get(slug, slug)
            count = slug2count.setdefault(slug, 0)
            slug2count[slug] = count + int(row["metricValues"][0]["value"])

    total_views = sum(slug2count.values())
    with_percent = sorted(
        (
            (slug, slug2name.get(slug, slug), 100 * count / total_views)
            for slug, count in slug2count.items()
        ),
        key=lambda x: x[2],
        reverse=True,
    )

    return with_percent


def cached_ga_spectra_views() -> dict[int, int]:
    return _cached_report("ga:spectra_views", {})


def ga_spectra_views(client: AuthorizedSession, days: int = 365) -> dict[int, int]:
    """Return spectra viewer page views per spectrum ID in the last `days` days.

    Counts views of `/spectra/?s=<id>,<id>,...` URLs (typically shared links), crediting
    every spectrum ID in the URL.
    """
    request = {
        "dateRanges": [{"startDate": f"{days}daysAgo", "endDate": "today"}],
        "dimensions": [{"name": "pagePathPlusQueryString"}],
        "metrics": [{"name": "screenPageViews"}],
        "dimensionFilter": {
            "filter": {
                "fieldName": "pagePathPlusQueryString",
                "stringFilter": {"matchType": "BEGINS_WITH", "value": "/spectra/?"},
            }
        },
        "limit": 100_000,
    }
    views: Counter[int] = Counter()
    for row in run_report(client, request):
        if match := re.search(r"[?&]s=([^&]*)", row["dimensionValues"][0]["value"]):
            for spectrum_id in {int(x) for x in match.group(1).split(",") if x.isdigit()}:
                views[spectrum_id] += int(row["metricValues"][0]["value"])
    return dict(views)
