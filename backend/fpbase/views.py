import hashlib
import json
import logging

from django.conf import settings
from django.contrib.admin.views.decorators import staff_member_required
from django.http import JsonResponse
from django.http.request import RawPostDataException
from django.shortcuts import render
from django.views.csrf import csrf_failure as default_csrf_failure
from django.views.generic import TemplateView
from django.views.generic.edit import FormView
from graphene.validation import depth_limit_validator
from graphene_django.views import GraphQLView
from graphql import (
    KnownFragmentNamesRule,
    NoFragmentCyclesRule,
    ValidationContext,
    ValidationRule,
    specified_rules,
    validate,
)
from rest_framework import exceptions
from rest_framework.throttling import AnonRateThrottle, UserRateThrottle
from sentry_sdk import last_event_id

from fpbase import edge_cache
from fpbase.cache_utils import get_versioned, set_versioned
from fpbase.forms import ContactForm
from proteins.models import Protein, Spectrum

logger = logging.getLogger(__name__)

# responses larger than this (characters) are not worth their space in the cache
GRAPHQL_CACHE_MAX_SIZE = 1_000_000
# how many levels of objects a query may nest: types refer back to each other
# (organism -> proteins -> organism ...), and each added level multiplies the result
GRAPHQL_MAX_DEPTH = 5
_GrapheneDepthLimit = depth_limit_validator(max_depth=GRAPHQL_MAX_DEPTH)


class DepthLimitRule(ValidationRule):
    """graphene's depth limit, applied only to documents whose fragments resolve.

    graphene measures depth as soon as the rule is created, before any other rule runs,
    and looks up each spread fragment unchecked: an unknown fragment raises KeyError and
    a fragment cycle recurses forever. Such documents are reported (as a 400) by
    KnownFragmentNamesRule and NoFragmentCyclesRule instead.
    """

    def __init__(self, context: ValidationContext):
        super().__init__(context)
        fragment_rules = (KnownFragmentNamesRule, NoFragmentCyclesRule)
        if not validate(context.schema, context.document, fragment_rules):
            _GrapheneDepthLimit(context)


class CloudflareIdentMixin:
    """Identify clients by the IP Cloudflare reports, rather than X-Forwarded-For.

    Behind Cloudflare, X-Forwarded-For is "<client>, <edge ip>", and the edge IP
    varies per request, so DRF's default ident fragments one client into many buckets.
    """

    def get_ident(self, request):
        return request.headers.get("cf-connecting-ip") or super().get_ident(request)


class AnonThrottle(CloudflareIdentMixin, AnonRateThrottle):
    """The default anonymous limit for the REST API."""


class UserThrottle(UserRateThrottle):
    """Limit for logged-in users only.

    DRF's `UserRateThrottle` also counts anonymous clients, by IP: the same thing
    the anonymous throttles do, at the cost of two more cache round trips.
    """

    def get_cache_key(self, request, view):
        if not (request.user and request.user.is_authenticated):
            return None
        return super().get_cache_key(request, view)


class ExpensiveListAnonThrottle(CloudflareIdentMixin, AnonRateThrottle):
    """Stricter anonymous limit for list endpoints that serialize the whole database.

    Deliberately has no same-origin exemption: the referer is trivially spoofed,
    and the FPbase frontend does not use these endpoints.
    """

    scope = "anon_list"


class SameOriginExemptAnonThrottle(CloudflareIdentMixin, AnonRateThrottle):
    """
    Throttle class that exempts same-origin requests from rate limiting.

    This allows the FPbase spectra viewer (https://www.fpbase.org/spectra/)
    to make unlimited GraphQL requests to its own backend, while still
    throttling external API consumers.

    Same-origin is determined by checking if the Referer header matches
    the request host.  Scripts send that header too, so only use this on
    endpoints that the FPbase frontend itself calls.
    """

    def allow_request(self, request, view):
        """Check if request should be throttled, exempting same-origin requests."""
        # Check if this is a same-origin request by comparing the referer with the host
        referer = request.headers.get("referer", "")

        # If the referer contains our host (accounting for port differences), it's a
        # same-origin request
        # Note: This checks for the host in the referer URL (e.g., "https://www.fpbase.org/...")
        # We strip the port from host comparison to handle localhost:8000 vs fpbase.org
        if referer:
            host = request.get_host()
            # Extract the main host without port for comparison
            host_without_port = host.split(":")[0]
            # Check if host (with or without port) appears in the referer
            if host in referer or host_without_port in referer:
                return True

        # For all other requests, apply normal throttling
        return super().allow_request(request, view)


class RateLimitedGraphQLView(GraphQLView):
    """
    GraphQL view with rate limiting using DRF's throttle infrastructure.

    Leverages Django REST Framework's battle-tested throttling system:
    - Uses the same rates as the REST API (DEFAULT_THROTTLE_RATES in settings)
    - Identifies anonymous clients by the IP that Cloudflare reports
    - Raises DRF's Throttled exception which includes retry-after information
    - Converts the exception to GraphQL error format with proper HTTP headers
    """

    # the spectra viewer and protein pages fetch every spectrum with its own request
    throttle_classes = [SameOriginExemptAnonThrottle, UserThrottle]
    # (naming rules here replaces the standard ones, so they are listed too)
    validation_rules = (*specified_rules, DepthLimitRule)

    def get_throttles(self):
        """Instantiate and return the list of throttles that this view uses."""
        throttles = []
        for throttle_class in self.throttle_classes:
            try:
                throttles.append(throttle_class())
            except Exception as e:
                # If a throttle class is improperly configured, skip it
                logger.error("Error instantiating throttle %s: %s", throttle_class, str(e))
        return throttles

    def check_throttles(self, request):
        """
        Check if request should be throttled.
        Raises exceptions.Throttled if the request is throttled.

        This is adapted from rest_framework.views.APIView.check_throttles()
        """
        throttle_durations = []
        for throttle in self.get_throttles():
            if not throttle.allow_request(request, self):
                throttle_durations.append(throttle.wait())

        if throttle_durations:
            # Filter out None values (can happen with config changes)
            durations = [duration for duration in throttle_durations if duration is not None]
            duration = max(durations, default=None)

            # Raise DRF's Throttled exception (includes wait time)
            raise exceptions.Throttled(wait=duration)

    def dispatch(self, request, *args, **kwargs):
        try:
            # Check rate limits using DRF's infrastructure
            self.check_throttles(request)
        except exceptions.Throttled as exc:
            # Extract wait time from DRF's exception
            retry_after = int(exc.wait) if exc.wait else 60

            # Log rate limit event with structured data
            logger.warning(
                "GraphQL rate limit exceeded",
                extra={
                    "user_id": request.user.id if request.user.is_authenticated else None,
                    "is_authenticated": request.user.is_authenticated,
                    "path": request.path,
                    "method": request.method,
                    "user_agent": request.headers.get("user-agent", "")[:200],
                    "referer": request.headers.get("referer", "")[:200],  # for analysis
                    "retry_after": retry_after,
                    "exception_detail": str(exc.detail),
                },
            )

            # Create GraphQL-formatted error response
            response = JsonResponse(
                {
                    "errors": [
                        {
                            "message": str(exc.detail),
                            "extensions": {
                                "code": "RATE_LIMIT_EXCEEDED",
                                "retryAfter": retry_after,
                            },
                        }
                    ]
                },
                status=exc.status_code,  # 429 from DRF's Throttled exception
            )

            # Add Retry-After header (DRF's exception handler would do this too)
            response["Retry-After"] = str(retry_after)

            return response

        response = super().dispatch(request, *args, **kwargs)
        if response.status_code == 400:
            self._log_bad_request(request, response)
        if request.method == "GET" and edge_cache.is_enabled():
            # a GET can be cached by the CDN, so say whether this one may be
            cacheable = response.status_code == 200 and getattr(self, "_edge_cacheable", False)
            response["Cache-Control"] = (
                edge_cache.cache_control(public=True) if cacheable else "no-store"
            )
            if cacheable:
                # graphene's `ensure_csrf_cookie` adds a Set-Cookie header, and the CDN
                # does not cache a response that sets a cookie. (The cookie is for
                # GraphiQL, whose page this is not.)
                response.cookies.pop(settings.CSRF_COOKIE_NAME, None)
        return response

    def get_response(self, request, data, show_graphiql=False):
        # Every operation is a read (the schema has no mutations) of public data, so
        # a response can be reused until the data changes.
        # (pretty-printed JSON has sorted keys, so its errors can't be told by its start)
        if show_graphiql or self.pretty or request.GET.get("pretty"):
            return super().get_response(request, data, show_graphiql)
        query, variables, operation_name, _ = self.get_graphql_params(request, data)
        params = [query, variables, operation_name]
        digest = hashlib.sha256(json.dumps(params, sort_keys=True, default=str).encode())
        key = f"graphql:{digest.hexdigest()}"
        version, cached = get_versioned(key)
        if cached is not None:
            self._edge_cacheable = True
            return cached, 200
        result, status_code = super().get_response(request, data, show_graphiql)
        # (errors are not cached; nor are the largest responses, which the CDN may keep)
        self._edge_cacheable = bool(
            status_code == 200 and result and not result.startswith('{"errors"')
        )
        if self._edge_cacheable and len(result) <= GRAPHQL_CACHE_MAX_SIZE:
            set_versioned(key, version, result)
        return result, status_code

    def _log_bad_request(self, request, response) -> None:
        # the access log lines don't say why a query was rejected: log the errors and query
        try:
            errors = [e.get("message") for e in json.loads(response.content)["errors"]]
        except (ValueError, KeyError, TypeError, AttributeError):
            errors = []
        try:
            body = json.loads(request.body) if request.method == "POST" else {}
        except (ValueError, RawPostDataException):  # not JSON: may be a form
            body = request.POST
        body = body if isinstance(body, dict) else {}
        query = request.GET.get("query") or body.get("query") or ""
        logger.warning(
            "GraphQL bad request",
            extra={
                "errors": errors[:5],
                "operation_name": request.GET.get("operationName") or body.get("operationName"),
                "query": str(query)[:500],
            },
        )


class HomeView(TemplateView):
    template_name = "pages/home.html"

    def get_context_data(self):
        data = super().get_context_data()
        data["stats"] = {
            "proteins": Protein.objects.count(),
            "protspectra": Spectrum.objects.exclude(owner_fluor=None).count(),
        }
        return data


class ContactView(FormView):
    template_name = "pages/contact.html"
    form_class = ContactForm
    success_url = "/thanks/"

    def form_valid(self, form):
        # This method is called when valid form data has been POSTed.
        # It should return an HttpResponse.
        form.send_email()
        return super().form_valid(form)


@staff_member_required
def test500(request):
    # Return an "Internal Server Error" 500 response code.
    raise Exception("Make response code 500!")


def server_error(request, *args, **argv):
    return render(
        request,
        "500.html",
        {
            "sentry_event_id": last_event_id(),
            "sentry_dsn": getattr(settings, "SENTRY_DSN", ""),
        },
        status=500,
    )


def csrf_failure(request, reason=""):
    """Log CSRF failures with their reason before delegating to Django's default.

    Django's default view only renders an opaque 403 page; we want the specific
    reason (REASON_NO_REFERER, REASON_BAD_REFERER, REASON_BAD_TOKEN,
    REASON_BAD_ORIGIN, etc.) surfaced to Sentry so we can diagnose 403s without
    having to reproduce them.
    """
    logger.warning(
        "CSRF failure",
        extra={
            "path": request.path,
            "method": request.method,
            "reason": reason,
            "referer": request.headers.get("referer"),
            "origin": request.headers.get("origin"),
            "user_agent": request.headers.get("user-agent"),
        },
    )
    return default_csrf_failure(request, reason=reason)
