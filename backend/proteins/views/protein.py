import contextlib
import io
import json
import logging
import operator
from functools import reduce
from typing import TYPE_CHECKING, cast

import django.forms
import django.forms.formsets
import httpx
import reversion
from django.apps import apps
from django.conf import settings
from django.contrib import messages
from django.contrib.admin.views.decorators import staff_member_required
from django.contrib.auth.decorators import login_required
from django.core.exceptions import ValidationError
from django.core.mail import mail_admins, mail_managers
from django.db import connections, transaction
from django.db.models import Case, Count, F, Prefetch, Q, When
from django.forms.models import BaseInlineFormSet, modelformset_factory
from django.http import (
    Http404,
    HttpResponse,
    HttpResponseBadRequest,
    HttpResponseNotAllowed,
    HttpResponsePermanentRedirect,
    HttpResponseRedirect,
    JsonResponse,
)
from django.shortcuts import get_object_or_404, redirect, render
from django.utils.html import escape, format_html, strip_tags
from django.utils.safestring import mark_safe
from django.views.decorators.cache import cache_page
from django.views.decorators.http import require_POST
from django.views.decorators.vary import vary_on_cookie
from django.views.generic import CreateView, DetailView, ListView, UpdateView, base
from reversion.models import Revision, Version

from fpbase.cache_utils import get_versioned, set_versioned
from fpbase.util import is_ajax, protein_page_key_prefix, uncache_protein_page
from proteins.extrest.entrez import get_cached_gbseqs
from proteins.extrest.ga import cached_ga_popular
from proteins.forms import (
    BleachComparisonForm,
    BleachMeasurementForm,
    LineageFormSet,
    ProteinForm,
    StateFormSet,
    StateTransitionFormSet,
    bleach_items_formset,
)
from proteins.models import (
    BleachMeasurement,
    Excerpt,
    FluorState,
    Organism,
    Protein,
    Spectrum,
    State,
    StateTransition,
    find_proteins,
)
from proteins.util.helpers import link_excerpts, most_favorited
from proteins.util.maintain import check_lineages, suggested_switch_type
from proteins.util.spectra import spectra2csv
from proteins.validators import validate_doi
from references.models import Reference, ordered_authors  # breaks application modularity

if TYPE_CHECKING:
    from proteins.forms.forms import BaseStateFormSet

logger = logging.getLogger(__name__)


def check_switch_type(object, request):
    suggested = suggested_switch_type(object)
    if suggested and object.switch_type != suggested:
        disp = dict(Protein.SwitchingChoices.choices).get(suggested).lower()
        actual = object.get_switch_type_display().lower()
        msg = (
            "<i class='fa fa-exclamation-circle me-2'></i><strong>Warning:</strong> "
            "Based on the number of states and transitions currently assigned "
            f"to this protein, it appears to be a {disp} protein; "
            f"however, it has been assigned a switching type of {actual}. "
            "Please confirm that the switch type, states, and transitions are correct."
        )
        messages.add_message(request, messages.WARNING, msg)


def form_changes(form, pre=""):
    if not form.has_changed():
        return []
    changes = []
    for field_name in form.changed_data:
        old = form.initial.get(field_name)
        new = form.cleaned_data.get(field_name)
        chg = f"{pre}{form.fields.get(field_name).label}: {old} -> {new}"
        changes.append(chg)
    return changes


def formset_changes(formset):
    if not formset.has_changed():
        return []

    model = formset.model.__name__
    changes = [f"Deleted {model} {obj}" for obj in formset.deleted_objects]
    changes.extend(f"Created {model} {obj}" for obj in formset.new_objects)
    for obj, _fields in formset.changed_objects:
        form = next(_form for _form in formset.forms if _form.instance == obj)
        frm_chg = form_changes(form)
        changes.append(f"Changed {model} {obj}: ({'; '.join(frm_chg)})")
    return changes


def get_form_changes(*forms):
    """accepts a list of forms or formsets and returns a list of all the fields
    that were added, deleted, or changed"""

    changes = []
    for form in forms:
        if isinstance(form, django.forms.BaseForm):
            changes.extend(form_changes(form))
        elif isinstance(form, django.forms.formsets.BaseFormSet):
            changes.extend(formset_changes(form))
    return changes


class _RollBackRevisionView(Exception):
    def __init__(self, response):
        self.response = response


# version_view writes the old version to the db (then rolls back), and two at once
# can deadlock, so they take turns.  one key for all: revisions can share rows.
VERSION_VIEW_LOCK_KEY = 5_118_001


def _get_protein_or_404(request, slug: str, queryset=Protein.objects) -> Protein:
    """The protein with this slug, unless it is hidden from the requesting user."""
    protein = get_object_or_404(queryset, slug=slug)
    if not protein.is_visible_to(request.user):
        raise Http404("No protein found matching this query")
    return protein


class ProteinDetailView(DetailView):
    """renders html for single protein page"""

    queryset = (
        Protein.objects.annotate(has_spectra=Count("states__spectra"))
        .prefetch_related(
            "states__spectra",  # Prefetch spectra to avoid N+1 queries
            "states",
            "excerpts__reference",
            "oser_measurements__reference",
            Prefetch(
                "transitions",
                queryset=StateTransition.objects.select_related("from_state", "to_state"),
            ),
            Prefetch(
                "states__bleach_measurements",
                queryset=BleachMeasurement.objects.select_related("reference"),
            ),
        )
        .select_related(
            "primary_reference",
            "parent_organism",
            "lineage__parent__protein",
            "lineage__root_node__protein",
        )
    )

    def dispatch(self, request, *args, **kwargs):
        # Only enable caching in production (when DEBUG=False)
        if settings.DEBUG:
            return super().dispatch(request, *args, **kwargs)
        # the key prefix is per-protein, so that uncache_protein_page can drop all of them
        key_prefix = protein_page_key_prefix(kwargs["slug"])
        # vary_on_cookie goes inside cache_page, so that Vary is set before the page is stored
        view = vary_on_cookie(super().dispatch)
        return cache_page(60 * 30, key_prefix=key_prefix)(view)(request, *args, **kwargs)

    def version_view(self, request, version, *args, **kwargs):
        try:
            with transaction.atomic(using=version.db):
                with connections[version.db].cursor() as cursor:
                    cursor.execute("SELECT pg_advisory_xact_lock(%s)", [VERSION_VIEW_LOCK_KEY])
                # Revert the revision.
                version.revision.revert(delete=True)
                # Run the normal changeform view.
                self.object = self.get_object()
                context = self.get_context_data(object=self.object)
                context["version"] = version
                response = self.render_to_response(context)
                response.render()  # eager rendering of response is necessary before db rollback
                raise _RollBackRevisionView(response)
        except _RollBackRevisionView as ex:
            return ex.response

    def get_object(self, queryset=None):
        if queryset is None:
            queryset = self.get_queryset()
        try:
            obj = queryset.get(slug=self.kwargs.get("slug"))
        except Protein.DoesNotExist:
            try:
                obj = queryset.get(uuid=self.kwargs.get("slug", "").upper())
            except Protein.DoesNotExist as e:
                raise Http404("No protein found matching this query") from e
        if not obj.is_visible_to(self.request.user):
            raise Http404("No protein found matching this query")
        return obj

    def get(self, request, *args, **kwargs):
        if "rev" in kwargs:
            try:
                rev = int(kwargs["rev"])  # has to be int or indexing will fail
            except Exception:
                rev = 0
            if rev > 0:
                versions = Version.objects.get_for_object(self.get_object())
                version = versions[min(versions.count() - 1, rev)]
                return self.version_view(request, version, *args, **kwargs)
        elif "ver" in kwargs:
            version = get_object_or_404(Version, id=kwargs["ver"])
            if int(version.object_id) == self.get_object().id:
                return self.version_view(request, version, *args, **kwargs)
            # TODO:  ELSE WHAT??
        try:
            return super().get(request, *args, **kwargs)
        except Http404:
            # e.g. /protein/mCherry/, /protein/2IB5/, /protein/azami-green/
            matches = find_proteins(self.kwargs[self.slug_url_kwarg], Protein.visible.all())
            if len(matches) == 1:
                return HttpResponsePermanentRedirect(matches[0].get_absolute_url())
            raise

    def get_context_data(self, **kwargs):
        data = super().get_context_data(**kwargs)
        if self.object.status != "approved":
            data["last_approved"] = self.object.last_approved_version()

        similar = Protein.visible.filter(name__iexact=f"m{self.object.name}")
        similar = similar | Protein.visible.filter(name__iexact=f"monomeric{self.object.name}")
        similar = similar | Protein.visible.filter(name__iexact=self.object.name.lstrip("m"))
        similar = similar | Protein.visible.filter(
            name__iexact=self.object.name.lower().lstrip("td")
        )
        similar = similar | Protein.visible.filter(name__iexact=f"td{self.object.name}")
        data["similar"] = similar.exclude(id=self.object.id)
        spectra = [sp for state in self.object.states.all() for sp in state.spectra.all()]

        data["spectra_ids"] = ",".join([str(sp.id) for sp in spectra])
        data["hidden_spectra"] = ",".join([str(sp.id) for sp in spectra if sp.subtype in ("2p")])

        # Reuse these results for the template's presence checks and table rendering.
        data["additional_references"] = list(
            self.object.additional_references.prefetch_related(ordered_authors())
        )
        data["has_bleach_measurements"] = any(
            state.bleach_measurements.all() for state in self.object.states.all()
        )

        # put links in excerpts
        data["excerpts"] = link_excerpts(
            self.object.excerpts.all(), self.object.name, self.object.aliases
        )

        # Serialize PDB IDs as JSON for JavaScript
        if self.object.pdb:
            data["pdb_ids_json"] = json.dumps(self.object.pdb)

        return data


class ProteinCreateUpdateMixin:
    def get_form_type(self):
        return self.request.resolver_match.url_name

    def form_valid(self, form: ProteinForm):
        # This method is called when valid form data has been POSTed.
        context: dict = self.get_context_data()
        states = cast("BaseStateFormSet", context["states"])
        lineage = cast("BaseInlineFormSet", context["lineage"])

        if not (states.is_valid() and lineage.is_valid()):
            context |= {"states": states, "lineage": lineage}
            return self.render_to_response(context)

        # check if another protein already has the sequence that would be
        if not form.cleaned_data.get("seq"):
            for lform in lineage.forms:
                mut = lform.cleaned_data.get("mutation")
                par = lform.cleaned_data.get("parent")
                if par and mut and par.protein.seq:
                    seq = par.protein.seq.mutate(mut)
                    with contextlib.suppress(Protein.DoesNotExist):
                        prot = Protein.objects.get(seq__iexact=str(seq))
                        msg = format_html(
                            '<a href="{}" style="text-decoration: underline;">{}</a> already has'
                            " the sequence that would be generated by this parent &amp; mutation",
                            prot.get_absolute_url(),
                            prot.name,
                        )
                        lform.add_error(None, msg)
                        context |= {"states": states, "lineage": lineage}
                        return self.render_to_response(context)

        with transaction.atomic(), reversion.create_revision():
            self.object = form.save()
            self.object.primary_reference = (
                Reference.objects.get_or_create(doi=doi.lower())[0]
                if (doi := form.cleaned_data.get("reference_doi"))
                else None
            )

            states.instance = self.object
            saved_states = states.save(commit=False)
            for s in saved_states:
                if not s.created_by:
                    s.created_by = self.request.user
                s.updated_by = self.request.user
                s.save()
            for s in states.deleted_objects:
                if self.object.default_state == s:
                    self.object.default_state = None
                s.delete()

            lineage.instance = self.object
            for lin in lineage.save(commit=False):
                # if the form has been cleared and there are no children,
                # let's clean up a little
                if not (lin.mutation and lin.parent) and not lin.children.exists():
                    lin.delete()
                else:
                    if not lin.created_by:
                        lin.created_by = self.request.user
                    lin.updated_by = self.request.user
                    lin.reference = self.object.primary_reference
                    lin.save()
            for lin in lineage.deleted_objects:
                lin.delete()

            if hasattr(self.object, "lineage"):
                parent = self.object.lineage.parent
                if not self.object.seq and parent and parent.protein.seq:
                    seq = parent.protein.seq.mutate(self.object.lineage.mutation)
                    self.object.seq = str(seq)
                if not self.object.parent_organism:
                    self.object.parent_organism = (
                        self.object.lineage.root_node.protein.parent_organism
                    )

            comment = f"{self.object} {self.get_form_type()} form."
            chg_string = "\n".join(get_form_changes(form, states, lineage))

            if not self.request.user.is_staff:
                self.object.status = "pending"
                msg = (
                    f"User: {self.request.user.username}\n"
                    f"Protein: {self.object}\n\n{chg_string}\n\n"
                    f"{self.request.build_absolute_uri(self.object.get_absolute_url())}"
                )
                mail_managers(comment, msg, fail_silently=True)
            # else:
            #     self.object.status = 'approved'

            self.object.save()
            reversion.set_user(self.request.user)
            reversion.set_comment(chg_string)
            try:
                uncache_protein_page(self.object.slug, self.request)
            except Exception as e:
                logger.error("failed to uncache protein: %s", e)

            check_switch_type(self.object, self.request)

        return HttpResponseRedirect(self.get_success_url())


# https://medium.com/@adandan01/django-inline-formsets-example-mybook-420cc4b6225d
class ProteinCreateView(ProteinCreateUpdateMixin, CreateView):
    """renders html for protein submission page"""

    model = Protein
    form_class = ProteinForm

    def get_form(self, *args, **kwargs):
        form = super().get_form(*args, **kwargs)
        # make reference doi required when creating a protein
        form.fields["reference_doi"].required = True
        return form

    def get_context_data(self, **kwargs):
        data = super().get_context_data(**kwargs)
        if self.request.POST:
            data["states"] = StateFormSet(self.request.POST)
            data["lineage"] = LineageFormSet(self.request.POST)
        else:
            data["states"] = StateFormSet()
            data["lineage"] = LineageFormSet()
        return data

    def form_valid(self, form):
        form.instance.created_by = self.request.user
        return super().form_valid(form)


class ProteinUpdateView(ProteinCreateUpdateMixin, UpdateView):
    """renders html for protein submission page"""

    model = Protein
    form_class = ProteinForm

    def get_form(self, form_class=None):
        """Return an instance of the form to be used in this view."""
        if form_class is None:
            form_class = self.get_form_class()
        form_kwargs = self.get_form_kwargs()
        if self.object.primary_reference:
            doi = self.object.primary_reference.doi
            if doi:
                form_kwargs["initial"]["reference_doi"] = doi
        return form_class(**form_kwargs)

    def get_object(self, queryset=None):
        if queryset is None:
            queryset = self.get_queryset()
        try:
            obj = queryset.get(slug=self.kwargs.get("slug"))
        except Protein.DoesNotExist:
            try:
                obj = queryset.get(uuid=self.kwargs.get("slug", "").upper())
            except Protein.DoesNotExist as e:
                raise Http404("No protein found matching this query") from e
        if not obj.is_visible_to(self.request.user):
            raise Http404("No protein found matching this query")
        return obj

    def get_context_data(self, **kwargs):
        data = super().get_context_data(**kwargs)
        if self.request.POST:
            data["states"] = StateFormSet(self.request.POST, instance=self.object)
            data["states"].full_clean()  # why is this here?

            data["lineage"] = LineageFormSet(self.request.POST, instance=self.object)
        else:
            data["states"] = StateFormSet(instance=self.object)
            data["lineage"] = LineageFormSet(instance=self.object)
        return data

    def form_valid(self, form):
        form.instance.updated_by = self.request.user
        return super().form_valid(form)


class ActivityView(ListView):
    template_name = "proteins/activity.html"
    stateprefetch = Prefetch(
        "states",
        queryset=State.objects.prefetch_related("spectra").order_by("-is_dark", "em_max"),
    )
    queryset = Protein.visible.prefetch_related(stateprefetch, "primary_reference").order_by(
        "-created"
    )[:18]

    def get_context_data(self, **kwargs):
        data = super().get_context_data(**kwargs)
        stateprefetch = Prefetch(
            "states",
            queryset=State.objects.prefetch_related("spectra").order_by("-is_dark", "em_max"),
        )
        data["proteins_by_date"] = (
            Protein.visible.annotate(nstates=Count("states"))
            .prefetch_related(stateprefetch, "primary_reference")
            .order_by(F("primary_reference__date").desc(nulls_last=True))[:15]
        )
        try:
            popular = cached_ga_popular()
            if any(popular.values()):
                data["most_viewed"] = {k: v[:12] for k, v in popular.items()}
        except Exception as e:
            logger.error(e)
        data["most_favorited"] = most_favorited(max_results=18)
        return data


@cache_page(60 * 120)
def spectra_image(request, slug, **kwargs):
    protein = _get_protein_or_404(request, slug, Protein.objects.select_related("default_state"))
    try:
        d = {}
        for k, v in request.GET.dict().items():
            if k == "xlim":
                tmp = [int(x) for x in v.split(",")][:2]
                if len(tmp) == 1:
                    tmp.append(750)
                d[k] = tmp
            elif v.lower() in ("false", "no"):
                d[k] = False
            elif v.lower() in ("true", "yes"):
                d[k] = True
            else:
                d[k] = int(v) if v.isdigit() else v
    except Exception:
        return HttpResponseBadRequest("failed to parse url parameters as JSON")
    try:
        fmt = kwargs.get("extension", "png")
        byt = protein.spectra_img(fmt, output=io.BytesIO(), **d)
    except Exception as e:
        logger.error(e)
        return HttpResponseBadRequest(f"failed to parse url parameters as JSON: {e}")
    if byt:
        byt.seek(0)
        if fmt == "svg":
            fmt += "+xml"
        return HttpResponse(byt, content_type=f"image/{fmt}")
    raise Http404()


def protein_table(request):
    """Renders html for protein table page.

    The table is now a React app that fetches data from the API endpoint.
    """
    return render(request, "table.html")


class ComparisonView(base.TemplateView):
    template_name = "compare.html"

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        if "proteins" in self.kwargs:
            # the page was requested with slugs in the URL, maintain that order
            ids = kwargs.get("proteins", "").split(",")
            p = Case(*[When(slug=slug, then=pos) for pos, slug in enumerate(ids)])
            prots = (
                Protein.objects.visible()
                .filter(slug__in=ids)
                .prefetch_related("states__spectra")
                .order_by(p)
            )
        else:
            # try to use chronological order
            ids = self.request.session.get("comparison", [])
            prots = (
                Protein.objects.visible()
                .filter(slug__in=ids)
                .prefetch_related("states__spectra")
                .order_by("primary_reference__year")
            )
        prots_with_seqs = prots.exclude(seq__isnull=True)
        if prots_with_seqs.count() > 2:
            a, _ = prots_with_seqs.to_tree("html")
            alignment = "\n".join(a.splitlines()[3:]).replace("FFEEE0", "FFFFFF")
            for p in prots:
                alignment = alignment.replace(f"{p.uuid:16}", escape(f"{p.name[:16]:16}"))
            context["alignment"] = mark_safe(alignment)  # (muscle's html output)
        elif prots_with_seqs.count() == 2:
            seq_a = prots_with_seqs[0]
            seq_b = prots_with_seqs[1]
            if seq_a.seq and seq_b.seq:
                algn = seq_a.seq.align_to(seq_b.seq)
                out = []
                for i, row in enumerate(str(algn).splitlines()):
                    head = ""
                    if i % 4 == 0:
                        head = prots[0].name
                    elif i % 2 == 0:
                        head = prots[1].name
                    out.append(
                        "{:<18.16}{}".format(head if len(head) < 17 else head[:13] + "...", row)
                    )
                out.append("\n")
                context["alignment"] = "\n".join(out)
                context["mutations"] = str(seq_a.seq.mutations_to(seq_b.seq))
        else:
            context["alignment"] = None
        prots = list(prots)
        context["proteins"] = prots
        refs = Reference.objects.filter(primary_proteins__in=prots)
        refs = refs | Reference.objects.filter(proteins__in=prots)
        refs = refs.distinct("id").order_by("id")
        context["references"] = sorted(refs, key=lambda x: x.year)
        spectra = []
        for prot in prots:
            for state in prot.states.all():
                spectra.extend(state.spectra.all())
        context["spectra_ids"] = ",".join([str(sp.id) for sp in spectra])
        context["hidden_spectra"] = ",".join(
            [str(sp.id) for sp in spectra if sp.subtype in ("2p")]
        )

        return context


def _render_cached_problems(request, template: str, build_context) -> HttpResponse:
    """Render `template`, with its context computed once per data version."""
    version, context = get_versioned(f"problems:{template}")
    if context is None:
        context = build_context()
        set_versioned(f"problems:{template}", version, context)
    return render(request, template, {**context, "request": request})


def problems_gaps(request):
    return _render_cached_problems(request, "problems_gaps.html", _problems_gaps_context)


def _problems_gaps_context() -> dict:
    return {
        "noseqs": list(Protein.visible.filter(seq__isnull=True).values("name", "slug")),
        "nostates": list(Protein.visible.filter(states=None).values("name", "slug")),
        "noparent": list(Protein.visible.filter(parent_organism__isnull=True)),
        "only2p": list(
            State.objects.filter(spectra__subtype="2p")
            .exclude(spectra__subtype="ex")
            .distinct("protein")
            .values("protein__name", "protein__slug")
        ),
        "nolineage": list(
            Protein.visible.filter(lineage=None)
            .annotate(ns=Count("states__spectra"))
            .order_by("-ns")
        ),
    }


def problems_inconsistencies(request):
    return _render_cached_problems(
        request, "problems_inconsistencies.html", _problems_inconsistencies_context
    )


def _problems_inconsistencies_context() -> dict:
    titles = reduce(
        operator.or_,
        (
            Q(primary_reference__title__icontains=item)
            for item in ["activat", "switch", "convert", "dark", "revers"]
        ),
    )
    names = reduce(
        operator.or_,
        (Q(name__startswith=item) for item in ["PA", "rs", "mPA", "PS", "mPS"]),
    )
    switchers = Protein.visible.exclude(name__startswith="mCerulean").filter(titles)
    switchers = switchers | Protein.visible.filter(names)
    switchers = switchers.annotate(ns=Count("states")).filter(ns=1)

    gb_mismatch = []
    with_genbank = (
        Protein.visible.exclude(genbank=None)
        .exclude(seq=None)
        .values("slug", "name", "genbank", "seq")
    )
    gbseqs = get_cached_gbseqs([g["genbank"] for g in with_genbank])
    for item in with_genbank:
        if item["genbank"] in gbseqs:
            gbseq = gbseqs[item["genbank"]][0]
            ourseq = item["seq"]
            if ourseq != gbseq:
                gb_mismatch.append(
                    (
                        item["name"],
                        item["slug"],
                        item["genbank"],
                        str(ourseq.mutations_to(gbseq)),
                        ourseq,
                    )
                )
    p = list(
        Protein.visible.annotate(ndark=Count("states", filter=Q(states__is_dark=True)))
        .annotate(nfrom=Count("transitions__from_state", distinct=True))
        .prefetch_related("states", "transitions")
    )
    bad_switch = []
    for prot in p:
        suggestion = suggested_switch_type(prot)
        if (prot.switch_type or suggestion) and (prot.switch_type != suggestion):
            bad_switch.append((prot, dict(Protein.SwitchingChoices.choices).get(suggestion)))

    return {
        "histags": list(Protein.visible.filter(seq__icontains="HHHHH").values("name", "slug")),
        "linprobs": [
            (node.protein, v)
            for node, v in check_lineages()[0].items()
            if node.protein.is_visible()
        ],
        "nomet": list(Protein.visible.exclude(seq__isnull=True).exclude(seq__istartswith="M")),
        "bad_switch": bad_switch,
        "switchers": list(switchers),
        "mismatch": gb_mismatch,
    }


def _get_or_create_reference(doi: str) -> Reference:
    """Get or create the Reference for `doi`; `ValidationError` if invalid or unknown."""
    doi = doi.strip().lower()
    validate_doi(doi)
    try:
        return Reference.objects.get_or_create(doi=doi)[0]
    except httpx.HTTPStatusError as e:
        if e.response.status_code == 404:
            raise ValidationError("DOI not found at Crossref") from e
        raise


@login_required
@require_POST
def add_reference(request, slug=None):
    p = get_object_or_404(Protein, slug=slug)
    try:
        with reversion.create_revision():
            ref = _get_or_create_reference(request.POST.get("reference_doi", ""))
            p.references.add(ref)
            if not request.user.is_staff:
                p.status = "pending"
                msg = (
                    f"User: {request.user.username}\nProtein: {p}\n"
                    f"Reference: {ref}. {ref.title}\n\n"
                    f"{request.build_absolute_uri(p.get_absolute_url())}"
                )
                mail_managers("Reference Added", msg, fail_silently=True)
            p.save()
            reversion.set_user(request.user)
            reversion.set_comment(f"Added Reference: {ref}")
            try:
                uncache_protein_page(slug, request)
            except Exception as e:
                logger.error("failed to uncache protein: %s", e)
    except ValidationError as e:
        return JsonResponse({"status": "failed", "msg": e.messages[0]}, status=400)
    return JsonResponse({"status": "success"})


@login_required
@require_POST
def add_protein_excerpt(request, slug=None):
    p = get_object_or_404(Protein, slug=slug)
    try:
        with reversion.create_revision():
            content = request.POST.get("excerpt_content")
            if content:
                ref = _get_or_create_reference(request.POST.get("excerpt_doi", ""))
                p.references.add(ref)
                excerpt = Excerpt.objects.create(
                    reference=ref, content=strip_tags(content), created_by=request.user
                )
                excerpt.proteins.add(p)
                if not request.user.is_staff:
                    msg = (
                        f"User: {request.user.username}\nProtein: {p}\n"
                        f"Reference: {ref}, {ref.title}\nExcerpt: "
                        f"{strip_tags(content)}\n{request.build_absolute_uri(p.get_absolute_url())}"
                    )
                    mail_managers("Excerpt Added", msg, fail_silently=True)
                p.save()
                reversion.set_user(request.user)
                reversion.set_comment(f"Added Excerpt from {ref}")
                try:
                    uncache_protein_page(slug, request)
                except Exception as e:
                    logger.error("failed to uncache protein: %s", e)
    except ValidationError as e:
        return JsonResponse({"status": "failed", "msg": e.messages[0]}, status=400)
    return JsonResponse({"status": "success"})


def _revert_to_revision(request, revision: Revision) -> JsonResponse:
    with transaction.atomic():
        revision.revert(delete=True)
        # revert() restores rows without calling save(): record the restored values as
        # measurements, or the next rebuild_attributes() would undo the revert
        state_ids = {
            v.object_id
            for v in revision.version_set.select_related("content_type")
            if issubclass(v.content_type.model_class(), FluorState)
        }
        for state in FluorState.objects.filter(pk__in=state_ids):
            state.as_subclass().write_through()
        proteins = {
            v.object for v in revision.version_set.all() if v.object._meta.model_name == "protein"
        }
        if len(proteins) == 1:
            p = proteins.pop()
            with reversion.create_revision():
                reversion.set_user(request.user)
                reversion.set_comment(f"Reverted to revision dated {revision.date_created}")
                p.save()
                with contextlib.suppress(Exception):
                    uncache_protein_page(p.slug, request)

    return JsonResponse({"status": 200})


@require_POST
@staff_member_required
def revert_version(request, ver=None):
    version = get_object_or_404(Version.objects.select_related("revision"), id=ver)
    return _revert_to_revision(request, version.revision)


@require_POST
@staff_member_required
def revert_revision(request, rev=None):
    return _revert_to_revision(request, get_object_or_404(Revision, id=rev))


@login_required
def update_transitions(request, slug=None):
    template_name = "proteins/forms/_transition_form.html"
    obj = Protein.objects.get(slug=slug)
    if request.method == "POST":
        formset = StateTransitionFormSet(request.POST, instance=obj)
        if not formset.is_valid():
            return render(request, template_name, {"transition_form": formset}, status=422)

        with transaction.atomic(), reversion.create_revision():
            formset.save()
            chg_string = "\n".join(get_form_changes(formset))

            if not request.user.is_staff:
                obj.status = "pending"
                mail_managers(
                    "Transition updated",
                    f"User: {request.user.username}\nProtein: {obj}\n\n{chg_string}",
                    fail_silently=True,
                )
            obj.save()
            reversion.set_user(request.user)
            reversion.set_comment(chg_string)
            try:
                uncache_protein_page(slug, request)
            except Exception as e:
                logger.error("failed to uncache protein: %s", e)
            check_switch_type(obj, request)
        return HttpResponse(status=200)
    else:
        formset = StateTransitionFormSet(instance=obj)
        formset.form.base_fields["from_state"].queryset = State.objects.filter(protein=obj)
        formset.form.base_fields["to_state"].queryset = State.objects.filter(protein=obj)
        return render(request, template_name, {"transition_form": formset})


@login_required
def protein_bleach_formsets(request, slug):
    template_name = "proteins/protein_bleach_form.html"
    BleachMeasurementFormSet = modelformset_factory(
        BleachMeasurement, BleachMeasurementForm, extra=1, can_delete=True
    )
    protein = _get_protein_or_404(request, slug)
    qs = BleachMeasurement.objects.filter(state__protein=protein)
    if request.method == "POST":
        formset = BleachMeasurementFormSet(request.POST, queryset=qs)
        formset.form.base_fields["state"].queryset = State.objects.filter(protein__slug=slug)
        if not formset.is_valid():
            return render(request, template_name, {"formset": formset, "protein": protein})

        with transaction.atomic(), reversion.create_revision():
            saved = formset.save(commit=False)
            for s in saved:
                if not s.created_by:
                    s.created_by = request.user
                s.updated_by = request.user
                s.save()
            for s in formset.deleted_objects:
                s.delete()

            chg_string = "\n".join(get_form_changes(formset))

            if not request.user.is_staff:
                protein.status = "pending"
                mail_managers(
                    "BleachMeasurement Added",
                    f"User: {request.user.username}\nProtein: {protein}\n{chg_string}\n\n"
                    f"{request.build_absolute_uri(protein.get_absolute_url())}",
                    fail_silently=True,
                )
            # else:
            #     protein.status = 'approved'

            protein.save()
            reversion.set_user(request.user)
            reversion.set_comment(chg_string)
            try:
                uncache_protein_page(slug, request)
            except Exception as e:
                logger.error("failed to uncache protein: %s", e)
        return HttpResponseRedirect(protein.get_absolute_url())
    else:
        formset = BleachMeasurementFormSet(queryset=qs)
        formset.form.base_fields["state"].queryset = State.objects.filter(protein__slug=slug)
    return render(request, template_name, {"formset": formset, "protein": protein})


@login_required
def bleach_comparison(request, pk=None):
    template_name = "proteins/bleach_comparison_form.html"
    if request.method == "POST":
        formset = bleach_items_formset(request.POST)
        bcf = BleachComparisonForm(request.POST)
        if not formset.is_valid() or not bcf.is_valid():
            return render(request, template_name, {"formset": formset, "mainform": bcf})
        d = bcf.cleaned_data
        d["reference"], _ = Reference.objects.get_or_create(doi=d.pop("reference_doi"))
        for form in formset.forms:
            if form.has_changed():
                d["state"] = form.cleaned_data["state"]
                d["rate"] = form.cleaned_data["rate"]
                BleachMeasurement.objects.create(**d)
        return redirect(d["reference"])
    else:
        formset = bleach_items_formset()
        if pk:
            reference = get_object_or_404(Reference, id=pk)
            bcf = BleachComparisonForm({"reference_doi": reference.doi})
            bcf.fields["reference_doi"].widget.attrs["readonly"] = True
        else:
            bcf = BleachComparisonForm()
    return render(request, template_name, {"formset": formset, "mainform": bcf})


class OrganismListView(ListView):
    """renders html for the list of all organisms"""

    queryset = Organism.objects.annotate(num_prot=Count("proteins")).select_related("photo")


class OrganismDetailView(DetailView):
    """renders html for single organism page"""

    queryset = (
        Organism.objects.all()
        .select_related("photo")
        .prefetch_related(
            Prefetch("proteins", queryset=Protein.visible.prefetch_related("states"))
        )
    )

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        context["photo"] = getattr(self.object, "photo", None)
        return context


def spectra_csv(request):
    try:
        idlist = [int(x) for x in request.GET.get("q", "").split(",") if x]
        spectralist = Spectrum.objects.public().filter(id__in=idlist)
        if spectralist:
            return spectra2csv(spectralist)
    except Exception:
        return HttpResponse("malformed spectra csv request")
    else:
        return HttpResponse("malformed spectra csv request")


@login_required
def flag_object(request):
    if not is_ajax(request):
        return HttpResponseNotAllowed([])
    try:
        model_type = request.POST["target_model"]
        id_ = request.POST["target_id"]
        model = apps.get_model(model_type)
        obj = get_object_or_404(model, id=id_)

        status = None
        if request.POST["flagged"] == "1":
            if request.user.is_staff:
                obj.status = model.STATUS.approved
                status = "unflagged"
        else:
            obj.status = model.STATUS.flagged
            status = "flagged"
        obj.save()

        if status:
            try:
                uncache_protein_page(obj.protein.slug, request)
            except Exception as e:
                logger.error("failed to uncache protein: %s", e)

            mail_admins(
                f"{model_type} {status}",
                f"User: {request.user.username}\nObject: {obj}\nID: {obj.pk}\n"
                f"{request.build_absolute_uri(obj.get_absolute_url())}",
                fail_silently=True,
            )

        return JsonResponse({"status": status})
    except (KeyError, ValueError):
        return HttpResponseBadRequest()


def protein_history(request, slug):
    protein = _get_protein_or_404(request, slug)
    return render(
        request,
        "history.html",
        {
            "protein": protein,
            "history": protein.history(
                [
                    "modified",
                    "created_by_id",
                    "status_changed",
                    "emhex",
                    "exhex",
                    "updated_by_id",
                    "status",
                    "seq_comment",
                ]
            ),
            "request": request,
        },
    )
