"""Local graph lookup, review, import and export endpoints."""
import hashlib
import json
from typing import Literal

from fastapi import APIRouter, Header, HTTPException, Query, Response
from pydantic import BaseModel, Field, ValidationError

from backend.app.core.config import RUO
from backend.app.core.security import (
    decode_token,
    make_token,
    new_api_key,
    verify_password,
)
from backend.app.core import persistence
from backend.app.core.store import DB, log_event, unpack
from backend.app.models.schemas import Evidence, RelationIn
from backend.app.services.cross_source import (
    CROSS_SOURCE_TABLES,
    build_target_dossier,
    cached_cross_source,
    causal_cascade,
    combination_cascade,
    compare_pair,
    cross_source_tsv,
    dna_loci_index,
    enrich_bidirectional_signature,
    enrich_gene_set,
    filter_targets,
    hallmark_crosstalk,
    screen_compounds,
    stress_test_target,
)
from halo_aging.discovery_frontier import compute_discovery_frontier
from halo_aging.dna_planner import compute_dna_plan, dna_plan_markdown
from halo_aging.drug_scorecard import build_drug_scorecard, compare_drugs
from halo_aging.organ_balance import optimize_aging_regimens, organ_drug_balance
from backend.app.services.exporter import export_graph, map_snapshot, study_pairs
from backend.app.services.normalizer import add_entity_aliases
from backend.app.services.pubmed import efetch, esearch
from backend.app.services.search import build_answer_card, matches_entity, nl_to_filters, search_rows

DB.seed()
entities_rt = APIRouter(prefix="/api/v1/entities", tags=["entities"])
relations_rt = APIRouter(prefix="/api/v1/relations", tags=["relations"])
search_rt = APIRouter(prefix="/api/v1/search", tags=["search"])
compare_rt = APIRouter(prefix="/api/v1/compare", tags=["compare"])
enrich_rt = APIRouter(prefix="/api/v1/enrich", tags=["enrich"])
targets_rt = APIRouter(prefix="/api/v1/targets", tags=["targets"])
cascade_rt = APIRouter(prefix="/api/v1/cascade", tags=["cascade"])
crosstalk_rt = APIRouter(prefix="/api/v1/crosstalk", tags=["crosstalk"])
organs_rt = APIRouter(prefix="/api/v1/organs", tags=["organs"])
drugs_rt = APIRouter(prefix="/api/v1/drugs", tags=["drugs"])
discovery_rt = APIRouter(prefix="/api/v1/discovery", tags=["discovery"])
dna_rt = APIRouter(prefix="/api/v1/dna", tags=["dna"])
export_rt = APIRouter(prefix="/api/v1/export", tags=["export"])
admin_rt = APIRouter(prefix="/api/v1/admin", tags=["admin"])
auth_rt = APIRouter(prefix="/api/v1/auth", tags=["auth"])
keys_rt = APIRouter(prefix="/api/v1/apikeys", tags=["apikeys"])
ingest_rt = APIRouter(prefix="/api/v1/ingest", tags=["ingest"])
saved_rt = APIRouter(prefix="/api/v1/saved", tags=["saved"])

def _role(auth: str | None) -> str:
    if not auth or not auth.startswith("Bearer "):
        return "viewer"
    try:
        return decode_token(auth[7:]).get("role", "viewer")
    except Exception:  # noqa: BLE001 - JWT-or-API-key fallback is intentional
        # API key path
        h = hashlib.sha256(auth[7:].encode()).hexdigest()
        with persistence.transaction() as conn:
            row = conn.execute("SELECT role FROM api_keys WHERE hash=?", (h,)).fetchone()
        return row[0] if row else "viewer"


def _prefix(auth: str | None) -> str:
    if not auth or not auth.startswith("Bearer "):
        return "anon"
    try:
        return "jwt:" + str(decode_token(auth[7:]).get("sub", "?"))
    except Exception:  # noqa: BLE001 - API-key path
        digest = hashlib.sha256(auth[7:].encode()).hexdigest()
        with persistence.transaction() as conn:
            if not conn.execute("SELECT 1 FROM api_keys WHERE hash=?", (digest,)).fetchone():
                raise HTTPException(401, "invalid credentials")
        return "key:" + digest[:12]


def _graph(workspace, authorization):
    if workspace != "public" and _role(authorization) not in ("admin", "curator"):
        raise HTTPException(403, "local curator access required for named workspaces")
    return DB.graph(workspace)


@entities_rt.get("")
def list_entities(q: str = "", type: str = "", page: int = Query(1, ge=1),
                  size: int = Query(50, ge=1, le=500), workspace: str = "public",
                  authorization: str | None = Header(None)):
    entities, _ = _graph(workspace, authorization)
    items = [e for e in entities.values() if (not type or type == e["type"])
             and (not q or matches_entity(e, q))]
    items.sort(key=lambda e: (e["label"].casefold() != q.strip().casefold(), e["label"].casefold(), e["id"]))
    return {"data": items[(page-1)*size:page*size], "total": len(items), "disclaimer": RUO}


@entities_rt.get("/{eid}")
def get_entity(eid: str, workspace: str = "public", authorization: str | None = Header(None)):
    entities, relations = _graph(workspace, authorization)
    if eid not in entities:
        raise HTTPException(404, "entity not found")
    edges = [r for r in relations if eid in (r["from"], r["to"])]
    labels = {node: entities[node]["label"] for edge in edges for node in (edge["from"], edge["to"])}
    labels[eid] = entities[eid]["label"]
    return {"entity": entities[eid], "relations": edges, "labels": labels, "disclaimer": RUO}


@relations_rt.get("")
def list_relations(type: str = "", min_confidence: float = Query(0, ge=0, le=1), study_type: str = "",
                   species: str = "", limit: int = Query(100, ge=1, le=5000), offset: int = Query(0, ge=0),
                   workspace: str = "public", authorization: str | None = Header(None)):
    _, relations = _graph(workspace, authorization)
    out = [r for r in relations if (not type or r["type"] == type)
           and (r["confidence"] or 0) >= min_confidence
           and any((not study_type or e.get("study_type") == study_type)
                   and (not species or e.get("species") == species) for e in r["evidence"])]
    return {"data": out[offset:offset+limit], "total": len(out), "disclaimer": RUO}


@relations_rt.post("")
def propose_relation(rel: RelationIn, workspace: str = "public",
                     authorization: str | None = Header(None)):
    from backend.app.services.validation import validate_relation
    ev = [e.model_dump() for e in rel.evidence]
    if workspace != "public" and _role(authorization) not in ("admin", "curator"):
        raise HTTPException(403, "local curator access required for named workspaces")
    entities = DB.entities
    if rel.from_id not in entities or rel.to_id not in entities:
        raise HTTPException(422, "both endpoints must exist in the graph")
    ftype = entities[rel.from_id]["type"]
    ttype = entities[rel.to_id]["type"]
    violations = validate_relation(rel.from_id, rel.to_id, rel.type,
                                   rel.confidence, ev, ftype, ttype)
    if violations:
        raise HTTPException(422, {"violations": violations})
    tenant = None if workspace == "public" else workspace
    rid = DB.add_relation(rel.from_id, rel.to_id, rel.type, rel.confidence,
                          ev, "pending", rel.extraction_method, tenant, _prefix(authorization))
    return {"id": rid["id"], "status": "pending", "workspace": workspace, "disclaimer": RUO}

class SearchRequest(BaseModel):
    query: str = Field(min_length=1, max_length=1000)
    workspace: str = "public"
    offset: int = Field(default=0, ge=0)
    limit: int | None = Field(default=None, ge=1, le=50)


@search_rt.post("")
def search(body: SearchRequest, authorization: str | None = Header(None)):
    from backend.app.core.quotas import check_and_record
    q = body.query.strip()
    if not q:
        raise HTTPException(422, "enter a gene or search phrase")
    if any(w in q.lower() for w in ["dose for me", "diagnose", "treat my", "should i take"]):
        return {"refused": True, "message": "HALO is a research catalogue. " + RUO}
    entities, relations = _graph(body.workspace, authorization)
    filters = nl_to_filters(q)
    rows = search_rows(filters, entities, relations)
    page = rows[body.offset:body.offset + (body.limit or 50)]
    return {"mode": filters["mode"], "filters": filters, "cypher_hint": "", "total": len(rows),
            "offset": body.offset, "rows": page, "answer_card": build_answer_card(page, entities, body.limit or 5),
            "quota": check_and_record(_prefix(authorization), "search"), "disclaimer": RUO}


class ExportRequest(BaseModel):
    format: Literal["json", "csv", "jsonld", "graphml", "cypher", "turtle"] = "json"


@export_rt.get("/map")
def export_map():
    entities, relations = DB.graph()
    add_entity_aliases(entities)
    return map_snapshot(entities, relations)


@export_rt.post("")
def export(body: ExportRequest):
    return export_graph(*DB.graph(), body.format)


@export_rt.get("/study-pairs")
def export_study_pairs():
    return study_pairs(*DB.graph())


@export_rt.get("/cross-source")
def export_cross_source():
    _, raw = cached_cross_source(DB)
    return Response(content=raw, media_type="application/json")


@export_rt.get("/cross-source/{table}.tsv")
def export_cross_source_tsv(table: str):
    if table not in CROSS_SOURCE_TABLES:
        raise HTTPException(404, "unknown cross-source table")
    payload, _ = cached_cross_source(DB)
    return Response(
        content=cross_source_tsv(payload, table),
        media_type="text/tab-separated-values; charset=utf-8",
        headers={"Content-Disposition": f'attachment; filename="{table}.tsv"'},
    )


@compare_rt.get("")
def compare_gene_pair(a: str = Query(..., min_length=1), b: str = Query(..., min_length=1)):
    entities, relations = DB.graph()
    add_entity_aliases(entities)
    try:
        return compare_pair(entities, relations, a, b)
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


class EnrichRequest(BaseModel):
    genes: list[str] = Field(default_factory=list, max_length=2000)
    text: str = Field(default="", max_length=40000)


class SignatureEnrichRequest(BaseModel):
    up_genes: list[str] = Field(default_factory=list, max_length=2000)
    down_genes: list[str] = Field(default_factory=list, max_length=2000)
    up_text: str = Field(default="", max_length=40000)
    down_text: str = Field(default="", max_length=40000)


@enrich_rt.post("")
def enrich_genes(body: EnrichRequest):
    terms = list(body.genes)
    if body.text.strip():
        terms.append(body.text)
    if not terms:
        raise HTTPException(422, "provide at least one gene symbol, alias or NCBI Gene ID")
    entities, relations = DB.graph()
    add_entity_aliases(entities)
    return enrich_gene_set(entities, relations, terms)


@enrich_rt.post("/signature")
def enrich_signature(body: SignatureEnrichRequest):
    up_terms = list(body.up_genes)
    down_terms = list(body.down_genes)
    if body.up_text.strip():
        up_terms.append(body.up_text)
    if body.down_text.strip():
        down_terms.append(body.down_text)
    if not up_terms and not down_terms:
        raise HTTPException(422, "provide at least one up-regulated or down-regulated gene")
    entities, relations = DB.graph()
    add_entity_aliases(entities)
    return enrich_bidirectional_signature(entities, relations, up_terms, down_terms)


@targets_rt.get("")
def list_targets(
    q: str = "",
    longevitymap: str = "",
    cellage_effect: str = "",
    non_cancer_only: bool = False,
    expression: str = "",
    senmayo: str = "",
    disease: str = "",
    process: str = "",
    clinical_stage: str = "",
    non_essential_only: bool = False,
    no_safety_flags: bool = False,
    exclude_cancer_drivers: bool = False,
    has_hq_probe: bool = False,
    compartment: str = "",
    has_clinvar: bool = False,
    has_causal: bool = False,
    has_switchpoint: bool = False,
    has_chemical: bool = False,
    has_drugage: bool = False,
    mouse_ko: str = "",
    organ: str = "",
    plasma: str = "",
    trials: str = "",
    causal_genetics: str = "",
    moa: str = "",
    single_cell: str = "",
    structure: str = "",
    has_gendr: bool = False,
    transcriptomics: str = "",
    methylation: str = "",
    pqtl: str = "",
    perturbseq: str = "",
    senepy: str = "",
    interventions: str = "",
    sc_immune: str = "",
    aging_wave: str = "",
    centenarian: str = "",
    chip: str = "",
    telomere: str = "",
    muscle_sc: str = "",
    sasp_secretome: str = "",
    brain_seaad: str = "",
    organ_sc: str = "",
    dna_layer: str = "",
    sort: str = "layers",
    limit: int = Query(50, ge=1, le=1060),
    offset: int = Query(0, ge=0),
):
    payload, _ = cached_cross_source(DB)
    return filter_targets(
        payload,
        q=q,
        longevitymap=longevitymap,
        cellage_effect=cellage_effect,
        non_cancer_only=non_cancer_only,
        expression=expression,
        senmayo=senmayo,
        disease=disease,
        process=process,
        clinical_stage=clinical_stage,
        non_essential_only=non_essential_only,
        no_safety_flags=no_safety_flags,
        exclude_cancer_drivers=exclude_cancer_drivers,
        has_hq_probe=has_hq_probe,
        compartment=compartment,
        has_clinvar=has_clinvar,
        has_causal=has_causal,
        has_switchpoint=has_switchpoint,
        has_chemical=has_chemical,
        has_drugage=has_drugage,
        mouse_ko=mouse_ko,
        organ=organ,
        plasma=plasma,
        trials=trials,
        causal_genetics=causal_genetics,
        moa=moa,
        single_cell=single_cell,
        structure=structure,
        has_gendr=has_gendr,
        transcriptomics=transcriptomics,
        methylation=methylation,
        pqtl=pqtl,
        perturbseq=perturbseq,
        senepy=senepy,
        interventions=interventions,
        sc_immune=sc_immune,
        aging_wave=aging_wave,
        centenarian=centenarian,
        chip=chip,
        telomere=telomere,
        muscle_sc=muscle_sc,
        sasp_secretome=sasp_secretome,
        brain_seaad=brain_seaad,
        organ_sc=organ_sc,
        dna_layer=dna_layer,
        sort=sort,
        limit=limit,
        offset=offset,
    )


@targets_rt.get("/{gene}/dossier")
def get_target_dossier(gene: str, format: Literal["json", "markdown"] = "json"):
    payload, _ = cached_cross_source(DB)
    try:
        dossier = build_target_dossier(payload, gene)
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    if format == "markdown":
        return Response(
            content=dossier["markdown"],
            media_type="text/markdown; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="halo-dossier-{dossier["gene"].lower()}.md"'},
        )
    return dossier


@targets_rt.get("/{gene}/risk-check")
@targets_rt.get("/{gene}/stress-test")
def get_target_stress_test(gene: str, action: Literal["inhibit", "activate"] = "inhibit"):
    payload, _ = cached_cross_source(DB)
    result = stress_test_target(payload, gene, action=action)
    if "error" in result:
        raise HTTPException(404, result["error"])
    return result


@organs_rt.get("/drug-balance")
def get_organ_drug_balance(
    anchor: str = "",
    organ: str = "",
    clinical_only: bool = False,
    non_oncology_only: bool = False,
    zero_aggravation: bool = False,
    exclude_high_risk: bool = False,
    exclude_boxed_or_withdrawn: bool = False,
    bbb_filter: str = "",
    senolytic_filter: str = "",
    limit: int = Query(30, ge=1, le=200),
):
    payload, _ = cached_cross_source(DB)
    try:
        return organ_drug_balance(
            payload,
            anchor=anchor,
            organ=organ,
            clinical_only=clinical_only,
            non_oncology_only=non_oncology_only,
            zero_aggravation=zero_aggravation,
            exclude_high_risk=exclude_high_risk,
            exclude_boxed_or_withdrawn=exclude_boxed_or_withdrawn,
            bbb_filter=bbb_filter,
            senolytic_filter=senolytic_filter,
            limit=limit,
        )
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@organs_rt.get("/regimens")
def get_optimal_regimens(
    goal: Literal["whole_body", "brain_cns", "senomorphic"] = "whole_body",
    approved_only: bool = True,
    non_oncology_only: bool = False,
    exclude_boxed_or_withdrawn: bool = True,
    limit: int = Query(15, ge=1, le=50),
):
    payload, _ = cached_cross_source(DB)
    try:
        return optimize_aging_regimens(
            payload,
            goal=goal,
            approved_only=approved_only,
            non_oncology_only=non_oncology_only,
            exclude_boxed_or_withdrawn=exclude_boxed_or_withdrawn,
            limit=limit,
        )
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@drugs_rt.get("/compare")
def get_drug_comparison(
    a: str = Query(..., min_length=1),
    b: str = Query(..., min_length=1),
    format: Literal["json", "markdown"] = "json",
):
    payload, _ = cached_cross_source(DB)
    try:
        comp = compare_drugs(payload, a, b)
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    if format == "markdown":
        slug_a = comp["drug_a"]["compound_key"].replace(" ", "-")
        slug_b = comp["drug_b"]["compound_key"].replace(" ", "-")
        return Response(
            content=comp["markdown"],
            media_type="text/markdown; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="halo-drug-compare-{slug_a}-vs-{slug_b}.md"'},
        )
    return comp


@discovery_rt.get("/frontier")
def get_discovery_frontier(
    track: Literal["all", "repurpose", "novel"] = "all",
    max_fails: int = Query(0, ge=0, le=10),
    min_lines: int = Query(3, ge=1, le=11),
    limit: int = Query(30, ge=1, le=200),
    format: Literal["json", "markdown"] = "json",
):
    payload, _ = cached_cross_source(DB)
    res = compute_discovery_frontier(
        payload,
        track=track,
        max_fails=max_fails,
        min_lines=min_lines,
        limit=limit,
    )
    if format == "markdown":
        return Response(
            content=res["markdown"],
            media_type="text/markdown; charset=utf-8",
            headers={"Content-Disposition": 'attachment; filename="halo-discovery-frontier.md"'},
        )
    return res


@dna_rt.get("/planner")
def get_dna_planner(
    profile: str = "",
    aav_fit: str = "",
    dna_crew: str = "",
    progeroid_only: bool = False,
    mtdna_only: bool = False,
    somatic_only: bool = False,
    somatic_tissue: str = "",
    base_editable_only: bool = False,
    promoter_cpg_only: bool = False,
    reprogramming_only: bool = False,
    consensus_reset_only: bool = False,
    mammal_evo: str = "",
    q: str = "",
    limit: int = Query(50, ge=1, le=200),
    offset: int = Query(0, ge=0),
    format: Literal["json", "markdown"] = "json",
):
    payload, _ = cached_cross_source(DB)
    try:
        res = compute_dna_plan(
            payload,
            profile=profile,
            aav_fit=aav_fit,
            dna_crew=dna_crew,
            progeroid_only=progeroid_only,
            mtdna_only=mtdna_only,
            somatic_only=somatic_only,
            somatic_tissue=somatic_tissue,
            base_editable_only=base_editable_only,
            promoter_cpg_only=promoter_cpg_only,
            reprogramming_only=reprogramming_only,
            consensus_reset_only=consensus_reset_only,
            mammal_evo=mammal_evo,
            q=q,
            limit=limit,
            offset=offset,
        )
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    if format == "markdown":
        return Response(
            content=dna_plan_markdown(res),
            media_type="text/markdown; charset=utf-8",
            headers={"Content-Disposition": 'attachment; filename="halo-dna-report.md"'},
        )
    return res


@dna_rt.get("/loci")
def get_dna_loci():
    """Return GRCh38 canonical exon coordinates, ClinVar editability counts, and variant/CpG markers."""
    return dna_loci_index()


@dna_rt.get("/loci/{symbol}")
def get_dna_locus_for_gene(symbol: str):
    """Return GRCh38 exon structure, ClinVar/LongevityMap/CpG markers, and pan-tissue somatic clones for one gene."""
    loci = dna_loci_index()
    needle = symbol.strip().upper()
    hit_sym = next((k for k in loci if k.upper() == needle), None)
    if not hit_sym:
        raise HTTPException(404, f"No DNA locus found for gene: {symbol}")
    payload, _ = cached_cross_source(DB)
    prof = next((p for p in (payload.get("gene_profiles") or {}).values() if p["symbol"].upper() == needle), None)
    return {
        "symbol": hit_sym,
        **loci[hit_sym],
        "pan_tissue_somatic": (prof or {}).get("pan_tissue_somatic") or [],
    }


@drugs_rt.get("/{compound}")
def get_drug_scorecard(compound: str, format: Literal["json", "markdown"] = "json"):
    payload, _ = cached_cross_source(DB)
    try:
        sc = build_drug_scorecard(payload, compound)
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    if format == "markdown":
        slug = sc["compound_key"].replace(" ", "-")
        return Response(
            content=sc["markdown"],
            media_type="text/markdown; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="halo-drug-{slug}.md"'},
        )
    return sc


@cascade_rt.get("")
def get_causal_cascade(
    gene: str = "",
    compound: str = "",
    targets: str = "",
    action: Literal["inhibit", "activate"] = "inhibit",
    depth: int = Query(2, ge=1, le=2),
    direct_only: bool = False,
):
    payload, _ = cached_cross_source(DB)
    try:
        return causal_cascade(
            payload,
            gene=gene,
            compound=compound,
            targets=targets,
            action=action,
            depth=depth,
            direct_only=direct_only,
        )
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@cascade_rt.get("/combo")
def get_combination_cascade(
    a_gene: str = "",
    a_compound: str = "",
    a_targets: str = "",
    a_action: Literal["inhibit", "activate"] = "inhibit",
    b_gene: str = "",
    b_compound: str = "",
    b_targets: str = "",
    b_action: Literal["inhibit", "activate"] = "inhibit",
    depth: int = Query(2, ge=1, le=2),
    direct_only: bool = False,
):
    payload, _ = cached_cross_source(DB)
    try:
        return combination_cascade(
            payload,
            a_gene=a_gene,
            a_compound=a_compound,
            a_targets=a_targets,
            a_action=a_action,
            b_gene=b_gene,
            b_compound=b_compound,
            b_targets=b_targets,
            b_action=b_action,
            depth=depth,
            direct_only=direct_only,
        )
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@cascade_rt.get("/screen")
def get_compound_screen(
    anchor_compound: str = "",
    exclude_shared_target: bool = True,
    drugage_only: bool = False,
    hallmark: str = "",
    q: str = "",
    sort: str = "hallmarks",
    depth: int = Query(2, ge=1, le=2),
    limit: int = Query(50, ge=1, le=300),
):
    payload, _ = cached_cross_source(DB)
    try:
        return screen_compounds(
            payload,
            anchor_compound=anchor_compound,
            exclude_shared_target=exclude_shared_target,
            drugage_only=drugage_only,
            hallmark=hallmark,
            q=q,
            sort=sort,
            depth=depth,
            limit=limit,
        )
    except LookupError as exc:
        raise HTTPException(404, str(exc)) from exc


@crosstalk_rt.get("")
def get_hallmark_crosstalk():
    payload, _ = cached_cross_source(DB)
    return hallmark_crosstalk(payload)


@admin_rt.get("/review")
def review_queue(authorization: str | None = Header(None)):
    if _role(authorization) not in ("curator", "admin"):
        raise HTTPException(403, "curator role required")
    return {"pending": [r for r in DB.relations if r["curator_status"] in ("pending", "requires_validation")]}

@admin_rt.post("/review/{rid}")
def review_decide(rid: str, body: dict, authorization: str | None = Header(None)):
    if _role(authorization) not in ("curator", "admin"):
        raise HTTPException(403, "curator role required")
    from backend.app.services.validation import validate_relation
    decision = body.get("decision")
    if decision not in ("approved", "rejected", "requires_validation"):
        raise HTTPException(422, "choose approved, rejected or requires_validation")
    note = body.get("note", "")
    if not isinstance(note, str):
        raise HTTPException(422, "note must be text")
    actor = _prefix(authorization)
    with persistence.transaction(write=True) as conn:
        row = conn.execute("SELECT id,subject,object,status,workspace,data FROM graph_relations WHERE id=?",
                           (rid,)).fetchone()
        if not row:
            raise HTTPException(404, "relation not found")
        r = unpack(row)
        if decision == "approved":
            try:
                for item in r["evidence"]:
                    Evidence.model_validate(item)
            except ValidationError as exc:
                raise HTTPException(422, "evidence contains an invalid source or citation") from exc
            if not all(e.get("pmid") or e.get("doi") or e.get("url") for e in r["evidence"]):
                raise HTTPException(422, "each evidence item needs a PMID, DOI or source URL")
            violations = validate_relation(r["from"], r["to"], r["type"], r["confidence"] or 0, r["evidence"])
            if violations:
                if any(v.startswith("R5:") for v in violations) or body.get("override") is not True or not note.strip():
                    raise HTTPException(422, {"violations": violations})
                log_event(conn, actor, "review_override", {"id": rid, "violations": violations, "note": note})
        data = json.loads(row[-1])
        data["note"] = note
        conn.execute("UPDATE graph_relations SET status=?, data=? WHERE id=?", (decision, json.dumps(data), rid))
        log_event(conn, actor, "review_" + decision, {"id": rid, "note": note})
    return {"id": rid, "status": decision}


@auth_rt.post("/login")
def login(body: dict):
    with persistence.transaction() as conn:
        u = conn.execute("SELECT pw,role FROM users WHERE email=?", (body.get("email", ""),)).fetchone()
    if not u or not verify_password(body.get("password", ""), u[0]):
        raise HTTPException(401, "invalid credentials")
    return {"access_token": make_token(body["email"], u[1]), "role": u[1]}

@keys_rt.post("")
def create_key(body: dict, authorization: str | None = Header(None)):
    if _role(authorization) not in ("admin", "curator"):
        raise HTTPException(403, "admin/curator required")
    raw, h, prefix = new_api_key()
    role = body.get("role", "viewer")
    if role not in ("viewer", "curator", "admin") or (role == "admin" and _role(authorization) != "admin"):
        raise HTTPException(403, "role unavailable")
    actor = _prefix(authorization)
    with persistence.transaction(write=True) as conn:
        conn.execute("INSERT INTO api_keys VALUES (?,?,?)", (h, prefix, role))
        log_event(conn, actor, "key_created", {"prefix": prefix})
    return {"api_key": raw, "prefix": prefix, "warning": "store once; only hash retained"}

@saved_rt.get("")
def saved_list(authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "login or API key required")
    from backend.app.core.persistence import list_items
    items = list_items(_prefix(authorization))
    return {"data": items, "disclaimer": RUO}

@saved_rt.post("")
def saved_upsert(body: dict, authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "login or API key required")
    kind, name = body.get("kind", ""), (body.get("name") or "").strip()
    if kind not in ("graph", "search") or not name or len(name) > 120:
        raise HTTPException(422, "kind must be graph|search and name 1-120 chars")
    from backend.app.core.persistence import save_item
    payload = json.dumps(body.get("payload", {}))
    if len(payload) > 20000:
        raise HTTPException(422, "saved payload exceeds 20,000 characters")
    save_item(_prefix(authorization), kind, name, payload, body.get("workspace", "public"))
    DB.audit_emit(_prefix(authorization), "saved_upsert", {"kind": kind, "name": name})
    return {"kind": kind, "name": name, "disclaimer": RUO}

@saved_rt.delete("/{kind}/{name}")
def saved_delete(kind: str, name: str, authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "login or API key required")
    from backend.app.core.persistence import delete_item
    if not delete_item(_prefix(authorization), kind, name):
        raise HTTPException(404, "saved item not found")
    return {"deleted": True}

@ingest_rt.post("/adapters")
def ingest_adapter(body: dict, authorization: str | None = Header(None)):
    if _role(authorization) not in ("curator", "admin"):
        raise HTTPException(403, "curator role required")
    from backend.app.services.adapters import drugage, genage, opengenes
    runners = {"genage": genage.run, "drugage": drugage.run, "opengenes": opengenes.run}
    source = (body.get("source") or "").lower()
    if source not in runners:
        raise HTTPException(422, f"unknown adapter; choose one of {sorted(runners)}")
    try:
        result = runners[source](actor=_prefix(authorization))
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    result["note"] = ("staged as pending — curator review required before serving; "
                      "adapters never self-approve")
    return result

@ingest_rt.post("/jobs")
def ingest_job(body: dict, authorization: str | None = Header(None)):
    import uuid
    term = body.get("term", "")
    if not isinstance(term, str) or not term.strip():
        raise HTTPException(422, "enter a PubMed search term")
    try:
        pmids = esearch(term, retmax=5)
        sample = efetch(pmids[0]) if pmids else None
    except (OSError, ValueError, RuntimeError) as exc:
        raise HTTPException(502, "PubMed retrieval failed") from exc
    jid = str(uuid.uuid4())
    preview = {"term": term, "pmids": pmids, "status": "preview", "sample": sample}
    DB.audit_emit(_role(authorization), "ingest_preview", {"jid": jid, "term": term})
    return {"job_id": jid, **preview, "note": "Bibliography preview. Review article evidence before proposing a relation."}
