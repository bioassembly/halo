"""Cross-source joins across GenAge, CellAge, BioGRID and Reactome release files."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from functools import lru_cache
import io
import json
import threading

from backend.app.core import persistence
from backend.app.services.exporter import study_pairs
from backend.app.services.normalizer import entity_aliases
from backend.app.services.seed_loader import ROOT, source_manifest

ATLAS_DATA = ROOT / "frontend/src/data"
CROSS_SOURCE_TABLES = (
    "opposing-reaction-pairs",
    "senescence-gap-candidates",
    "switchpoint-reactions",
    "process-bridges",
)
_CACHE_LOCK = threading.Lock()
_CACHE_KEY: tuple | None = None
_CACHE_VALUE: tuple[dict, bytes] | None = None


def cached_cross_source(db) -> tuple[dict, bytes]:
    """Compute cross_source_index once per public graph state and reuse compact JSON bytes."""
    global _CACHE_KEY, _CACHE_VALUE
    key = persistence.cache_stamp()
    with _CACHE_LOCK:
        if _CACHE_KEY == key and _CACHE_VALUE is not None:
            return _CACHE_VALUE
        data = cross_source_index(*db.graph())
        raw = json.dumps(data, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
        _CACHE_KEY = key
        _CACHE_VALUE = (data, raw)
        return _CACHE_VALUE


@lru_cache(maxsize=1)
def _reactome_bundle():
    pathways = json.loads((ATLAS_DATA / "reactome-pathways.json").read_text(encoding="utf-8"))
    reactions = json.loads((ATLAS_DATA / "reactome-reactions.json").read_text(encoding="utf-8"))
    gene_events = json.loads((ATLAS_DATA / "reactome-gene-events.json").read_text(encoding="utf-8"))
    figures = json.loads((ATLAS_DATA / "reactome-figures.json").read_text(encoding="utf-8"))
    papers = json.loads((ATLAS_DATA / "cellage-papers.json").read_text(encoding="utf-8"))
    return pathways, reactions, gene_events, figures, papers


def _collapse(values: set[str]) -> str | None:
    if not values:
        return None
    if len(values) == 1:
        return next(iter(values))
    return "Mixed"


def _context_match(c_a: str | None, c_b: str | None) -> str:
    if c_a == "No" and c_b == "No":
        return "both_non_cancer"
    if c_a == "Yes" and c_b == "Yes":
        return "both_cancer"
    if c_a in ("Yes", "No", "Mixed") and c_b in ("Yes", "No", "Mixed"):
        return "mixed"
    return "incomplete"


def _pair_category(eff_a: str | None, eff_b: str | None, has_genage_a: bool, has_genage_b: bool) -> str:
    if eff_a and eff_b:
        if {eff_a, eff_b} == {"Induces", "Inhibits"}:
            return "opposing"
        if eff_a == eff_b and eff_a in ("Induces", "Inhibits"):
            return "concordant"
        return "unclear"
    if (eff_a and has_genage_b) or (eff_b and has_genage_a):
        return "genage_gap"
    if has_genage_a and has_genage_b:
        return "genage_pair"
    return "unclear"


def _event_locations(reactions: dict) -> dict[str, dict]:
    by_event: dict[str, dict] = {}
    for diagram_id in sorted(reactions):
        for row in reactions[diagram_id]:
            event_id = row.get("reactome")
            if event_id and event_id not in by_event:
                entry = {
                    "id": event_id,
                    "name": row["name"],
                    "diagram": diagram_id,
                    "glyph": row["glyph"],
                }
                for key in ("catalysts", "stimulators", "inhibitors"):
                    if row.get(key):
                        entry[key] = row[key]
                by_event[event_id] = entry
    return by_event


def _extract_layers(entities: dict, relations: list[dict]):
    genes = {eid: e for eid, e in entities.items() if e["type"] == "Gene"}
    entrez_to_eid = {e["ids"]["entrez"]: eid for eid, e in genes.items() if e.get("ids", {}).get("entrez")}

    genage_basis: dict[str, str] = {}
    genage_url: dict[str, str] = {}
    cellage_rows: dict[str, list[dict]] = defaultdict(list)
    biogrid_pairs: dict[tuple[str, str], dict] = {}
    biogrid_adj: dict[str, set[str]] = defaultdict(set)

    for rel in relations:
        method = rel.get("extraction_method")
        if method == "genage_release":
            ev = rel["evidence"][0]
            genage_basis[rel["from"]] = ev.get("inclusion_basis", "")
            genage_url[rel["from"]] = ev.get("url", "")
        elif method == "cellage_release":
            for ev in rel["evidence"]:
                cellage_rows[rel["from"]].append({"relation_id": rel["id"], **ev})
        elif method == "biogrid_release":
            a, b = sorted((rel["from"], rel["to"]))
            biogrid_pairs[(a, b)] = rel
            biogrid_adj[a].add(b)
            biogrid_adj[b].add(a)

    return genes, entrez_to_eid, genage_basis, genage_url, cellage_rows, biogrid_pairs, biogrid_adj


def cross_source_index(entities: dict, relations: list[dict]) -> dict:
    """Join GenAge, CellAge, BioGRID and Reactome by NCBI Gene ID and PMID."""
    pathways_data, reactions_data, gene_events_data, figures_data, _ = _reactome_bundle()
    manifest = source_manifest()
    genes, entrez_to_eid, genage_basis, _, cellage_rows, biogrid_pairs, biogrid_adj = _extract_layers(
        entities, relations
    )

    pathway_names = {pw["id"]: pw["name"] for pw in pathways_data["pathways"]}
    processes = sorted(
        [{"id": pid, "name": pathway_names[pid]} for pid in pathways_data["topics"]],
        key=lambda row: row["name"],
    )

    gene_processes: dict[str, set[str]] = defaultdict(set)
    for pw in pathways_data["pathways"]:
        for entrez in pw["genes"]:
            eid = entrez_to_eid.get(entrez)
            if eid:
                gene_processes[eid].update(pw["topics"])

    event_info = _event_locations(reactions_data)
    event_genes: dict[str, set[str]] = defaultdict(set)
    gene_reaction_count: Counter[str] = Counter()
    for event_id, assigned in gene_events_data["events"].items():
        for entrez in assigned:
            eid = entrez_to_eid.get(entrez)
            if eid:
                event_genes[event_id].add(eid)
                gene_reaction_count[eid] += 1

    gene_profiles: dict[str, dict] = {}
    cellage_effect: dict[str, str | None] = {}
    cellage_cancer: dict[str, str | None] = {}
    cellage_pmids: dict[str, set[str]] = defaultdict(set)

    for eid, gene in sorted(genes.items(), key=lambda item: item[1]["label"]):
        entrez = gene.get("ids", {}).get("entrez")
        if not entrez:
            continue
        obs = cellage_rows.get(eid, [])
        eff = _collapse({row["reported_effect"] for row in obs if row.get("reported_effect")})
        cancer = _collapse({row["cancer_cell"] for row in obs if row.get("cancer_cell")})
        types = sorted({row["senescence_type"] for row in obs if row.get("senescence_type")})
        cellage_effect[eid] = eff
        cellage_cancer[eid] = cancer
        for row in obs:
            if row.get("pmid"):
                cellage_pmids[eid].add(row["pmid"])
        gene_profiles[entrez] = {
            "id": eid,
            "symbol": gene["label"],
            "genage_basis": genage_basis.get(eid),
            "cellage_effect": eff,
            "cellage_cancer": cancer,
            "cellage_types": types,
            "processes": sorted(gene_processes.get(eid, set())),
            "reaction_count": gene_reaction_count[eid],
            "biogrid_partners": len(biogrid_adj.get(eid, set())),
        }

    shared_reactions_by_pair: dict[tuple[str, str], set[str]] = defaultdict(set)
    for event_id, members in event_genes.items():
        ordered = sorted(members)
        for i, first in enumerate(ordered):
            for second in ordered[i + 1 :]:
                shared_reactions_by_pair[(first, second)].add(event_id)

    reaction_pairs = []
    used_events: set[str] = set()
    for pair_key, event_ids in shared_reactions_by_pair.items():
        rel = biogrid_pairs.get(pair_key)
        if not rel:
            continue
        a, b = sorted(pair_key, key=lambda eid: entities[eid]["label"])
        ea, eb = cellage_effect.get(a), cellage_effect.get(b)
        ca, cb = cellage_cancer.get(a), cellage_cancer.get(b)
        evidence = rel["evidence"]
        pmids = {row["pmid"] for row in evidence if row.get("pmid")}
        shared_pmids = sorted(pmids & (cellage_pmids.get(a, set()) | cellage_pmids.get(b, set())))
        methods = sorted({row["experimental_method"] for row in evidence if row.get("experimental_method")})
        low_tp = sum("Low Throughput" in (row.get("throughput") or "") for row in evidence)
        rxns = [ev for ev in sorted(event_ids) if ev in event_info]
        used_events.update(rxns)
        reaction_pairs.append({
            "relation_id": rel["id"],
            "genes": [entities[a]["label"], entities[b]["label"]],
            "entrez": [entities[a]["ids"]["entrez"], entities[b]["ids"]["entrez"]],
            "category": _pair_category(ea, eb, a in genage_basis, b in genage_basis),
            "effects": [ea, eb],
            "cancer_cells": [ca, cb],
            "context_match": _context_match(ca, cb),
            "assays": len(evidence),
            "papers": len(pmids),
            "low_throughput_assays": low_tp,
            "methods": methods,
            "reaction_count": len(rxns),
            "shared_reactions": rxns,
            "shared_pmids": shared_pmids,
        })
    reaction_pairs.sort(key=lambda row: (-row["papers"], -row["reaction_count"], row["genes"]))

    gap_candidates = []
    for eid in sorted(genage_basis):
        if eid in cellage_rows:
            continue
        co_partners = []
        total_ind, total_inh, total_cellage = 0, 0, 0
        shared_rxns_all: set[str] = set()
        for partner in sorted(biogrid_adj.get(eid, set()), key=lambda other: entities[other]["label"]):
            eff = cellage_effect.get(partner)
            if not eff:
                continue
            total_cellage += 1
            if eff == "Induces":
                total_ind += 1
            elif eff == "Inhibits":
                total_inh += 1
            key = (min(eid, partner), max(eid, partner))
            rxns = shared_reactions_by_pair.get(key)
            if rxns:
                shared_rxns_all.update(rxns)
                rel = biogrid_pairs[key]
                papers = len({row["pmid"] for row in rel["evidence"] if row.get("pmid")})
                co_partners.append({
                    "symbol": entities[partner]["label"],
                    "effect": eff,
                    "papers": papers,
                    "reactions": len(rxns),
                })
        if not co_partners:
            continue
        co_partners.sort(key=lambda row: (-row["reactions"], -row["papers"], row["symbol"]))
        gap_candidates.append({
            "id": eid,
            "symbol": entities[eid]["label"],
            "entrez": entities[eid]["ids"]["entrez"],
            "inclusion_basis": genage_basis[eid],
            "co_reaction_count": len(shared_rxns_all),
            "co_reaction_partners": co_partners,
            "total_cellage_partners": total_cellage,
            "inducing_partners": total_ind,
            "inhibiting_partners": total_inh,
            "processes": sorted(gene_processes.get(eid, set())),
        })
    gap_candidates.sort(
        key=lambda row: (
            -len(row["co_reaction_partners"]),
            -row["co_reaction_count"],
            -row["total_cellage_partners"],
            row["symbol"],
        )
    )

    switchpoint_reactions = []
    for event_id, members in event_genes.items():
        if event_id not in event_info:
            continue
        ind_ids = sorted((eid for eid in members if cellage_effect.get(eid) == "Induces"),
                         key=lambda eid: entities[eid]["label"])
        inh_ids = sorted((eid for eid in members if cellage_effect.get(eid) == "Inhibits"),
                         key=lambda eid: entities[eid]["label"])
        if not (ind_ids and inh_ids):
            continue
        unc = sorted(entities[eid]["label"] for eid in members if cellage_effect.get(eid) == "Unclear")
        ga_only = sorted(
            entities[eid]["label"] for eid in members if eid in genage_basis and not cellage_effect.get(eid)
        )
        opposing_bg = sum(
            (min(u, v), max(u, v)) in biogrid_pairs for u in ind_ids for v in inh_ids
        )
        info = event_info[event_id]
        switchpoint_reactions.append({
            "id": event_id,
            "name": info["name"],
            "diagram": info["diagram"],
            "glyph": info["glyph"],
            "induces": [entities[eid]["label"] for eid in ind_ids],
            "inhibits": [entities[eid]["label"] for eid in inh_ids],
            "unclear": unc,
            "genage_only": ga_only,
            "biogrid_opposing_pairs": opposing_bg,
        })
    switchpoint_reactions.sort(
        key=lambda row: (
            -row["biogrid_opposing_pairs"],
            -(len(row["induces"]) + len(row["inhibits"])),
            row["name"],
        )
    )

    process_bridges = []
    for pair_key, rel in biogrid_pairs.items():
        a, b = sorted(pair_key, key=lambda eid: entities[eid]["label"])
        pa, pb = gene_processes.get(a, set()), gene_processes.get(b, set())
        if not pa or not pb or (pa & pb):
            continue
        evidence = rel["evidence"]
        papers = len({row["pmid"] for row in evidence if row.get("pmid")})
        process_bridges.append({
            "relation_id": rel["id"],
            "genes": [entities[a]["label"], entities[b]["label"]],
            "processes": [sorted(pa), sorted(pb)],
            "effects": [cellage_effect.get(a), cellage_effect.get(b)],
            "assays": len(evidence),
            "papers": papers,
        })
    process_bridges.sort(key=lambda row: (-row["papers"], -row["assays"], row["genes"]))

    return {
        "sources": {
            "genage": {"build": manifest["genage"]["build"]},
            "cellage": {"build": manifest["cellage"]["build"]},
            "biogrid": {"release": manifest["biogrid"]["build"]},
            "reactome": {
                "release": pathways_data["release"],
                "diagrams": len(figures_data["figures"]),
            },
        },
        "processes": processes,
        "reactions": {
            ev: {k: v for k, v in event_info[ev].items() if k != "id"}
            for ev in sorted(used_events)
        },
        "gene_profiles": gene_profiles,
        "reaction_pairs": reaction_pairs,
        "gap_candidates": gap_candidates,
        "switchpoint_reactions": switchpoint_reactions,
        "process_bridges": process_bridges,
    }


def consecutive_reactions_for_pair(entrez_a: str, entrez_b: str, sym_a: str, sym_b: str) -> list[dict]:
    """Find directed diagram product->input steps connecting two distinct genes."""
    _, reactions_data, gene_events_data, figures_data, _ = _reactome_bundle()
    events = gene_events_data["events"]
    seen: set[tuple[str, str, str, str]] = set()
    links = []
    for diagram_id in sorted(reactions_data):
        rows = reactions_data[diagram_id]
        by_glyph = {row["glyph"]: row for row in rows}
        diagram_name = figures_data["figures"][diagram_id]["name"]
        for upstream in rows:
            ev1 = upstream.get("reactome")
            if not ev1:
                continue
            g1 = events.get(ev1, {})
            for step in upstream.get("productUses", []):
                downstream = by_glyph.get(step["reactionGlyph"])
                if not downstream:
                    continue
                ev2 = downstream.get("reactome")
                if not ev2 or ev1 == ev2:
                    continue
                g2 = events.get(ev2, {})
                for src_id, src_sym, dst_id, dst_sym in (
                    (entrez_a, sym_a, entrez_b, sym_b),
                    (entrez_b, sym_b, entrez_a, sym_a),
                ):
                    if src_id in g1 and dst_id in g2 and src_id not in g2 and dst_id not in g1:
                        key = (diagram_id, upstream["glyph"], downstream["glyph"], step["participant"])
                        if key in seen:
                            continue
                        seen.add(key)
                        links.append({
                            "diagram": diagram_id,
                            "diagram_name": diagram_name,
                            "from_reaction": ev1,
                            "from_name": upstream["name"],
                            "from_glyph": upstream["glyph"],
                            "from_gene": src_sym,
                            "participant": step["participant"],
                            "to_reaction": ev2,
                            "to_name": downstream["name"],
                            "to_glyph": downstream["glyph"],
                            "to_gene": dst_sym,
                        })
    links.sort(key=lambda row: (row["diagram_name"], row["from_name"], row["to_name"], row["participant"]))
    return links


def resolve_gene_entity(entities: dict, term: str) -> dict | None:
    """Resolve a human atlas gene by symbol, entity ID, NCBI Gene ID, or unique alias."""
    needle = term.strip().casefold()
    if not needle:
        return None
    genes = [e for e in entities.values() if e["type"] == "Gene"]
    for gene in genes:
        if needle in {
            gene["label"].casefold(),
            gene["id"].casefold(),
            str(gene.get("ids", {}).get("entrez", "")).casefold(),
        }:
            return gene
    alias_hits = [
        gene for gene in genes
        if needle in {a.casefold() for a in gene.get("aliases", [])}
        or needle in {a.casefold() for a in entity_aliases(gene["label"], "Gene")}
    ]
    return alias_hits[0] if len(alias_hits) == 1 else None


def compare_pair(entities: dict, relations: list[dict], term_a: str, term_b: str) -> dict:
    """Build a multi-layer comparison report for two human atlas genes."""
    gene_a = resolve_gene_entity(entities, term_a)
    gene_b = resolve_gene_entity(entities, term_b)
    missing = [t for t, g in ((term_a, gene_a), (term_b, gene_b)) if not g]
    if missing:
        raise LookupError("No unique atlas gene matches: " + ", ".join(missing))
    assert gene_a and gene_b
    if gene_a["id"] == gene_b["id"]:
        raise ValueError(f"Both entries refer to {gene_a['label']}. Choose a different second gene.")

    pathways_data, reactions_data, gene_events_data, figures_data, papers_data = _reactome_bundle()
    manifest = source_manifest()
    _, _, genage_basis, genage_url, cellage_rows, biogrid_pairs, biogrid_adj = _extract_layers(
        entities, relations
    )
    pathway_names = {pw["id"]: pw["name"] for pw in pathways_data["pathways"]}

    def gene_processes(entrez: str) -> list[dict]:
        found = set()
        for pw in pathways_data["pathways"]:
            if entrez in pw["genes"]:
                found.update(pw["topics"])
        return [{"id": pid, "name": pathway_names[pid]} for pid in sorted(found, key=lambda p: pathway_names[p])]

    ent_a, ent_b = gene_a["ids"]["entrez"], gene_b["ids"]["entrez"]
    pair_rel = biogrid_pairs.get((min(gene_a["id"], gene_b["id"]), max(gene_a["id"], gene_b["id"])))
    studies = [row for row in study_pairs(entities, relations) if pair_rel and row["relation_id"] == pair_rel["id"]]

    # Shared Reactome reactions
    shared_rxns = []
    event_occs: dict[str, list[dict]] = defaultdict(list)
    for diag_id in sorted(reactions_data):
        for row in reactions_data[diag_id]:
            ev = row.get("reactome")
            if ev:
                event_occs[ev].append({
                    "diagram": diag_id,
                    "diagram_name": figures_data["figures"][diag_id]["name"],
                    "glyph": row["glyph"],
                    "name": row["name"],
                })
    for ev_id, assigned in sorted(gene_events_data["events"].items()):
        if ent_a in assigned and ent_b in assigned and ev_id in event_occs:
            occs = event_occs[ev_id]
            shared_rxns.append({
                "id": ev_id,
                "name": occs[0]["name"],
                "url": f"https://reactome.org/content/detail/{ev_id}",
                "assignments": {ent_a: assigned[ent_a], ent_b: assigned[ent_b]},
                "occurrences": [
                    {"diagram": o["diagram"], "diagram_name": o["diagram_name"], "glyph": o["glyph"]}
                    for o in occs
                ],
            })
    shared_rxns.sort(key=lambda row: row["name"])

    obs_a, obs_b = cellage_rows.get(gene_a["id"], []), cellage_rows.get(gene_b["id"], [])
    eff_a = _collapse({row["reported_effect"] for row in obs_a if row.get("reported_effect")})
    eff_b = _collapse({row["reported_effect"] for row in obs_b if row.get("reported_effect")})
    c_a = _collapse({row["cancer_cell"] for row in obs_a if row.get("cancer_cell")})
    c_b = _collapse({row["cancer_cell"] for row in obs_b if row.get("cancer_cell")})
    pmids = sorted({row["pmid"] for row in obs_a + obs_b if row.get("pmid")})

    procs_a, procs_b = gene_processes(ent_a), gene_processes(ent_b)
    ids_a, ids_b = {p["id"] for p in procs_a}, {p["id"] for p in procs_b}

    mutual_ids = sorted(biogrid_adj.get(gene_a["id"], set()) & biogrid_adj.get(gene_b["id"], set()),
                        key=lambda eid: entities[eid]["label"])
    assay_methods = Counter(
        row["experimental_method"] for row in (pair_rel["evidence"] if pair_rel else [])
        if row.get("experimental_method")
    )

    return {
        "organism": "Homo sapiens",
        "sources": {
            "genage": {"build": manifest["genage"]["build"], "url": manifest["genage"]["url"]},
            "biogrid": {"release": manifest["biogrid"]["build"], "url": manifest["biogrid"]["archive_url"]},
            "cellage": {"build": manifest["cellage"]["build"], "url": manifest["cellage"]["url"]},
            "reactome": {
                "release": pathways_data["release"],
                "diagram_count": len(figures_data["figures"]),
                "assignments": gene_events_data["source"],
            },
        },
        "genes": [
            {
                "id": gene_a["id"],
                "symbol": gene_a["label"],
                "ncbi_gene_id": ent_a,
                "genage": (
                    {"inclusion_basis": genage_basis[gene_a["id"]], "url": genage_url[gene_a["id"]]}
                    if gene_a["id"] in genage_basis else None
                ),
                "processes": procs_a,
                "observations": obs_a,
            },
            {
                "id": gene_b["id"],
                "symbol": gene_b["label"],
                "ncbi_gene_id": ent_b,
                "genage": (
                    {"inclusion_basis": genage_basis[gene_b["id"]], "url": genage_url[gene_b["id"]]}
                    if gene_b["id"] in genage_basis else None
                ),
                "processes": procs_b,
                "observations": obs_b,
            },
        ],
        "senescence_alignment": {
            "category": _pair_category(eff_a, eff_b, gene_a["id"] in genage_basis, gene_b["id"] in genage_basis),
            "effects": [eff_a, eff_b],
            "cancer_cells": [c_a, c_b],
            "context_match": _context_match(c_a, c_b),
        },
        "process_membership": {
            "shared": [p for p in procs_a if p["id"] in ids_b],
            "distinct_bridge": bool(ids_a and ids_b and not (ids_a & ids_b)),
        },
        "cellage_papers": {pmid: papers_data[pmid] for pmid in pmids if pmid in papers_data},
        "physical_association": (
            {
                "relation_id": pair_rel["id"],
                "from": pair_rel["from"],
                "to": pair_rel["to"],
                "symmetric": True,
                "assay_methods": dict(sorted(assay_methods.items(), key=lambda kv: (-kv[1], kv[0]))),
                "low_throughput_assays": sum(
                    "Low Throughput" in (row.get("throughput") or "") for row in pair_rel["evidence"]
                ),
                "assays": pair_rel["evidence"],
            }
            if pair_rel else None
        ),
        "mutual_physical_partners": [
            {"id": eid, "symbol": entities[eid]["label"]} for eid in mutual_ids
        ],
        "papers_in_both_sources": studies,
        "shared_reactions": shared_rxns,
        "consecutive_reactions": consecutive_reactions_for_pair(ent_a, ent_b, gene_a["label"], gene_b["label"]),
    }


def cross_source_tsv(payload: dict, table: str) -> str:
    """Serialize one analytical cross-source table as TSV."""
    if table not in CROSS_SOURCE_TABLES:
        raise KeyError(table)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    proc_names = {p["id"]: p["name"] for p in payload["processes"]}

    if table == "opposing-reaction-pairs":
        writer.writerow([
            "gene_a", "gene_b", "entrez_a", "entrez_b", "effect_a", "effect_b",
            "cancer_cell_a", "cancer_cell_b", "context_match", "biogrid_relation_id",
            "biogrid_assays", "biogrid_papers", "low_throughput_assays", "experimental_methods",
            "shared_reaction_count", "shared_reaction_ids", "shared_pmids",
        ])
        for row in payload["reaction_pairs"]:
            if row["category"] != "opposing":
                continue
            writer.writerow([
                row["genes"][0], row["genes"][1], row["entrez"][0], row["entrez"][1],
                row["effects"][0] or "", row["effects"][1] or "",
                row["cancer_cells"][0] or "", row["cancer_cells"][1] or "",
                row["context_match"], row["relation_id"], row["assays"], row["papers"],
                row["low_throughput_assays"], "|".join(row["methods"]),
                row["reaction_count"], "|".join(row["shared_reactions"]),
                "|".join(row["shared_pmids"]),
            ])
    elif table == "senescence-gap-candidates":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "genage_inclusion_basis", "co_reaction_cellage_partner_count",
            "shared_reaction_count", "total_cellage_biogrid_partners", "inducing_partners",
            "inhibiting_partners", "co_reaction_cellage_partners", "reactome_processes",
        ])
        for row in payload["gap_candidates"]:
            writer.writerow([
                row["symbol"], row["entrez"], row["inclusion_basis"], len(row["co_reaction_partners"]),
                row["co_reaction_count"], row["total_cellage_partners"], row["inducing_partners"],
                row["inhibiting_partners"],
                "|".join(f"{p['symbol']}({p['effect']})" for p in row["co_reaction_partners"]),
                "|".join(proc_names.get(pid, pid) for pid in row["processes"]),
            ])
    elif table == "switchpoint-reactions":
        writer.writerow([
            "reactome_event_id", "reaction_name", "diagram_id", "glyph_id",
            "induces_count", "inhibits_count", "biogrid_opposing_pairs",
            "inducing_genes", "inhibiting_genes", "unclear_genes", "genage_only_genes",
        ])
        for row in payload["switchpoint_reactions"]:
            writer.writerow([
                row["id"], row["name"], row["diagram"], row["glyph"],
                len(row["induces"]), len(row["inhibits"]), row["biogrid_opposing_pairs"],
                "|".join(row["induces"]), "|".join(row["inhibits"]),
                "|".join(row["unclear"]), "|".join(row["genage_only"]),
            ])
    else:  # process-bridges
        writer.writerow([
            "gene_a", "gene_b", "processes_a", "processes_b", "effect_a", "effect_b",
            "biogrid_relation_id", "biogrid_assays", "biogrid_papers",
        ])
        for row in payload["process_bridges"]:
            writer.writerow([
                row["genes"][0], row["genes"][1],
                "|".join(proc_names.get(pid, pid) for pid in row["processes"][0]),
                "|".join(proc_names.get(pid, pid) for pid in row["processes"][1]),
                row["effects"][0] or "", row["effects"][1] or "",
                row["relation_id"], row["assays"], row["papers"],
            ])
    return buf.getvalue()
