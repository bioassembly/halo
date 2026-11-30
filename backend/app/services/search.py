"""Look up evidence by gene identity or a supported structured question."""
from __future__ import annotations

import re

from backend.app.services.normalizer import entity_aliases, resolve_entity


def nl_to_filters(q: str) -> dict:
    s = q.lower()
    f: dict = {"q": q}
    if re.search(r"\b(?:mice|mouse|mus musculus)\b", s):
        f["species"] = "Mus musculus"
    elif re.search(r"\b(?:human|humans|homo sapiens)\b", s):
        f["species"] = "Homo sapiens"
    if re.search(r"\b(?:not|without|excluding|except)\b", s):
        f["mode"] = "unsupported"
    elif "mtor" in s and "senescence" in s and "compound" in s:
        f.update({"mode": "mtor_senescence", "gene": "MTOR", "hallmark": "HALO:000008"})
    elif "senescence" in s and "gene" in s and ("inhibit" in s or "induc" in s):
        match = re.fullmatch(
            r"(?:(?:show|find|list|which|what) )?(?:all )?genes (?:that |which )?(inhibit|induce) "
            r"(?:cellular |cell )?senescence(?: in (?:mice|humans?|human cells|mouse cells))?[?.!]?", s.strip())
        if match:
            f.update(mode="senescence_genes", effect="Inhibits" if match[1] == "inhibit" else "Induces")
        else:
            f["mode"] = "unsupported"
    elif "senescence" in s and ("compound" in s or "drug" in s) and ("inhibit" in s or "reduc" in s):
        f.update({"mode": "senescence_inhibitors", "hallmark": "HALO:000008",
                   "rel": ["INHIBITS", "REDUCES"], "human_only": "human" in s})
    elif "mitochondrial" in s and "inflammation" in s:
        f.update({"mode": "bridge_genes", "hallmarks": ["HALO:000007", "HALO:000011"]})
    elif "biomarker" in s and ("epigenetic" in s or "age acceleration" in s):
        f.update({"mode": "epigenetic_biomarkers", "hallmark": "HALO:000003"})
    elif "healthspan" in s and ("trial" in s or "human" in s):
        f.update({"mode": "healthspan_with_trials", "organism": "Mus musculus"})
    elif "proteostasis" in s and ("macroautophagy" in s or "autophagy" in s):
        f.update({"mode": "pathway_bridge", "hallmarks": ["HALO:000004", "HALO:000005"]})
    else:
        f.update({"mode": "keyword"})
    return f

def matches_entity(entity, query):
    q = query.casefold().strip()
    fields = [entity["label"], entity["id"], entity.get("name", ""), *entity.get("aliases", ()),
              *(str(v) for v in entity.get("ids", {}).values())]
    return any(q in value.casefold() for value in fields) or (
        resolve_entity(q, entity["type"])["canonical"].casefold() == entity["label"].casefold())


def search_rows(filters, entities, relations):
    mode = filters["mode"]
    if mode == "unsupported":
        return []
    if mode != "healthspan_with_trials" and filters.get("species"):
        relations = [r for r in relations if any(e.get("species") == filters["species"] for e in r["evidence"])]
    if mode == "keyword":
        query = re.sub(r"^(?:what is known about|show records for|find evidence for|tell me about)\s+",
                       "", filters["q"], flags=re.I).strip().rstrip("?")
        q = query.casefold()

        def exact(term):
            return {eid for eid, e in entities.items() if term in
                    {e["label"].casefold(), eid.casefold(), *(str(v).casefold() for v in e.get("ids", {}).values()),
                     *(a.casefold() for a in e.get("aliases", [])),
                     *(a.casefold() for a in entity_aliases(e["label"], e["type"]))}}

        matched = exact(q)
        if not matched and "+" in q:
            a, b = (exact(term.strip()) for term in q.split("+", 1))
            return [r for r in relations if (r["from"] in a and r["to"] in b)
                    or (r["from"] in b and r["to"] in a)]
        if not matched:
            matched = {eid for eid, e in entities.items() if matches_entity(e, query)}
        return [r for r in relations if r["from"] in matched or r["to"] in matched]

    def hallmark(eid):
        return entities[eid].get("halo_id")

    if mode == "senescence_genes":
        return [r for r in relations if hallmark(r["to"]) == "HALO:000008"
                and entities[r["from"]]["type"] == "Gene"
                and any(e.get("reported_effect") == filters["effect"] for e in r["evidence"])]
    if mode == "senescence_inhibitors":
        return [r for r in relations if r["type"] in filters["rel"]
                and entities[r["from"]]["type"] in ("Compound", "Drug", "Intervention")
                and hallmark(r["to"]) == filters["hallmark"]
                and (not filters["human_only"] or any(
                    e.get("species") == "Homo sapiens" for e in r["evidence"]))]
    if mode == "epigenetic_biomarkers":
        return [r for r in relations if r["type"] == "BIOMARKER_FOR"
                and hallmark(r["to"]) == filters["hallmark"]]
    if mode in ("bridge_genes", "pathway_bridge"):
        kind = "Gene" if mode == "bridge_genes" else "Pathway"
        links = {}
        for r in relations:
            for a, b in ((r["from"], r["to"]), (r["to"], r["from"])):
                if entities[a]["type"] == kind and hallmark(b) in filters["hallmarks"]:
                    links.setdefault(a, {}).setdefault(hallmark(b), []).append(r)
        return [r for groups in links.values() if len(groups) == 2
                for group in groups.values() for r in group]
    if mode == "mtor_senescence":
        first = [r for r in relations if r["type"] in ("INHIBITS", "TARGETS")
                 and r["to"] == "gene:mtor" and entities[r["from"]]["type"] == "Compound"]
        second = [r for r in relations if hallmark(r["to"]) == filters["hallmark"]]
    else:  # model lifespan or healthspan result plus a human trial for the same intervention
        first = [r for r in relations if r["type"] in ("EXTENDS_LIFESPAN_IN", "IMPROVES_HEALTHSPAN_IN")
                 and entities[r["to"]]["label"] == filters["organism"]]
        second = [r for r in relations if r["type"] == "TESTED_IN" and entities[r["to"]]["type"] == "Trial"
                  and any(e.get("species") == "Homo sapiens" for e in r["evidence"])]
    common = {r["from"] for r in first} & {r["from"] for r in second}
    return [r for r in first + second if r["from"] in common]


def build_answer_card(rows, entities, max_edges=5):
    bullets = []
    for r in rows[:max_edges]:
        first = r["evidence"][0]
        a, b = entities[r["from"]]["label"], entities[r["to"]]["label"]
        fallback = (f"{a} and {b}: physical interaction evidence in BioGRID"
                    if r["extraction_method"] == "biogrid_release" else f"{a} {r['type']} {b}")
        bullets.append({
            "text": first.get("summary") or fallback,
            "edge": r["id"], "from_id": r["from"], "from_label": entities[r["from"]]["label"],
            "pmid": first.get("pmid"), "doi": first.get("doi"),
            "url": first.get("url"), "source": first["source"], "curator_status": r["curator_status"],
            "species": sorted({e.get("species", "unknown") for e in r["evidence"]}),
        })
    return {"bullets": bullets, "cited_edges": [b["edge"] for b in bullets]}
