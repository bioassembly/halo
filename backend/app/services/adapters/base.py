"""Stage evidence from local exports for review in a single SQLite transaction."""
import csv
from pathlib import Path

from backend.app.core import persistence
from backend.app.core.store import insert_relation, log_event, put_entity, record_id
from backend.app.services.validation import validate_relation

INBOX = Path(__file__).resolve().parents[4] / "data/inbox"


def read_tsv(source: str) -> list[dict] | None:
    path = INBOX / f"{source}.tsv"
    if not path.exists():
        return None
    with path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"{path.name} is missing a header")
        prefix = {"genage": {"symbol", "gene"}, "opengenes": {"symbol", "gene"},
                  "drugage": {"compound", "drug"}}[source]
        reader.fieldnames = [field.strip().lower() for field in reader.fieldnames]
        if not prefix.intersection(reader.fieldnames) or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Invalid {source} TSV header")
        rows = []
        for row in reader:
            if None in row or None in row.values() or not any((row.get(k) or "").strip() for k in prefix):
                raise ValueError(f"Invalid {path.name} row {reader.line_num}")
            rows.append({k: v.strip() for k, v in row.items()})
        return rows


def stage_candidates(candidates, source, actor="adapter"):
    staged, duplicates, errors = 0, 0, []
    with persistence.transaction(write=True) as conn:
        for c in candidates:
            violations = validate_relation(c["from_label"], c["to_label"], c["rel"], c["confidence"],
                                           c["evidence"], c["from_type"], c["to_type"])
            if violations:
                errors.append({"candidate": c["from_label"], "violations": violations})
                continue
            subject = put_entity(conn, c["from_label"], c["from_type"], c.get("from_ids"))
            obj = put_entity(conn, c["to_label"], c["to_type"])
            rid = record_id(source, c)
            if insert_relation(conn, rid, subject, obj, c["rel"], c["confidence"], c["evidence"],
                               "pending", f"adapter:{source}"):
                staged += 1
            else:
                duplicates += 1
        log_event(conn, actor, f"adapter_stage:{source}",
                  {"staged": staged, "duplicates": duplicates, "rejected": len(errors)})
    return {"source": source, "staged": staged, "duplicates": duplicates,
            "rejected": len(errors), "errors": errors[:20]}


def gene_memberships(rows, title, default_url):
    candidates = []
    for row in rows:
        symbol = (row.get("symbol") or row.get("gene") or "").strip()
        if not symbol:
            continue
        # This inbox accepts human gene catalogues. Keep other organisms out of the human ID space.
        if (row.get("organism") or "Homo sapiens").casefold() not in ("homo sapiens", "human"):
            raise ValueError(f"{title} expects human gene records")
        entrez = row.get("entrez")
        if entrez and not entrez.isdecimal():
            raise ValueError(f"Invalid NCBI Gene ID for {symbol}")
        candidates.append({
            "from_ids": {"entrez": entrez, "taxon": "9606"} if entrez else {"taxon": "9606"},
            "from_label": symbol, "from_type": "Gene", "to_label": title, "to_type": "EvidenceSource",
            "rel": "LISTED_IN", "confidence": 0.45,
            "evidence": [{"source": title, "url": row.get("url") or default_url, "study_type": "curated_db",
                          "species": "N/A (catalogue membership)", "summary": f"{title} lists {symbol}.",
                          "source_annotation": row.get("function") or row.get("effect") or ""}],
        })
    return candidates
