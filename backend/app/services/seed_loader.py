"""Load the pinned public datasets and the original, unreviewed HALO seed."""
from collections import defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.parse import urlencode

ROOT = Path(__file__).resolve().parents[3]
SOURCES = ROOT / "data/sources"
GENAGE_CATALOG = "GenAge human genes"


def source_rows(meta, delimiter):
    raw = (SOURCES / meta["file"]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != meta["sha256"]:
        raise ValueError(f"Checksum mismatch for {meta['file']}")
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter=delimiter))
    if len(rows) != meta["rows"]:
        raise ValueError(f"Unexpected row count for {meta['file']}")
    return rows


def source_manifest():
    return json.loads((SOURCES / "manifest.json").read_text())


def load_interactions(conn, meta, genes):
    from backend.app.core.store import insert_relation

    pairs = defaultdict(list)
    for row in source_rows(meta, "\t"):
        a, b = sorted((row["entrez_a"], row["entrez_b"]), key=int)
        if a == b or a not in genes or b not in genes:
            raise ValueError(f"Unexpected BioGRID participants in record {row['id']}")
        pairs[a, b].append({
            "source": f"BioGRID {meta['build']}", "source_id": row["id"],
            "pmid": row["publication"].removeprefix("PUBMED:"), "species": "Homo sapiens",
            "study_type": "curated_db", "experimental_method": row["method"],
            "throughput": row["throughput"], "publication_author": row["author"],
            "source_database": row["source_database"],
            "source_participants": [row["symbol_a"], row["symbol_b"]],
        })
    for (a, b), evidence in sorted(pairs.items()):
        insert_relation(conn, f"biogrid-{a}-{b}", genes[a], genes[b], "INTERACTS_WITH", None, evidence,
                        "source_curated", "biogrid_release", symmetric=True)


def populate(conn):
    from backend.app.core.store import insert_relation, put_entity, record_id
    manifest = source_manifest()
    seed = ROOT / "data/seed"
    for h in json.loads((seed / "hallmarks.json").read_text())["hallmarks"]:
        put_entity(conn, h["label"], "Hallmark", {"halo_id": h["halo_id"]}, listed=True,
                   halo_id=h["halo_id"], evidence=h["evidence"])

    genage = manifest["genage"]
    catalog = put_entity(conn, GENAGE_CATALOG, "EvidenceSource", listed=True, source=genage)
    symbols, genes = {}, {}
    for row in source_rows(genage, ","):
        accession, symbol, entrez = row["GenAge ID"], row["symbol"], row["entrez gene id"]
        symbols[entrez] = symbol
        ids = {"entrez": entrez, "genage": accession, "uniprot_entry": row["uniprot"], "taxon": "9606"}
        gene = genes[entrez] = put_entity(conn, symbol, "Gene", ids, listed=True, name=row["name"])
        evidence = {"source": f"HAGR GenAge build {genage['build']}", "study_type": "curated_db",
                    "species": "N/A (catalogue membership)", "inclusion_basis": row["why"],
                    "url": "https://genomics.senescence.info/genes/entry.php?" + urlencode({"hgnc": symbol}),
                    "summary": f"GenAge lists {symbol}. Inclusion categories: {row['why']}."}
        insert_relation(conn, f"genage-{genage['build']}-{accession}", gene, catalog, "LISTED_IN",
                        None, [evidence], "source_curated", "genage_release")

    cellage = manifest["cellage"]
    hallmark = put_entity(conn, "Cellular senescence", "Hallmark", listed=True)
    for row in source_rows(cellage, "\t"):
        entrez, symbol = row["Entrez ID"], row["Gene symbol"]
        label = symbols.get(entrez, symbol)
        aliases = {"aliases": [symbol]} if label != symbol else {}
        gene = genes[entrez] = put_entity(conn, label, "Gene", {"entrez": entrez, "taxon": "9606"},
                                         listed=True, name=row["Gene name"], **aliases)
        evidence = {"source": f"HAGR CellAge build {cellage['build']}", "url": cellage["url"],
                    "pmid": row["Reference"], "species": "Homo sapiens", "study_type": "in_vitro",
                    "source_symbol": symbol, "reported_effect": row["Senescence Effect"],
                    "senescence_type": row["Type of senescence"], "cancer_cell": row["Cancer Cell"],
                    "summary": f"CellAge records the effect of {symbol} as "
                               f"'{row['Senescence Effect']}' in the cited human cell study."}
        insert_relation(conn, record_id(f"cellage-{cellage['build']}", row), gene, hallmark,
                        "ASSOCIATED_WITH", None, [evidence], "source_curated", "cellage_release")

    load_interactions(conn, manifest["biogrid"], genes)

    for filename in ("triples.json", "triples_round2.json"):
        for row in json.loads((seed / filename).read_text())["triples"]:
            endpoints = []
            for end in (row["from"], row["to"]):
                ids = {k: v for k, v in end.items() if k not in {"label", "type"}}
                endpoints.append(put_entity(conn, end["label"], end["type"], ids))
            # Legacy 'quote' fields include paraphrases. Preserve the text as a draft summary.
            evidence = [{("summary" if k == "quote" else k): v for k, v in e.items()} for e in row["evidence"]]
            insert_relation(conn, record_id("seed", row), *endpoints, row["rel"], row["confidence"],
                            evidence, "pending", row["extraction_method"])


if __name__ == "__main__":
    import sqlite3
    import sys
    from contextlib import closing

    # Support the original file-path invocation as well as python -m.
    if not __package__:
        sys.path.insert(0, str(ROOT))
    from backend.app.core.persistence import SCHEMA

    with closing(sqlite3.connect(":memory:")) as conn:
        conn.execute("PRAGMA foreign_keys = ON")
        conn.executescript(SCHEMA)
        populate(conn)
        counts = dict(conn.execute("SELECT status,count(*) FROM graph_relations GROUP BY status"))
    print(f"Validated {counts['source_curated']} source records and {counts['pending']} pending proposals.")
