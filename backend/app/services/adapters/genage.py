"""Additional local GenAge records go through curator review."""
from backend.app.services.adapters.base import gene_memberships, read_tsv, stage_candidates
from backend.app.services.seed_loader import GENAGE_CATALOG

SOURCE = "genage"


def rows_to_candidates(rows):
    return gene_memberships(rows, GENAGE_CATALOG, "https://genomics.senescence.info/genes/human.html")


def run(actor="adapter"):
    rows = read_tsv(SOURCE)
    result = stage_candidates(rows_to_candidates(rows or []), SOURCE, actor)
    return {**result, "origin": "inbox" if rows is not None else "unavailable"}
