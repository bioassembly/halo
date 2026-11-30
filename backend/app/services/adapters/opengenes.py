"""Represent an Open Genes entry as a catalogue record."""
from backend.app.services.adapters.base import gene_memberships, read_tsv, stage_candidates

SOURCE = "opengenes"


def rows_to_candidates(rows):
    return gene_memberships(rows, "Open Genes", "https://open-genes.com/")


def run(actor="adapter"):
    rows = read_tsv(SOURCE)
    result = stage_candidates(rows_to_candidates(rows or []), SOURCE, actor)
    return {**result, "origin": "inbox" if rows is not None else "unavailable"}
