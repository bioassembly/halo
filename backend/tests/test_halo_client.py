"""Tests for the zero-dependency halo_aging Python client, CLI and pyproject.toml metadata."""
from __future__ import annotations

import json
import tomllib
from pathlib import Path

from backend.app.services.pages_snapshot import write_snapshot
from halo_aging import HaloClient, __version__
from halo_aging.cli import main as cli_main

ROOT = Path(__file__).resolve().parents[2]


def test_pyproject_metadata_matches_version():
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert data["project"]["name"] == "halo-aging"
    assert data["project"]["dependencies"] == []
    assert data["project"]["scripts"]["halo-aging"] == "halo_aging.cli:main"
    assert data["project"]["scripts"]["halo-mcp"] == "backend.app.services.mcp:serve_stdio"
    assert __version__ == (ROOT / "VERSION").read_text(encoding="utf-8").strip()


def test_halo_client_and_cli_against_snapshot(tmp_path, capsys):
    out = tmp_path / "data"
    write_snapshot(out)
    client = HaloClient(out)

    assert len(client.cross_source()["gene_profiles"]) == 1060
    assert "human_aging_transcriptomics" in client.sources()
    assert "epigenetic_methylation" in client.sources()
    assert len(client.table("human-aging-transcriptomics")) == 635
    assert len(client.table("epigenetic-methylation")) == 453
    assert len(client.query_targets(methylation="mortality_ewas")) == 55
    assert len(client.query_targets(methylation="horvath_clock")) == 23

    mif = client.gene("MIF")
    assert mif is not None
    assert mif["structure"]["structural_class"] == "well_ordered"
    assert mif["aging_transcriptomics"]["plasma_mrna_concordance"] == "discordant"

    stage9 = client.query_targets(
        non_oncology_only=True,
        non_essential_only=True,
        zero_safety_flags=True,
        plasma_aligned=True,
        no_trial_failures=True,
        structure="well_ordered",
    )
    assert [g["symbol"] for g in stage9] == ["MIF", "IL1R1", "TLR2", "AKR1B1", "PLA2G2A"]

    discordant = client.query_targets(transcriptomics="plasma_discordant")
    assert len(discordant) == 23

    assert cli_main(["--data-dir", str(out), "--json", "summary"]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["genes"] == 1060

    assert cli_main(["--data-dir", str(out), "--json", "gene", "MIF"]) == 0
    gene_json = json.loads(capsys.readouterr().out)
    assert gene_json["symbol"] == "MIF"

    assert cli_main(["--data-dir", str(out), "query", "--has-gendr", "--limit", "5"]) == 0
    assert "Matched 36 HALO targets" in capsys.readouterr().out
