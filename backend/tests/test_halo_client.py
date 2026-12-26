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
    assert len(client.table("clinical-drugs")) == 653
    assert len(client.cross_source()["clinical_drugs"]) == 653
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

    bcl_st = client.stress_test("BCL2L1", action="inhibit")
    assert bcl_st["verdict"] == "high_risk"
    assert sum(bcl_st["counts"].values()) == 10
    by_chk = {c["id"]: c for c in bcl_st["checks"]}
    assert by_chk["single_cell_toxicity"]["status"] == "fail"
    assert by_chk["essentiality_constraint"]["status"] == "fail"
    assert by_chk["causal_genetics"]["status"] == "pass"

    il1r1_st = client.stress_test("IL1R1", action="inhibit")
    assert any(d["compound"] == "ANAKINRA" for d in il1r1_st["blueprint"]["recommended_repurposing_drugs"])

    assert cli_main(["--data-dir", str(out), "--json", "stress-test", "NGF"]) == 0
    ngf_json = json.loads(capsys.readouterr().out)
    assert any(c["id"] == "trial_failures" and c["status"] == "fail" and "NCT03285646" in c["headline"] for c in ngf_json["checks"])

    assert cli_main(["--data-dir", str(out), "stress-test", "MIF"]) == 0
    mif_out = capsys.readouterr().out
    assert "MIF (inhibit):" in mif_out and "Compartment warning:" in mif_out

    assert "ukb_pqtl_proteomics" in client.sources()
    assert "perturbseq_crispri" in client.sources()
    assert "tissue_aging_degs" in client.sources()
    assert "lincs_l1000_drugs" in client.sources()
    assert "drug_pharmacovigilance" in client.sources()
    assert len(client.table("ukb-pqtl-proteomics")) == 266
    assert len(client.table("perturbseq-crispri")) == 793
    assert len(client.table("tissue-aging-degs")) == 559
    assert len(client.table("lincs-l1000-drugs")) == 587
    assert len(client.table("drug-pharmacovigilance")) == 1117
    assert len(client.query_targets(pqtl="cis_pqtl")) == 178
    assert len(client.query_targets(perturbseq="rpe1_non_cancer")) == 235
    assert len(client.query_targets(perturbseq="sasp_suppressor")) == 9
    assert len(client.cross_source()["nia_itp_outcomes"]) == 54

    bal = client.organ_drug_balance(anchor="alpelisib", clinical_only=True, limit=5)
    assert bal["mode"] == "partner_balance"
    assert bal["anchor"]["lincs_name"] == "Alpelisib"
    assert len(bal["partners"]) >= 3
    assert any("muscle" in p["rescued_organs"] and not p["combined_aggravates"] for p in bal["partners"])

    assert cli_main(["--data-dir", str(out), "organ-balance", "--anchor", "dexamethasone", "--clinical-only", "--limit", "5"]) == 0
    bal_out = capsys.readouterr().out
    assert "Anchor: dexamethasone" in bal_out and "DOXYCYCLINE" in bal_out

    assert "sc_immune_clocks" in client.sources()
    assert len(client.table("sc-immune-clocks")) == 206
    reg = client.optimize_regimens(goal="whole_body", approved_only=True, limit=5)
    assert reg["total_clean_pairs"] >= 10
    assert len(reg["regimens"]) >= 3
    assert all(r["three_pillar_clean"] and not r["combined_aggravates"] for r in reg["regimens"])

    assert cli_main(["--data-dir", str(out), "regimens", "--goal", "brain_cns", "--limit", "3"]) == 0
    reg_out = capsys.readouterr().out
    assert "Optimal 2-drug clinical regimens [goal=brain_cns" in reg_out and "bbb_brain=yes" in reg_out

    assert "nonlinear_aging_waves" in client.sources()
    assert "centenarian_proteome" in client.sources()
    assert len(client.table("nonlinear-aging-waves")) == 668
    assert len(client.table("centenarian-proteome")) == 78
    assert len(client.query_targets(aging_wave="crest_60_only")) == 68
    assert len(client.query_targets(centenarian="youth_preserved")) == 22
    assert cli_main(["--data-dir", str(out), "risk-check", "IL1A"]) == 0
    il1a_out = capsys.readouterr().out
    assert "Nonlinear aging wave:" in il1a_out and "Centenarian proteome:" in il1a_out

    assert "chip_clonal_hematopoiesis" in client.sources()
    assert len(client.table("chip-clonal-hematopoiesis")) == 29
    assert len(client.query_targets(chip="somatic_driver")) == 16
    dsc = client.drug_scorecard("rapamycin")
    assert dsc["bbb_permeability"]["bbb_class"] == "BBB-"
    assert dsc["non_human_models"]["nia_itp"]["verdict"] == "positive"
    assert cli_main(["--data-dir", str(out), "drug", "rapamycin"]) == 0
    drug_out = capsys.readouterr().out
    assert "Rapamycin" in drug_out and "BBB- CNS-sparing" in drug_out
    assert cli_main(["--data-dir", str(out), "drug", "doxycycline", "--markdown"]) == 0
    drug_md = capsys.readouterr().out
    assert "# HALO Human Translational Drug Dossier:" in drug_md and "BBB- brain access barrier" in drug_md

    assert "drug_senolytic_ground_truth" in client.sources()
    assert "multi_ancestry_organ_clocks" in client.sources()
    assert len(client.table("drug-senolytic-ground-truth")) == 280
    assert len(client.table("multi-ancestry-organ-clocks")) == 284
    assert len(client.query_targets(plasma="multi_ancestry_clock")) == 29
    cmp = client.compare_drugs("rapamycin", "metformin")
    assert cmp["interaction_audit"]["interaction_risk"] == "high"
    assert cmp["combined_lincs_organs"]["organ_scores"]["muscle"] == -7
    assert cli_main(["--data-dir", str(out), "drug-compare", "dexamethasone", "doxycycline", "--markdown"]) == 0
    cmp_md = capsys.readouterr().out
    assert "# HALO Head-to-Head Human Drug Comparison:" in cmp_md

    assert "telomere_genetics" in client.sources()
    assert "muscle_single_cell_aging" in client.sources()
    assert len(client.table("telomere-genetics")) == 31
    assert len(client.table("muscle-single-cell-aging")) == 605
    assert len(client.query_targets(telomere="rare_lof")) == 8
    assert len(client.query_targets(muscle_sc="musc")) == 119
    assert cli_main(["--data-dir", str(out), "risk-check", "TERF1"]) == 0
    terf1_out = capsys.readouterr().out
    assert "Telomere length genetics:" in terf1_out

    assert "sasp_secretome_proteomics" in client.sources()
    assert "brain_vulnerable_neurons" in client.sources()
    assert len(client.table("sasp-secretome-proteomics")) == 241
    assert len(client.table("brain-vulnerable-neurons")) == 384
    assert len(client.query_targets(sasp_secretome="core_sasp")) == 44
    assert len(client.query_targets(brain_seaad="dual_depleted")) == 43
    fr = client.discovery_frontier(min_lines=3, max_fails=0)
    assert fr["summary"]["repurpose_total"] == 7 and fr["summary"]["novel_total"] >= 19
    assert cli_main(["--data-dir", str(out), "frontier", "--markdown"]) == 0
    fr_md = capsys.readouterr().out
    assert "# HALO Human Aging Discovery Frontier Brief" in fr_md

    assert "heart_single_cell_aging" in client.sources()
    assert "adipose_single_cell_aging" in client.sources()
    assert "skin_single_cell_aging" in client.sources()
    assert len(client.table("heart-single-cell-aging")) == 238
    assert len(client.table("adipose-single-cell-aging")) == 191
    assert len(client.table("skin-single-cell-aging")) == 137
    assert len(client.query_targets(organ_sc="pan_organ_4plus")) == 81

    assert "gene_dna_architecture" in client.sources()
    assert "gene_exon_loci" in client.sources()
    assert "dna_variants_and_cpgs" in client.sources()
    assert "dna_regulatory_ccres" in client.sources()
    assert "dna_guide_designs" in client.sources()
    assert "pan_tissue_somatic_clones" in client.sources()
    assert "mtdna_genetics" in client.sources()
    assert "somatic_tissue_mutations" in client.sources()
    assert "mammal_somatic_rates" in client.sources()
    assert "transient_reprogramming" in client.sources()
    assert "mammal_longevity_evolution" in client.sources()
    assert len(client.table("gene-dna-architecture")) == 1060
    assert len(client.table("gene-exon-loci")) == 1060
    assert len(client.table("dna-variants-and-cpgs")) == 4938
    assert len(client.table("dna-regulatory-ccres")) == 23906
    assert len(client.table("dna-guide-designs")) == 4403
    assert len(client.table("pan-tissue-somatic-clones")) == 122
    assert len(client.table("mtdna-genetics")) == 65
    assert len(client.table("somatic-tissue-mutations")) == 29
    assert len(client.table("mammal-somatic-rates")) == 15
    assert len(client.table("transient-reprogramming")) == 128
    assert len(client.table("mammal-longevity-evolution")) == 146
    assert len(client.table("genomic-regimes")) == 1060
    assert len(client.table("dna-epigenetic-guides")) == 1787
    assert len(client.table("dna-tf-motifs")) == 10721
    assert len(client.table("dna-3d-enhancer-links")) == 6372
    assert len(client.table("dna-organ-enhancer-guides")) == 1457
    assert len(client.table("dna-causal-cpg-clocks")) == 2390
    assert len(client.table("dna-crispri-enhancers")) == 2038
    assert len(client.table("human-aging-splicing")) == 434
    assert "genomic_regimes" in client.sources()
    assert "dna_epigenetic_guides" in client.sources()
    assert "dna_tf_motifs" in client.sources()
    assert "dna_3d_enhancer_links" in client.sources()
    assert "dna_organ_enhancer_guides" in client.sources()
    assert "dna_causal_cpg_clocks" in client.sources()
    assert "dna_crispri_enhancers" in client.sources()
    assert "human_aging_splicing" in client.sources()
    regimes = [p["genomic_regime"]["regime"] for p in client.cross_source()["gene_profiles"].values()]
    assert regimes.count("safe_editable") == 381
    assert regimes.count("locked_clonal") == 139
    assert regimes.count("essential_hub") == 289
    assert regimes.count("peripheral") == 251
    assert len(client.query_targets(dna_layer="consensus_reprog")) == 27
    dp = client.dna_planner(progeroid_only=True, limit=10)
    assert dp["total"] == 35 and {"LMNA", "WRN"} <= {r["symbol"] for r in dp["rows"]}
    dp_som = client.dna_planner(somatic_tissue="multi_tissue", limit=50)
    assert dp_som["total"] == 30 and {"ARID1A", "PPM1D", "TP53"} <= {r["symbol"] for r in dp_som["rows"]}
    loc = client.dna_locus("LMNA")
    assert loc["exon_count"] == 12 and loc["sites"][0]["id"] == "ClinVar:14500"
    assert loc["sites"][0]["guide"]["spacer"] == "GGTCCACCCACCTGGGCTCC"
    assert len(loc["ccres"]) >= 10
    assert len(loc.get("epigenetic_guides") or []) >= 1
    assert len(loc.get("tf_motifs") or []) >= 1
    assert len(loc.get("enhancer_links_3d") or []) >= 1
    foxo3_loc = client.dna_locus("FOXO3")
    assert any(e.get("guide", {}).get("oligo_fwd", "").startswith("CACC") for e in (foxo3_loc.get("enhancer_links_3d") or []))
    atg5_loc = client.dna_locus("ATG5")
    assert any(c.get("dam") is not None and c.get("spacer") for c in (atg5_loc.get("causal_cpgs") or []))
    assert cli_main(["--data-dir", str(out), "dna", "--progeroid-only", "--markdown"]) == 0
    dna_out = capsys.readouterr().out
    assert "# HALO DNA & Genome Report" in dna_out
