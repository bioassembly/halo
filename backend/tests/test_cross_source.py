"""Verify cross-source scientific joins, TSV exports, /api/v1/compare and stdio MCP."""
import csv
import io
import json
import subprocess
import sys

from fastapi.testclient import TestClient

from backend.app.main import app
from backend.app.services.cross_source import CROSS_SOURCE_TABLES
from backend.app.services.pages_snapshot import write_snapshot
from backend.app.services.seed_loader import ROOT

client = TestClient(app)


def test_cross_source_index_counts_and_scientific_invariants():
    data = client.get("/api/v1/export/cross-source").json()
    assert len(data["processes"]) == 14
    assert len(data["gene_profiles"]) == 1060

    pairs = data["reaction_pairs"]
    assert len(pairs) == 460
    opposing = [row for row in pairs if row["category"] == "opposing"]
    concordant = [row for row in pairs if row["category"] == "concordant"]
    genage_gap = [row for row in pairs if row["category"] == "genage_gap"]
    assert len(opposing) == 116
    assert len(concordant) == 157
    assert len(genage_gap) == 126
    assert sum(row["context_match"] == "both_non_cancer" for row in opposing) == 26
    assert sum(row["context_match"] == "both_cancer" for row in opposing) == 26
    assert sum(row["context_match"] == "mixed" for row in opposing) == 64

    mtor_rptor = next(row for row in opposing if row["genes"] == ["MTOR", "RPTOR"])
    assert mtor_rptor["effects"] == ["Inhibits", "Induces"]
    assert mtor_rptor["context_match"] == "both_non_cancer"
    assert mtor_rptor["reaction_count"] == 15
    assert all(ev in data["reactions"] for ev in mtor_rptor["shared_reactions"])
    assert data["reactions"]["R-HSA-165692"]["catalysts"]
    assert data["reactions"]["R-HSA-165692"]["inhibitors"]

    overview = client.get("/api/v1/export/map").json()
    biogrid_links = [r for r in overview["relations"] if r["extraction_method"] == "biogrid_release"]
    assert len(biogrid_links) == 6932
    assert sum(r["assay_kind"] == "biochemical" for r in biogrid_links) == 1102
    assert sum(r["assay_kind"] == "direct" for r in biogrid_links) == 2559
    assert sum(r["assay_kind"] == "complex" for r in biogrid_links) == 3271
    cellage_links = [r for r in overview["relations"] if r["extraction_method"] == "cellage_release"]
    assert all(r.get("effect") in ("Induces", "Inhibits", "Unclear") for r in cellage_links)
    genage_links = [r for r in overview["relations"] if r["extraction_method"] == "genage_release"]
    assert all(r.get("basis") for r in genage_links)

    gaps = data["gap_candidates"]
    assert len(gaps) == 44
    assert [row["symbol"] for row in gaps[:3]] == ["RPA1", "BLM", "H2AFX"]
    assert all(data["gene_profiles"][row["entrez"]]["cellage_effect"] is None for row in gaps)
    assert all(data["gene_profiles"][row["entrez"]]["genage_basis"] for row in gaps)

    switchpoints = data["switchpoint_reactions"]
    assert len(switchpoints) == 296
    assert all(row["induces"] and row["inhibits"] for row in switchpoints)

    bridges = data["process_bridges"]
    assert len(bridges) == 1111
    assert all(not (set(row["processes"][0]) & set(row["processes"][1])) for row in bridges)
    bcl2_becn1 = next(row for row in bridges if row["genes"] == ["BCL2", "BECN1"])
    assert bcl2_becn1["papers"] == 45

    causal = data["causal_interactions"]
    assert len(causal) == 2545
    assert sum(row["polarity"] == "activates" for row in causal) == 1459
    assert sum(row["polarity"] == "inhibits" for row in causal) == 1011
    assert sum(row["in_biogrid"] for row in causal) == 953
    mtor_4ebp1 = next(row for row in causal if row["from"] == "MTOR" and row["to"] == "EIF4EBP1")
    assert mtor_4ebp1["polarity"] == "inhibits"
    assert "phosphorylation" in mtor_4ebp1["mechanisms"]
    assert "Thr70" in mtor_4ebp1["residues"]
    assert mtor_4ebp1["in_biogrid"] is True

    chemicals = data["chemical_modulators"]
    assert len(chemicals) == 325
    assert sum(row["drugage"] is not None for row in chemicals) == 16
    siro_mtor = next(row for row in chemicals if row["compound"].lower() == "sirolimus" and row["gene"] == "MTOR")
    assert siro_mtor["polarity"] == "inhibits"
    assert siro_mtor["drugage"]["name"] == "Rapamycin"
    assert siro_mtor["drugage"]["significant_increases"] > 0

    profiles = data["gene_profiles"]
    assert sum(p["longevitymap"] is not None for p in profiles.values()) == 182
    assert sum(bool(p["longevitymap"] and p["longevitymap"]["significant"] > 0) for p in profiles.values()) == 86
    assert sum(p["expression_signature"] is not None for p in profiles.values()) == 190
    assert profiles["7157"]["longevitymap"]["significant"] == 22  # TP53
    assert profiles["641"]["expression_signature"]["direction"] == "underexpressed"  # BLM


def test_cross_source_tsv_endpoints_and_pages_snapshot(tmp_path):
    expected_rows = {
        "opposing-reaction-pairs": 116,
        "senescence-gap-candidates": 44,
        "switchpoint-reactions": 296,
        "process-bridges": 1111,
        "causal-interactions": 2545,
        "chemical-modulators": 325,
        "target-profiles": 1060,
        "feedback-loops": 225,
        "causal-paradoxes": 784,
        "clinical-tractability": 1060,
        "senmayo-sasp": 125,
        "age-disease-proxies": 1155,
        "compound-hallmark-screen": 226,
        "mouse-knockouts": 891,
        "tissue-expression": 1058,
        "clinical-indications": 255,
        "plasma-biomarkers": 438,
        "clinical-trials": 124,
        "causal-aging-genetics": 120,
        "nia-itp-outcomes": 54,
        "drug-moa": 255,
        "single-cell-expression": 1058,
        "structural-druggability": 1057,
        "gendr-dietary-restriction": 36,
        "human-aging-transcriptomics": 635,
        "epigenetic-methylation": 453,
        "clinical-drugs": 653,
        "ukb-pqtl-proteomics": 266,
        "perturbseq-crispri": 793,
        "tissue-aging-degs": 559,
        "lincs-l1000-drugs": 587,
        "drug-pharmacovigilance": 1117,
        "metamex-exercise": 1052,
        "mptr-reprogramming": 254,
        "senepy-single-cell": 876,
        "drug-bbb-permeability": 285,
        "sc-immune-clocks": 206,
        "nonlinear-aging-waves": 668,
        "centenarian-proteome": 78,
        "chip-clonal-hematopoiesis": 29,
        "drug-senolytic-ground-truth": 280,
        "multi-ancestry-organ-clocks": 284,
        "telomere-genetics": 31,
        "muscle-single-cell-aging": 605,
        "sasp-secretome-proteomics": 241,
        "brain-vulnerable-neurons": 384,
        "heart-single-cell-aging": 238,
        "adipose-single-cell-aging": 191,
        "skin-single-cell-aging": 137,
        "gene-dna-architecture": 1060,
        "gene-exon-loci": 1060,
        "dna-variants-and-cpgs": 4938,
        "dna-regulatory-ccres": 23906,
        "dna-guide-designs": 4403,
        "mtdna-genetics": 65,
        "somatic-tissue-mutations": 29,
        "pan-tissue-somatic-clones": 122,
        "mammal-somatic-rates": 15,
        "transient-reprogramming": 128,
        "mammal-longevity-evolution": 146,
        "genomic-regimes": 1060,
        "dna-epigenetic-guides": 1787,
        "dna-tf-motifs": 10721,
        "dna-3d-enhancer-links": 6372,
        "dna-organ-enhancer-guides": 1457,
        "dna-causal-cpg-clocks": 2390,
        "dna-crispri-enhancers": 2038,
        "human-aging-splicing": 434,
    }
    for table, count in expected_rows.items():
        resp = client.get(f"/api/v1/export/cross-source/{table}.tsv")
        assert resp.status_code == 200
        rows = list(csv.DictReader(io.StringIO(resp.text), delimiter="\t"))
        assert len(rows) == count
    assert client.get("/api/v1/export/cross-source/not-a-table.tsv").status_code == 404

    output = tmp_path / "pages"
    write_snapshot(output)
    assert (output / "cross-source.json").is_file()
    crate_path = output / "ro-crate-metadata.json"
    assert crate_path.is_file()
    crate = json.loads(crate_path.read_text(encoding="utf-8"))
    assert crate["@context"] == "https://w3id.org/ro/crate/1.1/context"
    file_ids = {node["@id"] for node in crate["@graph"] if node.get("@type") == "File"}
    assert {"halo.json", "cross-source.json", "dna-loci.json", "age-disease-proxies.tsv", "senmayo-sasp.tsv", "mouse-knockouts.tsv", "tissue-expression.tsv", "plasma-biomarkers.tsv", "clinical-trials.tsv", "causal-aging-genetics.tsv", "clinical-drugs.tsv"} <= file_ids
    for table in CROSS_SOURCE_TABLES:
        assert (output / f"{table}.tsv").is_file()
        rows = list(csv.DictReader((output / f"{table}.tsv").open(encoding="utf-8"), delimiter="\t"))
        assert len(rows) == expected_rows[table]


def test_compare_api_returns_full_multi_layer_report():
    resp = client.get("/api/v1/compare", params={"a": "FRAP1", "b": "RPTOR"})
    assert resp.status_code == 200
    report = resp.json()
    assert [g["symbol"] for g in report["genes"]] == ["MTOR", "RPTOR"]
    assert report["genes"][0]["genage"]["inclusion_basis"]
    assert report["genes"][1]["genage"] is None
    assert report["senescence_alignment"]["category"] == "opposing"
    assert report["senescence_alignment"]["context_match"] == "both_non_cancer"
    assert report["physical_association"]["low_throughput_assays"] > 0
    assert "Affinity Capture-Western" in report["physical_association"]["assay_methods"]
    assert len(report["mutual_physical_partners"]) == 11
    assert len(report["shared_reactions"]) == 15

    consec = client.get("/api/v1/compare", params={"a": "RUVBL2", "b": "CDK2"}).json()
    assert any(
        step["participant"] == "Telomerase RNP"
        and step["from_reaction"] == "R-HSA-164616"
        and step["to_reaction"] == "R-HSA-163096"
        for step in consec["consecutive_reactions"]
    )

    bridge = client.get("/api/v1/compare", params={"a": "BCL2", "b": "BECN1"}).json()
    assert bridge["process_membership"]["distinct_bridge"] is True
    assert any(edge["from"] == "BCL2" and edge["to"] == "BECN1" and edge["polarity"] == "inhibits"
               for edge in bridge["causal_interactions"])

    atm_cdk2 = client.get("/api/v1/compare", params={"a": "ATM", "b": "CDK2"}).json()
    assert atm_cdk2["causal_paths"]["a_to_b"]
    assert any(
        path["nodes"] == ["ATM", "CDKN1B", "CDK2"] and path["net_effect"] == "inhibits"
        for path in atm_cdk2["causal_paths"]["a_to_b"]
    )
    mtor_4ebp1 = client.get("/api/v1/compare", params={"a": "MTOR", "b": "EIF4EBP1"}).json()
    assert any(c["compound"].lower() == "sirolimus" and c["drugage"]["name"] == "Rapamycin"
               for c in mtor_4ebp1["chemical_modulators"])

    assert client.get("/api/v1/compare", params={"a": "FRAP1", "b": "MTOR"}).status_code == 422
    assert client.get("/api/v1/compare", params={"a": "MTOR", "b": "no-such-gene"}).status_code == 404


def test_enrich_api_computes_exact_senescence_pathway_and_subnetwork_enrichment():
    resp = client.post("/api/v1/enrich", json={
        "genes": ["TP53", "CDKN1A", "ATM", "CHEK2", "MDM2", "RB1", "CDK2", "NOTAGENE"],
    })
    assert resp.status_code == 200
    data = resp.json()
    assert data["background"]["universe_size"] == 1060
    assert data["matched_count"] == 7
    assert data["unmatched_terms"] == ["NOTAGENE"]
    top_proc = data["process_enrichment"][0]
    assert top_proc["overlap"] >= 6 and top_proc["fdr"] < 0.001
    assert len(data["internal_causal_edges"]) >= 10
    assert len(data["internal_physical_pairs"]) >= 10
    assert len(data["chemical_modulators"]) > 0
    assert client.post("/api/v1/enrich", json={"genes": []}).status_code == 422


def test_targets_api_filters_across_seven_source_layers():
    resp = client.get("/api/v1/targets", params={
        "longevitymap": "significant",
        "non_cancer_only": "true",
        "has_chemical": "true",
    })
    assert resp.status_code == 200
    data = resp.json()
    assert data["total"] == 12
    syms = {r["symbol"] for r in data["rows"]}
    assert {"MTOR", "AKT1", "SIRT1", "ATM", "IL6"} <= syms

    gap_expr = client.get("/api/v1/targets", params={"cellage_effect": "genage_only", "expression": "underexpressed"}).json()
    assert any(r["symbol"] == "BLM" for r in gap_expr["rows"])

    clin = client.get("/api/v1/targets", params={
        "clinical_stage": "approved",
        "non_essential_only": "true",
        "longevitymap": "significant",
    }).json()
    assert clin["total"] == 21
    assert {"AKT1", "IL6", "TERT", "CDK6"} <= {r["symbol"] for r in clin["rows"]}

    safe_clin = client.get("/api/v1/targets", params={
        "clinical_stage": "clinical",
        "non_essential_only": "true",
        "no_safety_flags": "true",
        "non_cancer_only": "true",
    }).json()
    assert safe_clin["total"] == 40
    tert = next(r for r in safe_clin["rows"] if r["symbol"] == "TERT")
    assert tert["clinical"]["clinvar_count"] >= 5 and tert["clinical"]["safety_liability_count"] == 0

    sm_approved = client.get("/api/v1/targets", params={
        "senmayo": "any",
        "clinical_stage": "approved",
        "non_essential_only": "true",
    }).json()
    assert sm_approved["total"] == 6
    assert {"IL6", "TNF", "VEGFA", "AXL", "IL1A", "EGFR"} == {r["symbol"] for r in sm_approved["rows"]}

    multi_dis = client.get("/api/v1/targets", params={
        "disease": "multi3",
        "clinical_stage": "approved",
        "non_essential_only": "true",
    }).json()
    assert multi_dis["total"] == 42
    assert any(r["symbol"] == "IL6" for r in multi_dis["rows"])

    ext_ko = client.get("/api/v1/targets", params={"mouse_ko": "extended_lifespan"}).json()
    assert ext_ko["total"] == 9
    assert {"GHR", "RPS6KB1", "SHC1"} <= {r["symbol"] for r in ext_ko["rows"]}
    lethal_ko = client.get("/api/v1/targets", params={"mouse_ko": "lethal"}).json()
    assert lethal_ko["total"] == 390
    viable_ko = client.get("/api/v1/targets", params={"mouse_ko": "viable"}).json()
    assert viable_ko["total"] == 501

    kidney = client.get("/api/v1/targets", params={"organ": "kidney"}).json()
    assert any(r["symbol"] == "KL" for r in kidney["rows"])
    org_spec = client.get("/api/v1/targets", params={"organ": "organ_specific"}).json()
    assert org_spec["total"] == 87

    non_onc = client.get("/api/v1/targets", params={"clinical_stage": "non_oncology_approved"}).json()
    assert non_onc["total"] == 116
    assert {"IL6", "TNF", "MTOR"} <= {r["symbol"] for r in non_onc["rows"]}
    onc_only = client.get("/api/v1/targets", params={"clinical_stage": "oncology_only"}).json()
    assert onc_only["total"] == 56
    assert any(r["symbol"] == "TERT" for r in onc_only["rows"])

    probes = client.get("/api/v1/targets", params={
        "has_hq_probe": "true",
        "exclude_cancer_drivers": "true",
        "non_essential_only": "true",
    }).json()
    assert probes["total"] == 84

    dossier_json = client.get("/api/v1/targets/MTOR/dossier").json()
    assert dossier_json["gene"] == "MTOR"
    assert dossier_json["profile"]["clinical"]["gnomad_loeuf"] < 0.35
    assert "AZD-8055" in " ".join(dossier_json["profile"]["clinical"]["hq_probes"])
    dossier_md = client.get("/api/v1/targets/MTOR/dossier", params={"format": "markdown"})
    assert dossier_md.status_code == 200
    assert "# HALO Translational Target Validation Dossier: MTOR" in dossier_md.text
    assert "AlphaFold v6" in dossier_md.text
    assert "GenDR 4" in dossier_md.text
    ordered = client.get("/api/v1/targets", params={"structure": "well_ordered"}).json()
    assert ordered["total"] == 576
    assert any(r["symbol"] == "MTOR" for r in ordered["rows"])
    ordered_mif = client.get("/api/v1/targets", params={"structure": "well_ordered", "q": "MIF"}).json()
    assert any(r["symbol"] == "MIF" and r["structure"]["pdb_count"] > 100 for r in ordered_mif["rows"])
    gendr = client.get("/api/v1/targets", params={"has_gendr": "true"}).json()
    assert gendr["total"] == 36
    assert {"MTOR", "SIRT1", "IGF1R"} <= {r["symbol"] for r in gendr["rows"]}
    tx_blood = client.get("/api/v1/targets", params={"transcriptomics": "replicated_blood"}).json()
    assert tx_blood["total"] == 122
    tx_disc = client.get("/api/v1/targets", params={"transcriptomics": "plasma_discordant"}).json()
    assert tx_disc["total"] == 23
    assert {"MIF", "AKR1B1", "CDKN1A"} <= {r["symbol"] for r in tx_disc["rows"]}
    tx_brain = client.get("/api/v1/targets", params={"transcriptomics": "brain_aging"}).json()
    assert tx_brain["total"] == 55
    tx_gtex = client.get("/api/v1/targets", params={"transcriptomics": "gtex_multi_tissue"}).json()
    assert tx_gtex["total"] == 98
    tx_het = client.get("/api/v1/targets", params={"transcriptomics": "heteroscedastic"}).json()
    assert tx_het["total"] == 22
    mif_dossier_md = client.get("/api/v1/targets/MIF/dossier", params={"format": "markdown"})
    assert mif_dossier_md.status_code == 200
    assert "mRNA vs plasma protein: discordant" in mif_dossier_md.text
    ep_mort = client.get("/api/v1/targets", params={"methylation": "mortality_ewas"}).json()
    assert ep_mort["total"] == 55
    ep_mort_foxo3 = client.get("/api/v1/targets", params={"methylation": "mortality_ewas", "q": "FOXO3"}).json()
    assert any(r["symbol"] == "FOXO3" and r["epigenetic_methylation"]["mortality_cpgs"] == 1 for r in ep_mort_foxo3["rows"])
    ep_horvath = client.get("/api/v1/targets", params={"methylation": "horvath_clock"}).json()
    assert ep_horvath["total"] == 23
    assert any(r["symbol"] == "PRKAA2" for r in ep_horvath["rows"])
    combo_multi = client.get(
        "/api/v1/cascade/combo",
        params={"a_targets": "inhibit:BCL2,inhibit:BCL2L1", "b_targets": "inhibit:SRC,inhibit:ABL1"},
    ).json()
    assert combo_multi["arm_a"]["mode"] == "multi_target"
    assert combo_multi["arm_b"]["mode"] == "multi_target"
    assert "BCL2-" in combo_multi["arm_a"]["label"] and "SRC-" in combo_multi["arm_b"]["label"]
    assert combo_multi["summary"]["union_genes"] > 20
    assert client.get("/api/v1/targets/no-such-gene/dossier").status_code == 404
    sm_tsv = client.get("/api/v1/export/cross-source/senmayo-sasp.tsv")
    assert sm_tsv.status_code == 200
    assert len(sm_tsv.text.strip().splitlines()) - 1 == 125

    sm_enrich = client.post(
        "/api/v1/enrich",
        json={"genes": ["IL6", "IL1A", "IL1B", "CXCL8", "CCL2", "GDF15", "MMP1", "MMP3", "TNF", "VEGFA", "AXL", "SPP1", "CDKN1A"]},
    ).json()
    sm_row = next(r for r in sm_enrich["senescence_enrichment"] if r["id"] == "senmayo")
    assert sm_row["overlap"] == 7 and sm_row["p_value"] < 1e-8
    assert sm_enrich["senmayo_benchmark"]["total_matched"] == 12
    assert len(sm_enrich["senmayo_benchmark"]["atlas_matched"]) == 7
    assert len(sm_enrich["senmayo_benchmark"]["external_sasp_matched"]) == 5
    assert any(c["compound"] == "SB 203580" and len(c["decreased_genes"]) >= 4 for c in sm_enrich["repurposing_compounds"])
    assert any(r["symbol"] == "TP53" for r in sm_enrich["upstream_regulators"])


def test_causal_cascade_api_propagates_signed_gene_and_compound_effects():
    mtor_inh = client.get("/api/v1/cascade", params={"gene": "MTOR", "action": "inhibit", "depth": 2}).json()
    assert mtor_inh["summary"]["total_reached"] > 100
    assert mtor_inh["summary"]["hop1_count"] == 15
    eif = next(r for r in mtor_inh["affected"] if r["symbol"] == "EIF4EBP1")
    assert eif["hop"] == 1 and eif["predicted_state"] == "increased"
    s6k = next(r for r in mtor_inh["affected"] if r["symbol"] == "RPS6KB1")
    assert s6k["hop"] == 1 and s6k["predicted_state"] == "decreased"
    assert any(loop["loop_type"] == "negative" and loop["nodes"] == ["MTOR", "RPS6KB1", "MTOR"]
               for loop in mtor_inh["feedback_loops"])

    rapa = client.get("/api/v1/cascade", params={"compound": "Rapamycin", "depth": 2}).json()
    assert rapa["mode"] == "compound"
    assert rapa["compound"]["drugage"]["name"] == "Rapamycin"
    assert rapa["summary"]["total_reached"] > 200

    multi = client.get("/api/v1/cascade", params={"targets": "inhibit:BCL2,inhibit:BCL2L1", "depth": 2}).json()
    assert multi["mode"] == "multi_target"
    assert {s["symbol"] for s in multi["seeds"]} == {"BCL2", "BCL2L1"}
    assert multi["summary"]["total_reached"] > 5

    assert client.get("/api/v1/cascade", params={"gene": "no-such-gene"}).status_code == 404
    assert client.get("/api/v1/cascade").status_code == 422


def test_combination_cascade_api_identifies_convergence_and_loop_interception():
    combo = client.get(
        "/api/v1/cascade/combo",
        params={"a_compound": "sirolimus", "b_compound": "trametinib", "depth": 2},
    ).json()
    s = combo["summary"]
    assert s["union_genes"] == 326
    assert s["convergent"] == 48
    assert s["opposing"] == 37
    assert s["loops_a_intercepted_by_b"] >= 15
    assert any(
        hit["has_opposing_intercept"]
        and any(n["symbol"] == "CDK2" and n["opposes"] for n in hit["intercepted_nodes"])
        for hit in combo["loop_interceptions"]["a_intercepted_by_b"]
    )
    assert combo["hallmark_expansion"]["total_union"] == 13

    gene_combo = client.get(
        "/api/v1/cascade/combo",
        params={"a_gene": "MTOR", "a_action": "inhibit", "b_gene": "SIRT1", "b_action": "activate", "depth": 2},
    )
    assert gene_combo.status_code == 200
    assert gene_combo.json()["summary"]["union_genes"] > 120
    assert client.get("/api/v1/cascade/combo", params={"a_gene": "MTOR"}).status_code == 422

    screen = client.get("/api/v1/cascade/screen", params={"limit": 10}).json()
    assert screen["total_compounds"] == 226
    assert screen["rows"][0]["hallmarks_reached"] == 14

    partners = client.get(
        "/api/v1/cascade/screen",
        params={"anchor_compound": "sirolimus", "exclude_shared_target": "true", "limit": 10},
    ).json()
    assert partners["anchor"]["compound"] == "sirolimus"
    assert partners["rows"][0]["compound"] == "wortmannin"
    assert partners["rows"][0]["partner_metrics"]["opposing_loop_hits"] >= 20
    assert all(not r["partner_metrics"]["shared_direct_target"] for r in partners["rows"])


def test_crosstalk_api_returns_matrix_feedback_loops_and_paradoxes():
    resp = client.get("/api/v1/crosstalk")
    assert resp.status_code == 200
    data = resp.json()
    s = data["summary"]
    assert s["feedback_loops_total"] == 225
    assert s["feedback_loops_2node"] == 76
    assert s["feedback_loops_3node"] == 149
    assert s["causal_paradoxes_total"] == 784
    assert s["paradoxes_same_context"] == 382
    assert s["disease_proxy_genes"] == 559
    assert s["pleiotropic_disease_genes"] == 138
    assert len(data["age_diseases"]) == 12
    assert any(g["symbol"] == "MTOR" and g["disease_count"] >= 7 for g in data["pleiotropic_disease_genes"])
    top_cell = data["matrix"][0]
    assert top_cell["causal_total"] >= 80
    assert any(p["from"] == "MTOR" and p["to"] == "EIF4EBP1" and p["context_match"] == "both_non_cancer"
               for p in data["causal_paradoxes"])


def test_stdio_mcp_server_protocol_and_tools():
    messages = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        {
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {"name": "halo.compare_genes", "arguments": {"a": "ASF1A", "b": "HIRA"}},
        },
        {
            "jsonrpc": "2.0",
            "id": 4,
            "method": "tools/call",
            "params": {
                "name": "halo.cross_source",
                "arguments": {"view": "opposing_pairs", "context_match": "both_non_cancer", "limit": 5},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 5,
            "method": "tools/call",
            "params": {"name": "halo.entity", "arguments": {"id": "FRAP1"}},
        },
        {
            "jsonrpc": "2.0",
            "id": 6,
            "method": "tools/call",
            "params": {"name": "halo.compare_genes", "arguments": {"a": "MTOR", "b": "missing-gene"}},
        },
        {
            "jsonrpc": "2.0",
            "id": 7,
            "method": "tools/call",
            "params": {"name": "halo.enrich_genes", "arguments": {"genes": ["TP53", "CDKN1A", "ATM", "CHEK2", "MDM2"]}},
        },
        {
            "jsonrpc": "2.0",
            "id": 8,
            "method": "tools/call",
            "params": {
                "name": "halo.cross_source",
                "arguments": {"view": "chemical_modulators", "drugage_only": True, "gene": "MTOR"},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 9,
            "method": "tools/call",
            "params": {
                "name": "halo.targets",
                "arguments": {"longevitymap": "significant", "non_cancer_only": True, "has_chemical": True, "limit": 20},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 10,
            "method": "tools/call",
            "params": {
                "name": "halo.causal_cascade",
                "arguments": {"compound": "Rapamycin", "depth": 2},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 11,
            "method": "tools/call",
            "params": {
                "name": "halo.hallmark_crosstalk",
                "arguments": {"view": "feedback_loops", "loop_type": "negative", "limit": 10},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 12,
            "method": "tools/call",
            "params": {
                "name": "halo.combo_cascade",
                "arguments": {"a_compound": "everolimus", "b_compound": "trametinib", "depth": 2},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 13,
            "method": "tools/call",
            "params": {
                "name": "halo.target_dossier",
                "arguments": {"gene": "IL6"},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 14,
            "method": "tools/call",
            "params": {
                "name": "halo.screen_compounds",
                "arguments": {"anchor_compound": "sirolimus", "drugage_only": True, "limit": 5},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 15,
            "method": "tools/call",
            "params": {
                "name": "halo.enrich_signature",
                "arguments": {
                    "up_genes": ["MTOR", "RPTOR", "RPS6KB1", "AKT1", "IGF1R", "IL6", "STAT3", "NFKB1", "TNF", "SERPINE1"],
                    "down_genes": ["ULK1", "BECN1", "FOXO3", "FOXO1", "SIRT1", "PRKAA2", "PRKAA1", "ATG5", "ATG7", "PPARGC1A"],
                },
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 16,
            "method": "tools/call",
            "params": {
                "name": "halo.cross_source",
                "arguments": {"view": "clinical_drugs", "gene": "IL1R1", "limit": 10},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 17,
            "method": "tools/call",
            "params": {
                "name": "halo.causal_cascade",
                "arguments": {"compound": "ANAKINRA", "depth": 2},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 18,
            "method": "tools/call",
            "params": {
                "name": "halo.stress_test",
                "arguments": {"gene": "BCL2L1", "action": "inhibit"},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 19,
            "method": "tools/call",
            "params": {
                "name": "halo.organ_drug_balance",
                "arguments": {"anchor": "dexamethasone", "clinical_only": True, "limit": 5},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 20,
            "method": "tools/call",
            "params": {
                "name": "halo.optimize_regimen",
                "arguments": {"goal": "whole_body", "approved_only": True, "limit": 5},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 21,
            "method": "tools/call",
            "params": {
                "name": "halo.drug_scorecard",
                "arguments": {"compound": "rapamycin"},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 22,
            "method": "tools/call",
            "params": {
                "name": "halo.compare_drugs",
                "arguments": {"a": "rapamycin", "b": "metformin"},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 23,
            "method": "tools/call",
            "params": {
                "name": "halo.discovery_frontier",
                "arguments": {"track": "all", "min_lines": 3, "max_fails": 0, "limit": 10},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 24,
            "method": "tools/call",
            "params": {
                "name": "halo.dna_planner",
                "arguments": {"progeroid_only": True, "limit": 10},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 25,
            "method": "tools/call",
            "params": {
                "name": "halo.dna_locus",
                "arguments": {"symbol": "LMNA"},
            },
        },
    ]
    payload = "\n".join(json.dumps(m) for m in messages) + "\n"
    proc = subprocess.run(
        [sys.executable, "-m", "backend.app.services.mcp"],
        cwd=ROOT,
        input=payload,
        text=True,
        capture_output=True,
        check=True,
    )
    responses = {msg["id"]: msg for msg in (json.loads(line) for line in proc.stdout.splitlines() if line.strip())}
    assert set(responses) == {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25}
    assert responses[1]["result"]["serverInfo"]["name"] == "halo"
    tool_names = [t["name"] for t in responses[2]["result"]["tools"]]
    assert len(tool_names) == 21
    assert {
        "halo.search",
        "halo.entity",
        "halo.compare_genes",
        "halo.enrich_genes",
        "halo.enrich_signature",
        "halo.targets",
        "halo.target_dossier",
        "halo.stress_test",
        "halo.causal_cascade",
        "halo.combo_cascade",
        "halo.screen_compounds",
        "halo.hallmark_crosstalk",
        "halo.organ_drug_balance",
        "halo.optimize_regimen",
        "halo.drug_scorecard",
        "halo.compare_drugs",
        "halo.discovery_frontier",
        "halo.dna_planner",
        "halo.dna_locus",
        "halo.cross_source",
        "halo.export",
    } == set(tool_names)

    compare = responses[3]["result"]["structuredContent"]
    assert compare["papers_in_both_sources"][0]["pmid"] == "15621527"
    assert len(compare["shared_reactions"]) == 2

    opposing = responses[4]["result"]["structuredContent"]
    assert opposing["total"] == 26
    assert len(opposing["rows"]) == 5

    entity = responses[5]["result"]["structuredContent"]
    assert entity["entity"]["id"] == "gene:mtor"

    assert responses[6]["result"]["isError"] is True

    enriched = responses[7]["result"]["structuredContent"]
    assert enriched["matched_count"] == 5
    assert len(enriched["internal_causal_edges"]) >= 4

    chems = responses[8]["result"]["structuredContent"]
    assert chems["total"] >= 2
    assert any(row["drugage"]["name"] == "Rapamycin" for row in chems["rows"])

    targets = responses[9]["result"]["structuredContent"]
    assert targets["total"] == 12
    assert any(row["symbol"] == "MTOR" for row in targets["rows"])

    cascade = responses[10]["result"]["structuredContent"]
    assert cascade["compound"]["drugage"]["name"] == "Rapamycin"
    assert cascade["summary"]["total_reached"] > 200

    loops = responses[11]["result"]["structuredContent"]
    assert loops["total"] == 86
    assert len(loops["rows"]) == 10

    combo = responses[12]["result"]["structuredContent"]
    assert combo["summary"]["union_genes"] == 220
    assert combo["summary"]["convergent"] == 25
    assert combo["summary"]["opposing"] == 9
    assert len(combo["safety_audit"]["single_cell_exposure"]) == 4
    assert combo["safety_audit"]["overall_flag"] in ("clear", "caution", "high_risk")

    il6_dossier = responses[13]["result"]["structuredContent"]
    assert il6_dossier["gene"] == "IL6"
    assert "SenMayo" in il6_dossier["markdown"]
    assert "gnomAD evolutionary constraint" in il6_dossier["markdown"]

    da_partners = responses[14]["result"]["structuredContent"]
    assert da_partners["rows"][0]["compound"] == "wortmannin"
    assert any(r["compound"] == "chloroquine" for r in da_partners["rows"])

    sig = responses[15]["result"]["structuredContent"]
    assert sig["summary"]["up_matched"] == 10
    assert sig["summary"]["down_matched"] == 8
    assert sig["summary"]["bidirectional_compounds"] >= 1
    assert sig["reversing_compounds"][0]["is_clinical"] is True
    assert sig["reversing_compounds"][0]["compound"] == "ALPELISIB"
    assert any(r["compound"] == "wortmannin" for r in sig["reversing_compounds"])
    assert sig["reversing_compounds"][0]["net_reversal"] == 11
    assert sig["master_regulators"][0]["symbol"] == "MTOR"
    assert sig["master_regulators"][0]["recommended_action"] == "inhibit"

    clin_drugs_mcp = responses[16]["result"]["structuredContent"]
    assert clin_drugs_mcp["total"] >= 1
    assert any(r["compound"] == "ANAKINRA" and r["chembl_id"] == "CHEMBL1201570" for r in clin_drugs_mcp["rows"])

    anakinra_mcp = responses[17]["result"]["structuredContent"]
    assert anakinra_mcp["mode"] == "compound"
    assert anakinra_mcp["compound"]["source"] == "chembl_clinical"
    assert anakinra_mcp["seeds"][0]["symbol"] == "IL1R1"
    assert anakinra_mcp["summary"]["total_reached"] == 39

    st_mcp = responses[18]["result"]["structuredContent"]
    assert st_mcp["gene"] == "BCL2L1"
    assert st_mcp["verdict"] == "high_risk"
    assert len(st_mcp["checks"]) == 10
    sc_chk = next(c for c in st_mcp["checks"] if c["id"] == "single_cell_toxicity")
    assert sc_chk["status"] == "fail" and "476.1" in sc_chk["headline"]

    bal_mcp = responses[19]["result"]["structuredContent"]
    assert bal_mcp["mode"] == "partner_balance"
    assert bal_mcp["anchor"]["lincs_name"] == "Dexamethasone"
    assert any(p["partner"]["compound"] == "DOXYCYCLINE" and not p["combined_aggravates"] for p in bal_mcp["partners"])

    reg_mcp = responses[20]["result"]["structuredContent"]
    assert reg_mcp["goal"] == "whole_body"
    assert reg_mcp["total_clean_pairs"] >= 10
    assert len(reg_mcp["regimens"]) >= 3
    assert all(r["three_pillar_clean"] and not r["combined_aggravates"] for r in reg_mcp["regimens"])

    dsc_mcp = responses[21]["result"]["structuredContent"]
    assert dsc_mcp["compound_key"] == "rapamycin"
    assert dsc_mcp["bbb_permeability"]["bbb_class"] == "BBB-"
    assert dsc_mcp["non_human_models"]["nia_itp"]["verdict"] == "positive"
    assert dsc_mcp["exercise_concordance"]["flag"] == "disuse_mimetic"

    cmp_mcp = responses[22]["result"]["structuredContent"]
    assert cmp_mcp["drug_a"]["compound_key"] == "rapamycin"
    assert cmp_mcp["drug_b"]["compound_key"] == "metformin"
    assert cmp_mcp["interaction_audit"]["interaction_risk"] == "high"
    assert "Cardiomyocytes" in cmp_mcp["interaction_audit"]["overlapping_hpa_cells"]
    assert cmp_mcp["combined_lincs_organs"]["organ_scores"]["muscle"] == -7

    dna_mcp = responses[24]["result"]["structuredContent"]
    assert dna_mcp["total"] == 35
    assert {"LMNA", "WRN"} <= {r["symbol"] for r in dna_mcp["rows"]}

    locus_mcp = responses[25]["result"]["structuredContent"]
    assert locus_mcp["symbol"] == "LMNA"
    assert locus_mcp["exon_count"] == 12
    assert locus_mcp["clinvar_path_total"] == 544
    assert locus_mcp["clinvar_abe"] == 103
    assert locus_mcp["sites"][0]["id"] == "ClinVar:14500"
    assert locus_mcp["sites"][0]["edit_class"] == "abe_compatible"


def test_bidirectional_signature_api():
    client = TestClient(app)
    res = client.post(
        "/api/v1/enrich/signature",
        json={
            "up_genes": ["CDKN2A", "CDKN1A", "TP53", "IL6", "IL1A", "SERPINE1", "TNF", "NFKB1", "RELA", "MAPK14"],
            "down_genes": ["CDK2", "CDK1", "CCNA2", "E2F1", "PCNA", "BRCA1", "RAD51", "EZH2", "MYC", "SIRT1"],
        },
    )
    assert res.status_code == 200
    body = res.json()
    assert body["summary"]["up_matched"] == 10
    assert body["summary"]["down_matched"] == 10
    assert body["summary"]["bidirectional_compounds"] >= 1
    assert body["summary"]["master_regulators_found"] >= 1
    assert any(r["bidirectional"] for r in body["reversing_compounds"])
    assert any(r["is_clinical"] and r["safety_risk"] in ("low", "moderate", "high") for r in body["reversing_compounds"])
    assert len(body["reversing_combinations"]) >= 1
    assert all(c["synergy_gain"] >= 2 and c["safety_risk"] in ("low", "moderate", "high") for c in body["reversing_combinations"])
    assert len(body["up_enrichment"]["organs"]) >= 1
    assert len(body["down_enrichment"]["organs"]) >= 1


def test_plasma_biomarkers_layer():
    client = TestClient(app)
    res_all = client.get("/api/v1/targets", params={"plasma": "any", "limit": 5})
    assert res_all.status_code == 200
    assert res_all.json()["total"] == 438

    res_inc = client.get("/api/v1/targets", params={"plasma": "increases", "limit": 200})
    assert res_inc.status_code == 200
    assert res_inc.json()["total"] == 111
    assert any(r["symbol"] == "GDF15" and r["plasma_biomarker"]["protage20"] for r in res_inc.json()["rows"])

    res_clk = client.get("/api/v1/targets", params={"plasma": "organ_clock", "limit": 50})
    assert res_clk.status_code == 200
    assert res_clk.json()["total"] == 23
    assert any(r["symbol"] == "KL" and r["plasma_biomarker"]["organ_clock"] == "Kidney" for r in res_clk.json()["rows"])

    res_pa = client.get("/api/v1/targets", params={"plasma": "protage", "limit": 50})
    assert res_pa.status_code == 200
    assert res_pa.json()["total"] == 14

    dossier = client.get("/api/v1/targets/GDF15/dossier").json()
    assert "Oh 2023 Nature + UKB ProtAge 2024" in dossier["markdown"]
    assert "ProtAge20" in dossier["markdown"]

    cascade = client.get("/api/v1/cascade", params={"compound": "sirolimus"}).json()
    pd = cascade["summary"]["plasma_pd_readouts"]
    assert pd["measured"] >= 50
    assert pd["age_associated"] >= 30
    assert len(pd["top_readouts"]) >= 4


def test_clinical_trials_and_causal_aging_genetics_layers():
    client = TestClient(app)
    ct_all = client.get("/api/v1/targets", params={"trials": "any", "limit": 200})
    assert ct_all.status_code == 200
    assert ct_all.json()["total"] == 124
    mtor_row = next(r for r in ct_all.json()["rows"] if r["symbol"] == "MTOR")
    assert mtor_row["clinical_trials"]["aging_specific_trials"] >= 10
    assert mtor_row["clinical_trials"]["efficacy_stopped"] >= 1
    assert any(w["nct"] == "NCT04139915" and w["category"] == "lack_of_efficacy" for w in mtor_row["clinical_trials"]["why_stopped_samples"])

    ct_saf = client.get("/api/v1/targets", params={"trials": "safety_stopped", "limit": 50})
    assert ct_saf.status_code == 200
    assert ct_saf.json()["total"] == 14
    assert any(r["symbol"] == "IKBKB" for r in ct_saf.json()["rows"])

    cg_all = client.get("/api/v1/targets", params={"causal_genetics": "any", "limit": 200})
    assert cg_all.status_code == 200
    assert cg_all.json()["total"] == 120

    cg_mr = client.get("/api/v1/targets", params={"causal_genetics": "causal_mr", "limit": 50})
    assert cg_mr.status_code == 200
    assert cg_mr.json()["total"] == 11
    by_sym = {r["symbol"]: r["causal_genetics"] for r in cg_mr.json()["rows"]}
    assert by_sym["BCL2L1"]["age_shift_role"] == "damaging_shift"
    assert by_sym["CDKN2B"]["age_shift_role"] == "adaptive_shift"

    cg_epi = client.get("/api/v1/targets", params={"causal_genetics": "epigenetic_clock", "limit": 100})
    assert cg_epi.status_code == 200
    assert any(r["symbol"] == "ATM" and "Horvath IEAA" in r["causal_genetics"]["epigenetic_clocks"] for r in cg_epi.json()["rows"])

    dossier_mtor = client.get("/api/v1/targets/MTOR/dossier").json()
    assert "ClinicalTrials.gov v2" in dossier_mtor["markdown"]
    assert "NCT04139915" in dossier_mtor["markdown"]

    dossier_cdkn2b = client.get("/api/v1/targets/CDKN2B/dossier").json()
    assert "Timmers 2020 SMR" in dossier_cdkn2b["markdown"]
    assert "adaptive shift" in dossier_cdkn2b["markdown"]

    siro = client.get("/api/v1/cascade", params={"compound": "sirolimus"}).json()
    assert siro["compound"]["drugage"]["itp_verdict"] == "positive"
    metf = client.get("/api/v1/cascade", params={"compound": "metformin"}).json()
    assert metf["compound"]["drugage"]["itp_verdict"] == "non_significant"

    moa_ag = client.get("/api/v1/targets", params={"moa": "agonist", "limit": 100})
    assert moa_ag.status_code == 200
    assert moa_ag.json()["total"] == 42  # 14 agonist_only + 28 bidirectional
    moa_smr = client.get("/api/v1/targets", params={"moa": "smr_aligned", "limit": 20})
    assert moa_smr.status_code == 200
    assert any(r["symbol"] == "BCL2L1" and r["drug_moa"]["smr_alignment"] == "concordant" for r in moa_smr.json()["rows"])
    moa_pl = client.get("/api/v1/targets", params={"moa": "plasma_aligned", "limit": 200})
    assert moa_pl.status_code == 200
    assert any(r["symbol"] == "IL1R1" and r["drug_moa"]["plasma_alignment"] == "counter_aging" for r in moa_pl.json()["rows"])

    sc_spec = client.get("/api/v1/targets", params={"single_cell": "cell_type_specific", "limit": 200})
    assert sc_spec.status_code == 200
    assert sc_spec.json()["total"] == 126
    sc_safe = client.get("/api/v1/targets", params={"single_cell": "low_cardio_neuro", "limit": 500})
    assert sc_safe.status_code == 200
    assert any(r["symbol"] == "TLR2" and r["single_cell"]["dominant_lineage"] == "immune" for r in sc_safe.json()["rows"])
    dossier_bcl = client.get("/api/v1/targets/BCL2L1/dossier").json()
    assert "HPA 26.0" in dossier_bcl["markdown"]
    assert "platelets" in dossier_bcl["markdown"]


def test_clinical_drugs_registry_and_chembl_cascades():
    data = client.get("/api/v1/export/cross-source").json()
    # SIGNOR chemical_modulators remains untouched
    assert len(data["chemical_modulators"]) == 325
    assert sum(row["drugage"] is not None for row in data["chemical_modulators"]) == 16

    drugs = data["clinical_drugs"]
    assert len(drugs) == 653
    assert sum(d["indication_scope"] == "non_oncology_approved" for d in drugs) == 188
    assert sum(d["indication_scope"] == "non_oncology_clinical" for d in drugs) == 126
    assert sum(d["indication_scope"] == "oncology_only" for d in drugs) == 230
    assert sum(d["indication_scope"] == "unspecified" for d in drugs) == 109
    assert sum(d["non_oncology"] for d in drugs) == 314
    assert sum(d["drugage"] is not None for d in drugs) == 13
    # Non-oncology drugs sorted ahead of oncology/unspecified
    assert drugs[0]["non_oncology"] is True
    assert drugs[-1]["non_oncology"] is False

    by_name = {d["compound"]: d for d in drugs}
    assert by_name["ANAKINRA"]["chembl_id"] == "CHEMBL1201570"
    assert by_name["ANAKINRA"]["indication_scope"] == "non_oncology_approved"
    assert by_name["ANAKINRA"]["non_oncology"] is True
    assert by_name["ANAKINRA"]["targets"][0]["symbol"] == "IL1R1"
    assert by_name["ANAKINRA"]["targets"][0]["polarity"] == "inhibits"
    assert by_name["ALPELISIB"]["drugage"]["name"] == "Alpelisib"

    # Single-target ChEMBL clinical drug cascade (case-insensitive lookup)
    anakinra = client.get("/api/v1/cascade", params={"compound": "anakinra", "depth": 2})
    assert anakinra.status_code == 200
    a_body = anakinra.json()
    assert a_body["mode"] == "compound"
    assert a_body["compound"]["compound"] == "ANAKINRA"
    assert a_body["compound"]["db"] == "ChEMBL"
    assert a_body["compound"]["compound_id"] == "CHEMBL1201570"
    assert a_body["compound"]["source"] == "chembl_clinical"
    assert a_body["compound"]["max_stage"] == "PHASE_4"
    assert a_body["compound"]["non_oncology"] is True
    assert [s["symbol"] for s in a_body["seeds"]] == ["IL1R1"]
    assert a_body["seeds"][0]["initial_sign"] == -1
    assert a_body["summary"]["total_reached"] == 39

    # Multi-target ChEMBL clinical drug without ChEMBL ID in opentargets top_clinical_drugs
    abema = client.get("/api/v1/cascade", params={"compound": "ABEMACICLIB", "depth": 2})
    assert abema.status_code == 200
    ab_body = abema.json()
    assert ab_body["mode"] == "compound"
    assert ab_body["compound"]["source"] == "chembl_clinical"
    assert ab_body["compound"]["compound_id"] == ""
    assert {s["symbol"] for s in ab_body["seeds"]} == {"CDK4", "CDK6"}
    assert ab_body["summary"]["total_reached"] > 40

    # Zero-outgoing-edge ChEMBL drug returns valid result without error
    bemp = client.get("/api/v1/cascade", params={"compound": "BEMPEDOIC ACID", "depth": 2})
    assert bemp.status_code == 200
    b_body = bemp.json()
    assert b_body["mode"] == "compound"
    assert b_body["compound"]["compound_id"] == "CHEMBL3545313"
    assert [s["symbol"] for s in b_body["seeds"]] == ["ACLY"]
    assert b_body["summary"]["total_reached"] == 0

    assert client.get("/api/v1/cascade", params={"compound": "NO_SUCH_DRUG"}).status_code == 404


def test_combination_safety_audit_high_risk_caution_and_clear():
    # Navitoclax (BCL2/BCL2L1) + Dasatinib-like (SRC/ABL1): catches platelet toxicity overlap (476.1 vs 107.7 nCPM)
    nav_das = client.get(
        "/api/v1/cascade/combo",
        params={"a_targets": "inhibit:BCL2,inhibit:BCL2L1", "b_targets": "inhibit:SRC,inhibit:ABL1"},
    ).json()
    audit = nav_das["safety_audit"]
    assert audit["overall_flag"] == "high_risk"
    platelets = next(r for r in audit["single_cell_exposure"] if r["cell_type"] == "platelets")
    assert platelets["arm_a_gene"] == "BCL2L1"
    assert platelets["arm_a_max_ncpm"] == 476.1
    assert platelets["arm_b_gene"] == "SRC"
    assert platelets["arm_b_max_ncpm"] == 107.7
    assert platelets["overlapping_risk"] is True
    assert platelets["severity"] == "high"
    assert audit["essential_seeds"]["arm_a"] == ["BCL2L1"]
    assert audit["mouse_lethal_seeds"]["arm_b"] == ["ABL1"]
    assert len(audit["trial_pd_readouts"]["counter_aging_plasma"]) > 0
    assert len(audit["trial_pd_readouts"]["mortality_or_clock_dnam"]) > 0
    for text in [*audit["warnings"], *audit["strengths"]]:
        assert "\u2014" not in text and "\u00b7" not in text

    # Rapamycin + Metformin: catches shared Open Targets 'heart disease' safety event + MTOR efficacy stop
    rapa_met = client.get(
        "/api/v1/cascade/combo",
        params={"a_compound": "sirolimus", "b_compound": "metformin"},
    ).json()
    rm_audit = rapa_met["safety_audit"]
    assert rm_audit["overall_flag"] == "high_risk"
    assert "heart disease" in rm_audit["shared_safety_events"]
    assert any(t["symbol"] == "MTOR" and t["efficacy_stopped"] >= 1 and t["top_nct"] == "NCT04139915" for t in rm_audit["trial_stops"])

    # Safety-stopped trial seed (IKBKB) triggers high_risk
    ikbkb_combo = client.get(
        "/api/v1/cascade/combo",
        params={"a_gene": "IKBKB", "a_action": "inhibit", "b_gene": "IL1A", "b_action": "inhibit"},
    ).json()
    assert ikbkb_combo["safety_audit"]["overall_flag"] == "high_risk"
    assert any(t["symbol"] == "IKBKB" and t["safety_stopped"] >= 1 and t["top_nct"] == "NCT01351675" for t in ikbkb_combo["safety_audit"]["trial_stops"])

    # Caution combination (moderate single-cell exposure, no high-risk triggers)
    caution_combo = client.get(
        "/api/v1/cascade/combo",
        params={"a_gene": "SIRT1", "a_action": "activate", "b_gene": "IL1A", "b_action": "inhibit"},
    ).json()
    assert caution_combo["safety_audit"]["overall_flag"] == "caution"

    # Clear combination (low single-cell exposure, non-essential, non-oncology, no trial stops)
    clear_combo = client.get(
        "/api/v1/cascade/combo",
        params={"a_gene": "IL1A", "a_action": "inhibit", "b_gene": "IFNB1", "b_action": "inhibit"},
    ).json()
    assert clear_combo["safety_audit"]["overall_flag"] == "clear"
    assert clear_combo["safety_audit"]["warnings"] == []

    # ChEMBL clinical drug combinations work end-to-end
    ana_rapa = client.get(
        "/api/v1/cascade/combo",
        params={"a_compound": "ANAKINRA", "b_compound": "sirolimus"},
    )
    assert ana_rapa.status_code == 200
    assert ana_rapa.json()["arm_a"]["compound"]["source"] == "chembl_clinical"
    assert ana_rapa.json()["safety_audit"]["single_cell_exposure"][3]["arm_a_gene"] == "IL1R1"

    bemp_met = client.get(
        "/api/v1/cascade/combo",
        params={"a_compound": "BEMPEDOIC ACID", "b_compound": "metformin"},
    )
    assert bemp_met.status_code == 200
    assert bemp_met.json()["arm_a"]["summary"]["total_reached"] == 0
    assert bemp_met.json()["arm_b"]["summary"]["total_reached"] > 0


def test_adversarial_target_stress_test_and_trial_blueprint():
    def by_id(res):
        return {c["id"]: c for c in res["checks"]}

    # BCL2L1 (inhibit): platelet 476.1 FAIL, essentiality FAIL, causal SMR PASS
    bcl = client.get("/api/v1/targets/BCL2L1/stress-test", params={"action": "inhibit"}).json()
    assert bcl["gene"] == "BCL2L1"
    assert bcl["verdict"] == "high_risk"
    assert sum(bcl["counts"].values()) == 10
    bcl_c = by_id(bcl)
    assert bcl_c["single_cell_toxicity"]["status"] == "fail"
    assert "476.1" in bcl_c["single_cell_toxicity"]["headline"]
    assert bcl_c["essentiality_constraint"]["status"] == "fail"
    assert bcl_c["causal_genetics"]["status"] == "pass"
    assert any(t["cell_type"] == "platelets" and t["ncpm"] == 476.1 for t in bcl["blueprint"]["toxicity_monitor_cells"])
    for chk in bcl["checks"]:
        assert "\u2014" not in chk["headline"] and "\u00b7" not in chk["headline"]
        assert "\u2014" not in chk["detail"] and "\u00b7" not in chk["detail"]

    # FOXO3 (inhibit): AlphaFold v6 highly_disordered FAIL
    foxo = client.get("/api/v1/targets/FOXO3/stress-test", params={"action": "inhibit"}).json()
    foxo_c = by_id(foxo)
    assert foxo_c["structural_druggability"]["status"] == "fail"
    assert "69.1%" in foxo_c["structural_druggability"]["detail"]

    # MIF (inhibit): discordant blood mRNA vs plasma CAUTION, plasma MoA fit PASS
    mif = client.get("/api/v1/targets/MIF/stress-test", params={"action": "inhibit"}).json()
    mif_c = by_id(mif)
    assert mif_c["compartment_concordance"]["status"] == "caution"
    assert mif_c["moa_plasma_fit"]["status"] == "pass"
    assert mif["blueprint"]["compartment_warning"] is not None

    # NGF (inhibit): safety-stopped clinical trial FAIL (NCT03285646)
    ngf = client.get("/api/v1/targets/NGF/stress-test", params={"action": "inhibit"}).json()
    ngf_c = by_id(ngf)
    assert ngf_c["trial_failures"]["status"] == "fail"
    assert "NCT03285646" in ngf_c["trial_failures"]["headline"]

    # IL1R1 (inhibit): moa_plasma_fit PASS, structural_druggability PASS, ANAKINRA recommended
    il1r1 = client.get("/api/v1/targets/IL1R1/stress-test", params={"action": "inhibit"}).json()
    il1r1_c = by_id(il1r1)
    assert il1r1_c["moa_plasma_fit"]["status"] == "pass"
    assert il1r1_c["structural_druggability"]["status"] == "pass"
    assert any(d["compound"] == "ANAKINRA" for d in il1r1["blueprint"]["recommended_repurposing_drugs"])

    # CDKN2B: adaptive SMR trap on inhibit (FAIL) vs activate (PASS)
    cdkn_inh = by_id(client.get("/api/v1/targets/CDKN2B/stress-test", params={"action": "inhibit"}).json())
    cdkn_act = by_id(client.get("/api/v1/targets/CDKN2B/stress-test", params={"action": "activate"}).json())
    assert cdkn_inh["causal_genetics"]["status"] == "fail"
    assert cdkn_act["causal_genetics"]["status"] == "pass"

    # MTOR: negative feedback rebound loops detected
    mtor = client.get("/api/v1/targets/MTOR/stress-test", params={"action": "inhibit"}).json()
    assert by_id(mtor)["signaling_rebound"]["status"] == "caution"
    assert mtor["blueprint"]["rebound_loop_count"] == 2

    # Markdown dossier includes Section 6 Target Risk Check & Experimental Blueprint
    bcl_md = client.get("/api/v1/targets/BCL2L1/dossier", params={"format": "markdown"})
    assert bcl_md.status_code == 200
    assert "## 6. Target Risk Check & Experimental Blueprint" in bcl_md.text
    assert "476.1" in bcl_md.text

    # Alias route /risk-check matches /stress-test
    bcl_alias = client.get("/api/v1/targets/BCL2L1/risk-check", params={"action": "inhibit"})
    assert bcl_alias.status_code == 200 and bcl_alias.json() == bcl

    assert client.get("/api/v1/targets/NOT_A_GENE/stress-test").status_code == 404


def test_ukb_pqtl_and_perturbseq_api_and_mcp():
    pqtl_cis = client.get("/api/v1/targets", params={"pqtl": "cis_pqtl", "limit": 250}).json()
    assert pqtl_cis["total"] == 178
    assert any(r["symbol"] == "IL1R1" and r["ukb_pqtl"]["cis_pqtl_rsid"] == "rs2287047" for r in pqtl_cis["rows"])

    pqtl_sex = client.get("/api/v1/targets", params={"pqtl": "sex_dimorphic", "limit": 250}).json()
    assert pqtl_sex["total"] == 196
    assert any(r["symbol"] == "APOE" and r["ukb_pqtl"]["sex_dimorphic"] is True for r in pqtl_sex["rows"])

    ps_rpe1 = client.get("/api/v1/targets", params={"perturbseq": "rpe1_non_cancer", "limit": 300}).json()
    assert ps_rpe1["total"] == 235
    assert any(r["symbol"] == "MTOR" and r["perturbseq"]["de_gene_count"] > 3000 for r in ps_rpe1["rows"])

    ps_sasp = client.get("/api/v1/targets", params={"perturbseq": "sasp_suppressor", "limit": 50}).json()
    assert ps_sasp["total"] == 9
    assert any(r["symbol"] == "MIF" for r in ps_sasp["rows"])

    tsv_ukb = client.get("/api/v1/export/cross-source/ukb-pqtl-proteomics.tsv")
    assert tsv_ukb.status_code == 200 and len(tsv_ukb.text.strip().splitlines()) == 267
    tsv_ps = client.get("/api/v1/export/cross-source/perturbseq-crispri.tsv")
    assert tsv_ps.status_code == 200 and len(tsv_ps.text.strip().splitlines()) == 794

    il1r1_st = client.get("/api/v1/targets/IL1R1/stress-test", params={"action": "inhibit"}).json()
    assert il1r1_st["blueprint"]["ukb_cis_pqtl_instrument"] == "rs2287047"
    assert il1r1_st["blueprint"]["sex_dimorphic_note"] is not None

    mtor_st = client.get("/api/v1/targets/MTOR/stress-test", params={"action": "inhibit"}).json()
    assert mtor_st["blueprint"]["empirical_crispri"]["primary_cell_line"] == "RPE1"
    assert mtor_st["blueprint"]["empirical_crispri"]["sasp_induction_caution"] is True


def test_gtex_cross_tissue_aging_and_lincs_l1000_concordance():
    cs = client.get("/api/v1/export/cross-source").json()
    assert cs["sources"]["tissue_aging_degs"]["rows"] == 559
    assert cs["sources"]["tissue_aging_degs"]["genes"] == 255
    assert cs["sources"]["tissue_aging_degs"]["discordant_genes"] == 72
    assert cs["sources"]["lincs_l1000_drugs"]["compounds"] == 587
    assert cs["sources"]["lincs_l1000_drugs"]["clinical_drugs"] == 246

    imm_sig = cs["organ_aging_signatures"]["immune"]
    assert len(imm_sig["up"]) == 57
    assert len(imm_sig["down"]) == 36

    # Cascade for dexamethasone surfaces empirical LINCS L1000 SASP suppression + cross-organ trade-offs
    dex = client.get("/api/v1/cascade", params={"compound": "dexamethasone", "depth": 2}).json()
    assert len(dex["summary"]["organ_aging_profile"]) >= 3
    lincs = dex["summary"]["lincs_empirical"]
    assert lincs is not None
    assert lincs["lincs_name"] == "Dexamethasone"
    assert lincs["senmayo_net"] >= 8
    assert "immune" in lincs["reverses_organs"]
    assert "brain" in lincs["aggravates_organs"]

    # Bidirectional DEG enrichment on GTEx immune aging returns both SIGNOR and empirical L1000 hits
    sig = client.post(
        "/api/v1/enrich/signature",
        json={"up_genes": imm_sig["up"], "down_genes": imm_sig["down"]},
    ).json()
    assert sig["summary"]["lincs_empirical_found"] >= 100
    assert len(sig["lincs_empirical_compounds"]) >= 10
    assert any(c["is_clinical"] and c["net_reversal"] >= 5 for c in sig["lincs_empirical_compounds"])
    assert any(c["lincs"] is not None for c in sig["reversing_compounds"])

    # Cross-organ drug balance endpoint: single audit & partner balancer
    zero_bal = client.get(
        "/api/v1/organs/drug-balance",
        params={"clinical_only": "true", "zero_aggravation": "true", "limit": 20},
    ).json()
    assert zero_bal["mode"] == "single_audit"
    assert zero_bal["summary"]["cross_organ_tradeoffs"] == 497
    assert zero_bal["summary"]["zero_aggravation_clinical"] == 16
    assert all(r["aggravated_count"] == 0 and r["is_clinical"] for r in zero_bal["rows"])

    dex_bal = client.get(
        "/api/v1/organs/drug-balance",
        params={"anchor": "dexamethasone", "clinical_only": "true", "limit": 10},
    ).json()
    assert dex_bal["mode"] == "partner_balance"
    assert dex_bal["anchor"]["lincs_name"] == "Dexamethasone"
    assert dex_bal["matched_partners"] >= 50
    assert any(
        p["partner"]["compound"] == "DOXYCYCLINE" and p["combined_aggravates"] == []
        for p in dex_bal["partners"]
    )

    # Risk check flags GTEx v8 cross-organ aging discordance on discordant genes (e.g. CXCL1)
    cxcl1_st = client.get("/api/v1/targets/CXCL1/risk-check", params={"action": "inhibit"}).json()
    assert cxcl1_st["blueprint"]["cross_organ_discordance_note"] is not None

    # Open Targets 26.09 drug pharmacovigilance, FDA FAERS overlap, and boxed/withdrawn exclusion
    assert cs["sources"]["drug_pharmacovigilance"]["compounds"] == 1117
    assert cs["sources"]["drug_pharmacovigilance"]["withdrawn"] == 31
    assert cs["sources"]["drug_pharmacovigilance"]["black_box_warning"] == 133

    rap = client.get("/api/v1/cascade", params={"compound": "rapamycin", "depth": 2}).json()
    pv = rap["summary"]["pharmacovigilance"]
    assert pv is not None and pv["black_box_warning"] is True
    assert pv["faers_total_signals"] >= 20 and pv["pgx_variant_count"] >= 50

    combo_pv = client.get(
        "/api/v1/cascade/combo",
        params={"a_compound": "sirolimus", "b_compound": "trametinib", "depth": 2},
    ).json()
    assert len(combo_pv["safety_audit"]["shared_faers_events"]) >= 1
    assert any("Black-Box Warning" in w for w in combo_pv["safety_audit"]["warnings"])

    clean_bal = client.get(
        "/api/v1/organs/drug-balance",
        params={"clinical_only": "true", "zero_aggravation": "true", "exclude_boxed_or_withdrawn": "true", "limit": 20},
    ).json()
    assert all(
        not (r["pv"] and (r["pv"]["withdrawn"] or r["pv"]["black_box_warning"]))
        for r in clean_bal["rows"]
    )

    # MetaMEx human exercise/inactivity + Gill 2022 OSKM reprogramming + ClinPGx shared PK/ADME pillar
    assert cs["sources"]["metamex_exercise"]["genes"] == 1052
    assert cs["sources"]["metamex_exercise"]["exercise_mimetic_drugs"] >= 90
    assert cs["sources"]["metamex_exercise"]["disuse_mimetic_drugs"] >= 70
    assert cs["sources"]["mptr_reprogramming"]["genes"] == 254
    assert rap["summary"]["lincs_empirical"]["exercise_concordance"]["flag"] == "disuse_mimetic"
    assert rap["summary"]["lincs_empirical"]["exercise_concordance"]["in_net"] <= -4

    combo_pk = client.get(
        "/api/v1/cascade/combo",
        params={"a_compound": "sirolimus", "b_compound": "tamoxifen", "depth": 2},
    ).json()
    assert "CYP3A4" in combo_pk["safety_audit"]["shared_pk_genes"]
    assert "ABCB1" in combo_pk["safety_audit"]["shared_pk_genes"]
    assert any("ClinPGx PK/ADME" in w for w in combo_pk["safety_audit"]["warnings"])

    ckb_st = client.get("/api/v1/targets/CKB/risk-check", params={"action": "activate"}).json()
    assert "MetaMEx" in (ckb_st["blueprint"]["human_intervention_note"] or "")
    assert "reversed by exercise" in (ckb_st["blueprint"]["human_intervention_note"] or "")
    assert "human_intervention_alignment" in sig and len(sig["human_intervention_alignment"]) == 4

    # SenePy 2025 in-vivo single-cell senescence + B3DB experimental BBB permeability
    assert cs["sources"]["senepy_single_cell"]["genes"] == 876
    assert cs["sources"]["senepy_single_cell"]["universal_human"] == 72
    assert cs["sources"]["senepy_single_cell"]["hippocampus_senescent"] == 178
    assert cs["sources"]["drug_bbb_permeability"]["compounds"] == 285
    assert dex["summary"]["bbb_permeability"]["bbb_class"] == "BBB+"
    assert rap["summary"]["bbb_permeability"]["bbb_class"] == "BBB-"
    akr_st = client.get("/api/v1/targets/AKR1B1/risk-check", params={"action": "inhibit"}).json()
    assert "SenePy 2025" in (akr_st["blueprint"]["senepy_note"] or "")
    bbb_brain = client.get(
        "/api/v1/organs/drug-balance",
        params={"organ": "brain", "bbb_filter": "BBB+", "clinical_only": "true", "limit": 10},
    ).json()
    assert bbb_brain["matched"] >= 3
    assert all(r["bbb"] and r["bbb"]["bbb_class"] == "BBB+" for r in bbb_brain["rows"])

    # Li 2025 single-cell human immune aging clocks + new target filters + Whole-Body Regimen Optimizer
    assert cs["sources"]["sc_immune_clocks"]["genes"] == 206
    assert cs["sources"]["sc_immune_clocks"]["divergent"] == 21
    t_sp = client.get("/api/v1/targets", params={"senepy": "universal", "limit": 100}).json()
    assert t_sp["total"] == 72 and any(r["symbol"] == "AKR1B1" for r in t_sp["rows"])
    t_iv = client.get("/api/v1/targets", params={"interventions": "mptr_oskm", "limit": 300}).json()
    assert t_iv["total"] == 254
    t_sc = client.get("/api/v1/targets", params={"sc_immune": "divergent", "limit": 50}).json()
    assert t_sc["total"] == 21 and any(r["symbol"] == "MIF" for r in t_sc["rows"])
    mif_rc = client.get("/api/v1/targets/MIF/risk-check", params={"action": "inhibit"}).json()
    assert "Li 2025" in (mif_rc["blueprint"]["sc_immune_clock_note"] or "")
    assert "lineage divergent" in (mif_rc["blueprint"]["sc_immune_clock_note"] or "")

    for g in ("whole_body", "brain_cns", "senomorphic"):
        reg = client.get("/api/v1/organs/regimens", params={"goal": g, "approved_only": "true", "limit": 5}).json()
        assert reg["goal"] == g
        assert reg["total_clean_pairs"] >= 5
        assert len(reg["regimens"]) >= (2 if g == "brain_cns" else 3)
        assert all(r["three_pillar_clean"] for r in reg["regimens"])
        if g == "brain_cns":
            assert all(r["bbb_brain_covered"] for r in reg["regimens"])
        if g == "whole_body":
            assert all(len(r["combined_aggravates"]) == 0 for r in reg["regimens"])

    # Shen 2024 nonlinear aging waves (Age ~44 & ~60) + SWISS100 centenarian plasma proteome + single-cell/wave enrichment
    assert cs["sources"]["nonlinear_aging_waves"]["genes"] == 668
    assert cs["sources"]["nonlinear_aging_waves"]["crest_44"] == 469
    assert cs["sources"]["nonlinear_aging_waves"]["crest_60"] == 280
    assert cs["sources"]["centenarian_proteome"]["genes"] == 78
    assert cs["sources"]["centenarian_proteome"]["youth_preserved"] == 22
    t_c60 = client.get("/api/v1/targets", params={"aging_wave": "crest_60_only", "limit": 100}).json()
    assert t_c60["total"] == 68 and any(r["symbol"] == "MTOR" for r in t_c60["rows"])
    t_yp = client.get("/api/v1/targets", params={"centenarian": "youth_preserved", "limit": 50}).json()
    assert t_yp["total"] == 22 and {"IL1A", "DPP4", "IL1RN"} <= {r["symbol"] for r in t_yp["rows"]}
    il1a_rc = client.get("/api/v1/targets/IL1A/risk-check", params={"action": "inhibit"}).json()
    assert "Shen 2024" in (il1a_rc["blueprint"]["aging_wave_note"] or "")
    assert "SWISS100" in (il1a_rc["blueprint"]["centenarian_note"] or "")
    enr_sw = client.post(
        "/api/v1/enrich",
        json={"genes": ["IL6", "IL1A", "IL1B", "MMP9", "CDKN1A", "DPP4", "IL1RN", "MIF", "AKR1B1", "GDF15", "TNF"]},
    ).json()
    assert len(enr_sw["single_cell_and_wave_enrichment"]) == 27
    assert any(r["id"] == "centenarian_youth" and r["overlap"] == 3 and r["fdr"] < 0.05 for r in enr_sw["single_cell_and_wave_enrichment"])

    # Kar 2022 UKB N=200,453 CHIP clonal hematopoiesis guard & Unified Human Drug Translational Scorecard
    assert cs["sources"]["chip_clonal_hematopoiesis"]["genes"] == 29
    assert cs["sources"]["chip_clonal_hematopoiesis"]["somatic_drivers"] == 16
    t_chip = client.get("/api/v1/targets", params={"chip": "somatic_driver", "limit": 50}).json()
    assert t_chip["total"] == 16 and {"DNMT3A", "PPM1D", "TP53", "ATM"} <= {r["symbol"] for r in t_chip["rows"]}
    dnmt_rc = client.get("/api/v1/targets/DNMT3A/risk-check", params={"action": "inhibit"}).json()
    assert "Kar 2022" in (dnmt_rc["blueprint"]["chip_note"] or "") and "5,844" in (dnmt_rc["blueprint"]["chip_note"] or "")

    dsc_rap = client.get("/api/v1/drugs/rapamycin")
    assert dsc_rap.status_code == 200
    dr = dsc_rap.json()
    assert dr["bbb_permeability"]["bbb_class"] == "BBB-"
    assert "CNS-sparing" in dr["bbb_permeability"]["advisory"]
    assert dr["non_human_models"]["nia_itp"]["verdict"] == "positive"
    assert dr["exercise_concordance"]["flag"] == "disuse_mimetic"

    dsc_md = client.get("/api/v1/drugs/rapamycin", params={"format": "markdown"})
    assert dsc_md.status_code == 200 and "# HALO Human Translational Drug Dossier:" in dsc_md.text
    dsc_ana = client.get("/api/v1/drugs/anakinra").json()
    assert dsc_ana["is_clinical"] is True and dsc_ana["non_oncology"] is True
    assert client.get("/api/v1/drugs/NO_SUCH_DRUG_XYZ").status_code == 404

    # Smer-Barreto 2023 experimental senolytics + Wang 2026 multi-ancestry organ clocks + Drug Compare API
    assert cs["sources"]["drug_senolytic_ground_truth"]["compounds"] == 280
    assert cs["sources"]["drug_senolytic_ground_truth"]["peer_reviewed"] == 13
    assert cs["sources"]["multi_ancestry_organ_clocks"]["genes"] == 284
    assert cs["sources"]["multi_ancestry_organ_clocks"]["any_clock_proteins"] == 29

    dsc_das = client.get("/api/v1/drugs/dasatinib").json()
    assert dsc_das["senolytic_status"]["senolytic_class"] == "peer_reviewed_senolytic"
    sen_bal = client.get("/api/v1/organs/drug-balance", params={"senolytic_filter": "peer_reviewed", "limit": 30}).json()
    assert sen_bal["matched"] == 12

    mac_t = client.get("/api/v1/targets", params={"plasma": "multi_ancestry_clock", "limit": 50}).json()
    assert mac_t["total"] == 29 and {"MAPT", "EFEMP1", "FGF21", "MMP9"} <= {r["symbol"] for r in mac_t["rows"]}
    mapt_rc = client.get("/api/v1/targets/MAPT/risk-check", params={"action": "inhibit"}).json()
    assert "Wang 2026" in (mapt_rc["blueprint"]["multi_ancestry_clock_note"] or "")

    cmp_res = client.get("/api/v1/drugs/compare", params={"a": "rapamycin", "b": "metformin"})
    assert cmp_res.status_code == 200
    assert cmp_res.json()["combined_lincs_organs"]["organ_scores"]["muscle"] == -7
    cmp_md = client.get("/api/v1/drugs/compare", params={"a": "dexamethasone", "b": "doxycycline", "format": "markdown"})
    assert cmp_md.status_code == 200 and "# HALO Head-to-Head Human Drug Comparison" in cmp_md.text
    assert client.get("/api/v1/drugs/compare", params={"a": "rapamycin", "b": "sirolimus"}).status_code == 422

    # Codd 2021 telomere length genetics + Kedlian 2024 human skeletal muscle single-cell atlas
    assert cs["sources"]["telomere_genetics"]["genes"] == 31
    assert cs["sources"]["telomere_genetics"]["rare_lof_sig"] == 8
    assert cs["sources"]["muscle_single_cell_aging"]["genes"] == 605
    assert cs["sources"]["muscle_single_cell_aging"]["musc_genes"] == 119

    tel_t = client.get("/api/v1/targets", params={"telomere": "rare_lof", "limit": 50}).json()
    assert tel_t["total"] == 8 and {"TERF1", "TERT", "POT1", "ATM"} <= {r["symbol"] for r in tel_t["rows"]}
    musc_t = client.get("/api/v1/targets", params={"muscle_sc": "musc", "limit": 200}).json()
    assert musc_t["total"] == 119

    terf1_rc = client.get("/api/v1/targets/TERF1/risk-check", params={"action": "inhibit"}).json()
    terf1_tnote = terf1_rc["blueprint"]["telomere_note"] or ""
    assert "Codd 2021" in terf1_tnote and "sarcoma OR 2.52" in terf1_tnote
    rictor_rc = client.get("/api/v1/targets/RICTOR/risk-check", params={"action": "inhibit"}).json()
    assert "Kedlian 2024" in (rictor_rc["blueprint"]["muscle_sc_note"] or "")

    # Basisty 2020 SASP Atlas + Gabitto 2024 SEA-AD + Human Aging Discovery Frontier
    assert cs["sources"]["sasp_secretome_proteomics"]["genes"] == 241
    assert cs["sources"]["sasp_secretome_proteomics"]["core_sasp"] == 44
    assert cs["sources"]["brain_vulnerable_neurons"]["genes"] == 384
    assert cs["sources"]["brain_vulnerable_neurons"]["dual_depleted"] == 43

    sasp_t = client.get("/api/v1/targets", params={"sasp_secretome": "core_sasp", "limit": 60}).json()
    assert sasp_t["total"] == 44 and {"AKR1B1", "GDF15", "HMGB1"} <= {r["symbol"] for r in sasp_t["rows"]}
    sea_t = client.get("/api/v1/targets", params={"brain_seaad": "dual_depleted", "limit": 60}).json()
    assert sea_t["total"] == 43 and "GRIK2" in {r["symbol"] for r in sea_t["rows"]}

    fr = client.get("/api/v1/discovery/frontier", params={"track": "all", "min_lines": 3, "max_fails": 0}).json()
    assert fr["summary"]["repurpose_total"] == 7 and fr["summary"]["novel_total"] >= 19
    assert {"AKR1B1", "EGLN1", "LGALS3"} <= {r["symbol"] for r in fr["repurpose_ready"]}
    assert {"PAPPA", "TGFBI", "CAVIN1"} <= {r["symbol"] for r in fr["novel_frontier"]}
    fr_md = client.get("/api/v1/discovery/frontier", params={"format": "markdown"})
    assert fr_md.status_code == 200 and "# HALO Human Aging Discovery Frontier Brief" in fr_md.text

    # Heart (Read 2024), Adipose (Whytock 2024), and Skin (Sole-Boldo 2020) single-cell aging atlases
    assert cs["sources"]["heart_single_cell_aging"]["genes"] == 238
    assert cs["sources"]["heart_single_cell_aging"]["cardiomyocyte_genes"] == 187
    assert cs["sources"]["heart_single_cell_aging"]["snatac_motif"] == 76
    assert cs["sources"]["adipose_single_cell_aging"]["genes"] == 191
    assert cs["sources"]["adipose_single_cell_aging"]["preadipocyte_genes"] == 114
    assert cs["sources"]["skin_single_cell_aging"]["genes"] == 137
    assert cs["sources"]["skin_single_cell_aging"]["bonferroni_sig"] == 83
    assert cs["summary"]["pan_organ_single_cell"]["covered_genes"] == 842
    assert cs["summary"]["pan_organ_single_cell"]["multi_organ_4plus"] == 81
    assert cs["summary"]["pan_organ_single_cell"]["all_6_organs"] == 4

    assert client.get("/api/v1/targets", params={"organ_sc": "heart_cardiomyocyte", "limit": 250}).json()["total"] == 187
    assert client.get("/api/v1/targets", params={"organ_sc": "adipose_preadipocyte", "limit": 200}).json()["total"] == 114
    assert client.get("/api/v1/targets", params={"organ_sc": "skin_proinf", "limit": 100}).json()["total"] == 57
    pan4 = client.get("/api/v1/targets", params={"organ_sc": "pan_organ_4plus", "limit": 120}).json()
    assert pan4["total"] == 81 and {"CTSB", "JUN", "MARCKS", "SOX4"} <= {r["symbol"] for r in pan4["rows"]}

    lg_rc = client.get("/api/v1/targets/LGALS3/risk-check", params={"action": "inhibit"}).json()
    assert "5/6 organs" in (lg_rc["blueprint"]["organ_sc_note"] or "")

    # 6 DNA source-code layers & DNA Editing / Gene Therapy Planner
    assert cs["sources"]["gene_dna_architecture"]["genes"] == 1060
    assert cs["sources"]["gene_dna_architecture"]["single_aav"] == 917
    assert cs["sources"]["gene_dna_architecture"]["dna_repair"] == 99
    assert cs["sources"]["gene_dna_architecture"]["progeroid"] == 35
    assert cs["sources"]["mtdna_genetics"]["genes"] == 65
    assert cs["sources"]["somatic_tissue_mutations"]["genes"] == 29
    assert cs["sources"]["mammal_somatic_rates"]["species"] == 15
    assert cs["sources"]["transient_reprogramming"]["genes"] == 128
    assert cs["sources"]["transient_reprogramming"]["fibroblast"] == 59
    assert cs["sources"]["transient_reprogramming"]["endothelial"] == 72
    assert cs["sources"]["transient_reprogramming"]["both_celltypes"] == 3
    assert cs["sources"]["transient_reprogramming"]["consensus_with_gill"] == 27
    assert cs["sources"]["mammal_longevity_evolution"]["genes"] == 146

    assert client.get("/api/v1/targets", params={"dna_layer": "dna_repair", "limit": 120}).json()["total"] == 99
    assert client.get("/api/v1/targets", params={"dna_layer": "consensus_reprog", "limit": 50}).json()["total"] == 27
    assert client.get("/api/v1/targets", params={"dna_layer": "somatic_stomach", "limit": 50}).json()["total"] == 29

    dna_plan = client.get("/api/v1/dna/planner", params={"q": "LMNA", "limit": 5}).json()
    assert dna_plan["summary"]["total_genes"] == 1060
    lmna_row = next(r for r in dna_plan["rows"] if r["symbol"] == "LMNA")
    assert lmna_row["dna_profile"] == "variant_locus"
    assert lmna_row["aav_fit"] == "single_aav"
    dna_md = client.get("/api/v1/dna/planner", params={"progeroid_only": True, "format": "markdown"})
    assert dna_md.status_code == 200 and "# HALO DNA & Genome Report" in dna_md.text
    lmna_rc = client.get("/api/v1/targets/LMNA/risk-check", params={"action": "inhibit"}).json()
    assert "Hutchinson-Gilford" in (lmna_rc["blueprint"]["dna_genome_note"] or "")

    # GRCh38 exon loci, ClinVar edit chemistry, aging CpGs, and 6-tissue normal somatic selection
    assert cs["sources"]["gene_exon_loci"]["genes"] == 1060
    assert cs["sources"]["gene_exon_loci"]["clinvar_total"] == 58265
    assert cs["sources"]["gene_exon_loci"]["clinvar_abe"] == 9042
    assert cs["sources"]["dna_variants_and_cpgs"]["markers"] == 4938
    assert cs["sources"]["dna_variants_and_cpgs"]["promoter_cpgs"] == 163
    assert cs["sources"]["dna_regulatory_ccres"]["elements"] == 23906
    assert cs["sources"]["dna_regulatory_ccres"]["genes"] == 1056
    assert cs["sources"]["dna_guide_designs"]["variants"] == 4403
    assert cs["sources"]["dna_guide_designs"]["be_zero_bystander"] == 1066
    assert cs["sources"]["pan_tissue_somatic_clones"]["tissues"] == 6
    assert cs["sources"]["pan_tissue_somatic_clones"]["genes"] == 72
    assert cs["sources"]["pan_tissue_somatic_clones"]["multi_tissue_genes"] == 30

    lmna_loc = client.get("/api/v1/dna/loci/LMNA").json()
    assert lmna_loc["exon_count"] == 12 and len(lmna_loc["exons"]) == 12
    assert lmna_loc["sites"][0]["id"] == "ClinVar:14500"
    assert "c.1824C>T" in lmna_loc["sites"][0]["label"]
    assert lmna_loc["sites"][0]["edit_class"] == "abe_compatible"
    assert lmna_loc["sites"][0]["guide"]["spacer"] == "GGTCCACCCACCTGGGCTCC"
    assert lmna_loc["sites"][0]["guide"]["pam"] == "TGA"
    assert lmna_loc["sites"][0]["guide"]["win_pos"] == 6
    assert lmna_loc["sites"][0]["guide"]["bystanders"] == 0
    assert len(lmna_loc["ccres"]) >= 10
    assert any(c["cls"] == "PLS" for c in lmna_loc["ccres"])

    som_multi = client.get("/api/v1/dna/planner", params={"somatic_tissue": "multi_tissue", "limit": 50}).json()
    assert som_multi["total"] == 30
    assert {"ARID1A", "PPM1D", "TP53"} <= {r["symbol"] for r in som_multi["rows"]}

    base_ed = client.get("/api/v1/dna/planner", params={"base_editable_only": True, "limit": 5}).json()
    assert base_ed["total"] == 435

    for tbl in ("gene-exon-loci", "dna-variants-and-cpgs", "dna-regulatory-ccres", "dna-guide-designs", "pan-tissue-somatic-clones"):
        resp = client.get(f"/api/v1/export/cross-source/{tbl}.tsv")
        assert resp.status_code == 200 and len(resp.text.splitlines()) > 100
