"""Zero-dependency read-only Python client for HALO snapshots and RO-Crate 1.1 TSV tables."""
from __future__ import annotations

import csv
import io
import json
import urllib.request
from pathlib import Path

from halo_aging.discovery_frontier import compute_discovery_frontier
from halo_aging.dna_planner import compute_dna_plan, dna_plan_markdown
from halo_aging.drug_scorecard import build_drug_scorecard, compare_drugs
from halo_aging.organ_balance import optimize_aging_regimens, organ_drug_balance
from halo_aging.stress_test import stress_test_target

DEFAULT_REMOTE_BASE = "https://bioassembly.github.io/halo/data"


class HaloClient:
    """Query HALO's cross-source index and 27 RO-Crate 1.1 TSV tables locally or over HTTPS."""

    def __init__(self, base: str | Path = DEFAULT_REMOTE_BASE, *, timeout: int = 30) -> None:
        raw = str(base)
        self._local: Path | None = Path(raw) if Path(raw).exists() else None
        self._url: str = raw.rstrip("/")
        self._timeout: int = timeout
        self._cross_source: dict | None = None
        self._dna_loci: dict | None = None

    def _read_text(self, rel_path: str) -> str:
        if self._local is not None:
            return (self._local / rel_path).read_text(encoding="utf-8")
        req = urllib.request.Request(
            f"{self._url}/{rel_path}",
            headers={"User-Agent": "halo-aging-python/1.0"},
        )
        with urllib.request.urlopen(req, timeout=self._timeout) as resp:
            return resp.read().decode("utf-8")

    def cross_source(self) -> dict:
        """Load and cache cross-source.json."""
        if self._cross_source is None:
            self._cross_source = json.loads(self._read_text("cross-source.json"))
        return self._cross_source

    def sources(self) -> dict:
        """Return pinned source metadata from cross-source.json."""
        return self.cross_source()["sources"]

    def table(self, name: str) -> list[dict[str, str]]:
        """Load any RO-Crate TSV table by stem (e.g. 'drug-moa', 'human-aging-transcriptomics')."""
        fname = name if name.endswith(".tsv") else f"{name}.tsv"
        return list(csv.DictReader(io.StringIO(self._read_text(fname)), delimiter="\t"))

    def gene(self, symbol_or_entrez: str) -> dict | None:
        """Return the full multi-omic profile for a human gene symbol or NCBI Gene ID."""
        needle = symbol_or_entrez.strip().upper()
        for entrez, prof in self.cross_source()["gene_profiles"].items():
            if prof["symbol"].upper() == needle or entrez == needle:
                return {"entrez": entrez, **prof}
        return None

    def query_targets(
        self,
        *,
        non_oncology_only: bool = False,
        non_essential_only: bool = False,
        zero_safety_flags: bool = False,
        plasma_aligned: bool = False,
        no_trial_failures: bool = False,
        causal_only: bool = False,
        structure: str = "",
        single_cell: str = "",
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
        plasma: str = "",
        telomere: str = "",
        muscle_sc: str = "",
        sasp_secretome: str = "",
        brain_seaad: str = "",
        organ_sc: str = "",
        dna_layer: str = "",
    ) -> list[dict]:
        """Filter HALO's 1,060 human aging targets using transparent translational criteria."""
        out: list[dict] = []
        for entrez, prof in self.cross_source()["gene_profiles"].items():
            clin = prof.get("clinical") or {}
            if non_oncology_only and clin.get("indication_scope") not in ("non_oncology_approved", "non_oncology_clinical"):
                continue
            if non_essential_only and clin.get("is_essential") is not False:
                continue
            if zero_safety_flags and (clin.get("safety_liability_count", 0) > 0 or clin.get("is_cancer_driver")):
                continue
            dm = prof.get("drug_moa") or {}
            if plasma_aligned and dm.get("plasma_alignment") not in ("counter_aging", "bidirectional_choice"):
                continue
            ct = prof.get("clinical_trials") or {}
            if no_trial_failures and (ct.get("safety_stopped", 0) > 0 or ct.get("efficacy_stopped", 0) > 0):
                continue
            if causal_only and not prof.get("causal_genetics"):
                continue
            st = prof.get("structure") or {}
            if structure in ("well_ordered", "mixed_domain", "highly_disordered") and st.get("structural_class") != structure:
                continue
            if structure == "has_pdb" and not (st.get("pdb_count", 0) > 0):
                continue
            sc = prof.get("single_cell") or {}
            if single_cell == "low_cardio_neuro":
                cells = sc.get("cells") or {}
                if not sc or cells.get("cardiomyocytes", 999.0) >= 10.0 or cells.get("brain_neurons", 999.0) >= 10.0:
                    continue
            elif single_cell and sc.get("breadth") != single_cell and sc.get("dominant_lineage") != single_cell:
                continue
            if has_gendr and not prof.get("gendr"):
                continue
            tx = prof.get("aging_transcriptomics") or {}
            if transcriptomics == "replicated_blood" and not tx.get("blood_direction"):
                continue
            if transcriptomics in ("replicated_up", "replicated_down") and tx.get("blood_direction") != transcriptomics:
                continue
            if transcriptomics == "brain_aging" and not tx.get("brain_direction"):
                continue
            if transcriptomics == "gtex_multi_tissue" and tx.get("gtex_age_tissue_count", 0) < 3:
                continue
            if transcriptomics == "heteroscedastic" and not tx.get("age_heteroscedasticity"):
                continue
            if transcriptomics == "plasma_discordant" and tx.get("plasma_mrna_concordance") != "discordant":
                continue
            ep = prof.get("epigenetic_methylation") or {}
            if methylation == "any" and not ep:
                continue
            if methylation == "mortality_ewas" and not (ep.get("mortality_cpgs", 0) > 0):
                continue
            if methylation == "horvath_clock" and not ep.get("horvath_cpgs"):
                continue
            if methylation == "cage_clock" and not (ep.get("cage_clock_count", 0) > 0):
                continue
            if methylation == "linear_age" and not (ep.get("linear_age_cpgs", 0) > 0):
                continue
            if methylation == "nonlinear_age" and not (ep.get("nonlinear_age_cpgs", 0) > 0):
                continue
            ukb = prof.get("ukb_pqtl") or {}
            if pqtl == "any" and not ukb:
                continue
            if pqtl == "cis_pqtl" and not ukb.get("has_cis_pqtl"):
                continue
            if pqtl == "gtex_coloc" and not (ukb.get("gtex_coloc_count", 0) > 0):
                continue
            if pqtl == "sex_dimorphic" and not ukb.get("sex_dimorphic"):
                continue
            if pqtl == "ukb_age_up" and ukb.get("age_direction") != "increases":
                continue
            if pqtl == "ukb_age_down" and ukb.get("age_direction") != "decreases":
                continue
            ps = prof.get("perturbseq") or {}
            if perturbseq == "any" and not ps:
                continue
            if perturbseq == "rpe1_non_cancer" and not ps.get("has_rpe1_non_cancer"):
                continue
            if perturbseq == "strong_hit" and not ps.get("strong_transcriptome_hit"):
                continue
            if perturbseq == "sasp_suppressor" and not (ps.get("senmayo_net_suppression", 0) > 0):
                continue
            if perturbseq == "sasp_inducer" and not (ps.get("senmayo_net_suppression", 0) < 0):
                continue
            if perturbseq == "signor_validated" and not (ps.get("signor_concordant", 0) > 0):
                continue
            sp = prof.get("senepy") or {}
            if senepy == "any" and not sp:
                continue
            if senepy == "universal" and not sp.get("universal_human"):
                continue
            if senepy == "hippocampus" and not sp.get("hippocampus_senescent"):
                continue
            if senepy == "multi_tissue" and not (sp.get("tissue_count", 0) >= 2):
                continue
            hiv = prof.get("human_interventions") or {}
            mm_mods = (hiv.get("metamex") or {}).get("modalities") or {}
            mm_rel = (hiv.get("metamex") or {}).get("aging_relation") or ""
            if interventions == "metamex_tr" and "tr" not in mm_mods:
                continue
            if interventions == "metamex_in" and "in" not in mm_mods:
                continue
            if interventions == "reverses_muscle_aging" and "reversed_by_exercise" not in mm_rel:
                continue
            if interventions == "mptr_oskm" and not hiv.get("mptr_state"):
                continue
            sic = prof.get("sc_immune_clock") or {}
            if sc_immune == "any" and not sic:
                continue
            if sc_immune == "multi_lineage" and not (sic.get("lineage_count", 0) >= 2):
                continue
            if sc_immune == "accelerates" and sic.get("direction") != "accelerates_immune_age":
                continue
            if sc_immune == "youthful" and sic.get("direction") != "youthful_immune":
                continue
            if sc_immune == "divergent" and sic.get("direction") != "lineage_divergent":
                continue
            aw = prof.get("aging_wave") or {}
            if aging_wave == "any" and not aw:
                continue
            if aging_wave == "crest_44" and not aw.get("crest_44"):
                continue
            if aging_wave == "crest_60" and not aw.get("crest_60"):
                continue
            if aging_wave == "crest_44_only" and aw.get("wave_class") != "crest_44_only":
                continue
            if aging_wave == "crest_60_only" and aw.get("wave_class") != "crest_60_only":
                continue
            if aging_wave == "both_crests" and aw.get("wave_class") != "both_44_and_60":
                continue
            if aging_wave == "rapid_rise_60" and aw.get("trajectory_pattern") != "rapid_rise_60":
                continue
            if aging_wave == "rapid_drop_60" and aw.get("trajectory_pattern") != "rapid_drop_60":
                continue
            cp = prof.get("centenarian_proteome") or {}
            if centenarian == "any" and not cp:
                continue
            if centenarian == "youth_preserved" and cp.get("centenarian_class") != "youth_preserved":
                continue
            if centenarian == "shared_geriatric_aging" and cp.get("centenarian_class") != "shared_geriatric_aging":
                continue
            if centenarian == "centenarian_extreme" and cp.get("centenarian_class") != "centenarian_extreme":
                continue
            if centenarian == "replicated_3sites" and not cp.get("replicated_3sites"):
                continue
            ch = prof.get("chip") or {}
            if chip == "any" and not ch:
                continue
            if chip == "somatic_driver" and not (ch.get("somatic_carriers", 0) > 0):
                continue
            if chip == "germline_prioritized" and not (ch.get("magma_gw_sig") or ch.get("st31_prioritized")):
                continue
            pb = prof.get("plasma_biomarker") or {}
            mac = prof.get("multi_ancestry_clock") or {}
            if plasma == "any" and not pb:
                continue
            if plasma == "increases" and pb.get("direction") != "increases":
                continue
            if plasma == "decreases" and pb.get("direction") != "decreases":
                continue
            if plasma == "organ_clock" and not pb.get("organ_clock"):
                continue
            if plasma == "protage" and not pb.get("protage"):
                continue
            if plasma == "multi_ancestry_clock" and not (mac.get("in_organ_clock") or mac.get("in_organismal_clock")):
                continue
            tg = prof.get("telomere_genetics") or {}
            if telomere == "any" and not tg:
                continue
            if telomere == "causal_prioritized" and not tg.get("causal_prioritized"):
                continue
            if telomere == "rare_lof" and tg.get("rare_lof_sig") not in ("bonferroni", "nominal"):
                continue
            if telomere == "cancer_lengthening" and tg.get("pleiotropy_flag") != "cancer_lengthening_risk":
                continue
            if telomere == "attrition_shortening" and tg.get("pleiotropy_flag") != "attrition_cad_fibrosis_risk":
                continue
            msc = prof.get("muscle_sc") or {}
            if muscle_sc == "any" and not msc:
                continue
            if muscle_sc == "musc" and not msc.get("musc_direction"):
                continue
            if muscle_sc == "myofibers" and not msc.get("myofiber_direction"):
                continue
            if muscle_sc == "nmj" and not msc.get("nmj_changed"):
                continue
            if muscle_sc in ("stroma", "vascular", "immune") and muscle_sc.capitalize() not in (msc.get("compartments") or {}):
                continue
            ss = prof.get("sasp_secretome") or {}
            if sasp_secretome == "any" and not ss:
                continue
            if sasp_secretome == "core_sasp" and not ss.get("core_sasp_3inducers"):
                continue
            if sasp_secretome == "exosome_up" and not ss.get("exosome_up"):
                continue
            if sasp_secretome == "secreted_up" and not (ss.get("n_up_conditions", 0) > 0):
                continue
            if sasp_secretome == "depleted" and ss.get("sasp_class") != "senescence_depleted":
                continue
            bs = prof.get("brain_seaad") or {}
            if brain_seaad == "any" and not bs:
                continue
            if brain_seaad == "dual_enriched" and bs.get("neuron_vulnerability") != "dual_enriched":
                continue
            if brain_seaad == "dual_depleted" and bs.get("neuron_vulnerability") != "dual_depleted":
                continue
            if brain_seaad == "enriched" and bs.get("neuron_vulnerability") not in ("dual_enriched", "sst_or_pvalb_enriched"):
                continue
            if brain_seaad == "depleted" and bs.get("neuron_vulnerability") not in ("dual_depleted", "sst_or_pvalb_depleted"):
                continue
            if brain_seaad == "microglia_plaque" and not bs.get("is_microglia_plaque"):
                continue
            if brain_seaad == "interferon_brain" and not bs.get("is_interferon_brain"):
                continue
            if brain_seaad == "ad_gwas" and not bs.get("is_ad_gwas"):
                continue
            if organ_sc:
                hs = prof.get("heart_sc") or {}
                ads = prof.get("adipose_sc") or {}
                sks = prof.get("skin_sc") or {}
                sc_n = prof.get("sc_organ_count") or 0
                match_osc = (
                    (organ_sc == "heart_any" and bool(hs))
                    or (organ_sc == "heart_cardiomyocyte" and bool(hs.get("cardiomyocyte_dir")))
                    or (organ_sc == "heart_fibroblast" and bool(hs.get("fibroblast_dir")))
                    or (organ_sc == "heart_vascular" and bool(hs.get("vascular_dir")))
                    or (organ_sc == "heart_atac" and bool(hs.get("in_snatac_motif")))
                    or (organ_sc == "adipose_any" and bool(ads))
                    or (organ_sc == "adipose_preadipocyte" and bool(ads.get("preadipocyte_dir")))
                    or (organ_sc == "adipose_mature" and bool(ads.get("adipocyte_dir")))
                    or (organ_sc == "adipose_stem" and bool(ads.get("stem_dir")))
                    or (organ_sc == "adipose_vascular" and bool(ads.get("vascular_dir")))
                    or (organ_sc == "skin_any" and bool(sks))
                    or (organ_sc == "skin_reticular" and bool(sks.get("reticular_dir")))
                    or (organ_sc == "skin_proinf" and bool(sks.get("proinf_dir")))
                    or (organ_sc == "skin_papillary" and bool(sks.get("papillary_dir")))
                    or (organ_sc == "skin_mesenchymal" and bool(sks.get("mesenchymal_dir")))
                    or (organ_sc == "pan_organ_4plus" and sc_n >= 4)
                    or (organ_sc == "pan_organ_5plus" and sc_n >= 5)
                )
                if not match_osc:
                    continue
            if dna_layer:
                da = prof.get("dna_arch") or {}
                mt = prof.get("mtdna_genetics")
                stis = prof.get("somatic_tissue")
                trep = prof.get("transient_reprogramming")
                mevo = prof.get("mammal_evolution")
                hiv_m = (prof.get("human_interventions") or {}).get("mptr_state")
                match_dna = (
                    (dna_layer == "single_aav" and da.get("aav_fit") == "single_aav")
                    or (dna_layer == "dna_repair" and bool(da.get("is_dna_repair")))
                    or (dna_layer == "chromatin" and bool(da.get("is_chromatin")))
                    or (dna_layer == "progeroid" and bool(da.get("progeroid_syndromes")))
                    or (dna_layer == "mtdna" and bool(mt or da.get("is_mito_biogenesis")))
                    or (dna_layer == "somatic_stomach" and bool(stis))
                    or (dna_layer == "sarkar_reprog" and bool(trep))
                    or (dna_layer == "consensus_reprog" and bool(trep and hiv_m))
                    or (dna_layer == "mammal_constrained" and bool(mevo and mevo.get("evolution_class") in ("constrained_long_lived", "dual_longevity_signal")))
                    or (dna_layer == "mammal_accelerated" and bool(mevo and mevo.get("evolution_class") in ("accelerated_long_lived", "dual_longevity_signal")))
                )
                if not match_dna:
                    continue
            out.append({"entrez": entrez, **prof})
        out.sort(key=lambda r: (-r.get("layer_count", 0), r["symbol"]))
        return out

    def stress_test(self, gene: str, *, action: str = "inhibit") -> dict:
        """Run the deterministic 10-point adversarial stress test and trial blueprint offline."""
        return stress_test_target(self.cross_source(), gene, action=action)

    def organ_drug_balance(
        self,
        *,
        anchor: str = "",
        organ: str = "",
        clinical_only: bool = False,
        non_oncology_only: bool = False,
        zero_aggravation: bool = False,
        exclude_high_risk: bool = False,
        exclude_boxed_or_withdrawn: bool = False,
        bbb_filter: str = "",
        senolytic_filter: str = "",
        limit: int = 30,
    ) -> dict:
        """Audit LINCS L1000 cross-organ aging trade-offs or solve for organ-balancing partners."""
        return organ_drug_balance(
            self.cross_source(),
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

    def optimize_regimens(
        self,
        *,
        goal: str = "whole_body",
        approved_only: bool = True,
        non_oncology_only: bool = False,
        exclude_boxed_or_withdrawn: bool = True,
        limit: int = 15,
    ) -> dict:
        """Solve optimal 3-pillar-safe 2-drug human clinical aging regimens across 10 organs."""
        return optimize_aging_regimens(
            self.cross_source(),
            goal=goal,
            approved_only=approved_only,
            non_oncology_only=non_oncology_only,
            exclude_boxed_or_withdrawn=exclude_boxed_or_withdrawn,
            limit=limit,
        )

    def drug_scorecard(self, compound: str) -> dict:
        """Build a unified human translational scorecard and Markdown dossier for any HALO compound."""
        return build_drug_scorecard(self.cross_source(), compound)

    def compare_drugs(self, compound_a: str, compound_b: str) -> dict:
        """Compare any two HALO compounds head-to-head with 3-pillar safety and combined organ balance."""
        return compare_drugs(self.cross_source(), compound_a, compound_b)

    def discovery_frontier(
        self,
        *,
        track: str = "all",
        max_fails: int = 0,
        min_lines: int = 3,
        limit: int = 30,
    ) -> dict:
        """Compute Track 1 repurposing vs Track 2 un-drugged novel-drug aging discovery frontier."""
        return compute_discovery_frontier(
            self.cross_source(),
            track=track,
            max_fails=max_fails,
            min_lines=min_lines,
            limit=limit,
        )

    def dna_planner(
        self,
        *,
        profile: str = "",
        regime: str = "",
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
        organ_enhancer: str = "",
        mammal_evo: str = "",
        q: str = "",
        limit: int = 50,
    ) -> dict:
        """Query HALO's DNA & genome evidence profiles offline."""
        res = compute_dna_plan(
            self.cross_source(),
            profile=profile,
            regime=regime,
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
            organ_enhancer=organ_enhancer,
            mammal_evo=mammal_evo,
            q=q,
            limit=limit,
        )
        res["markdown"] = dna_plan_markdown(res)
        return res

    def dna_locus(self, symbol: str) -> dict:
        """Fetch GRCh38 canonical exons, ClinVar/LongevityMap/CpG markers, and pan-tissue somatic clones for one gene."""
        if self._dna_loci is None:
            self._dna_loci = json.loads(self._read_text("dna-loci.json"))
        loci = self._dna_loci
        needle = symbol.strip().upper()
        hit = next((k for k in loci if k.upper() == needle), None)
        if not hit:
            raise LookupError(f"No DNA locus found for gene: {symbol}")
        prof = next((p for p in (self.cross_source().get("gene_profiles") or {}).values() if p["symbol"].upper() == needle), None)
        return {
            "symbol": hit,
            **loci[hit],
            "pan_tissue_somatic": (prof or {}).get("pan_tissue_somatic") or [],
        }
