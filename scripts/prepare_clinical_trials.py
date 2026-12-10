"""Prepare ClinicalTrials.gov v2 (Public Domain) aging and age-disease trial outcomes for HALO targets.

Queries the official U.S. National Library of Medicine ClinicalTrials.gov REST API v2
for interventional clinical trials of drugs targeting HALO's 255 clinical-stage aging
genes across aging/senescence/frailty/sarcopenia and major age-related diseases, capturing:
  - Total interventional trials and direct aging/frailty/senescence trial counts
  - Status breakdown (active/recruiting, completed, terminated/withdrawn/suspended)
  - Structured trial-failure classification from whyStopped (safety/toxicity, lack of
    efficacy, enrollment/accrual, funding/business)
  - Verifiable NCT identifiers for direct inspection on ClinicalTrials.gov

Writes: data/sources/clinical_trials.tsv
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
IND_FILE = SOURCES / "clinical_indications.tsv"
OT_FILE = SOURCES / "opentargets_targets.tsv"
SIGNOR_FILE = SOURCES / "signor_human.tsv"
OUT_PATH = SOURCES / "clinical_trials.tsv"
API_URL = "https://clinicaltrials.gov/api/v2/studies"

COND_QUERY = (
    'aging OR ageing OR senescence OR frailty OR sarcopenia OR longevity '
    'OR "Alzheimer" OR "Parkinson" OR "pulmonary fibrosis" OR "heart failure" '
    'OR atherosclerosis OR osteoarthritis OR "type 2 diabetes" '
    'OR "chronic kidney disease" OR osteoporosis OR "macular degeneration"'
)

AGING_SPECIFIC_RE = re.compile(
    r"\b(aging|ageing|senescen\w*|frailty|sarcopen\w*|longevity|healthspan|"
    r"geroprotect\w*|senolytic\w*|biological age|epigenetic age|immunosenescen\w*|"
    r"older adults?|elderly)\b",
    re.IGNORECASE,
)

AGE_DISEASE_RE = re.compile(
    r"\b(alzheimer\w*|parkinson\w*|dementia|cognitive decline|mild cognitive impairment|"
    r"pulmonary fibrosis|heart failure|atherosclerosis|coronary artery|myocardial infarction|"
    r"osteoarthritis|type\s*2 diabetes|type\s*ii diabetes|chronic kidney disease|diabetic nephropathy|"
    r"osteoporosis|macular degeneration|presbycusis|cataract)\b",
    re.IGNORECASE,
)

PEDIATRIC_RE = re.compile(
    r"\b(pediatric|paediatric|children|childhood|infants?|neonat\w*|adolescents?)\b",
    re.IGNORECASE,
)

ENDOGENOUS_SKIP = {
    "GLUCOSE", "INSULIN", "CHOLESTEROL", "DOPAMINE", "SEROTONIN", "MELATONIN",
    "HISTAMINE", "EPINEPHRINE", "NOREPINEPHRINE", "CORTISOL", "TESTOSTERONE",
    "PROGESTERONE", "ESTRADIOL", "ESTROGEN", "OXYGEN", "ETHANOL", "HYDROGEN",
    "CALCIUM", "POTASSIUM", "SODIUM", "MAGNESIUM", "IRON", "ZINC", "COPPER",
    "GLUTAMATE", "GLYCINE", "LEUCINE", "ARGININE", "TAURINE", "CREATINE",
    "NICOTINE", "CAFFEINE", "ASPARTATE", "CYSTEINE", "METHIONINE", "CITRATE",
    "LACTATE", "PYRUVATE", "ACETATE", "PALMITATE", "OLEATE", "RETINOIC",
    "BIOTIN", "FOLATE", "NIACIN", "THIAMINE", "RIBOFLAVIN", "ASCORBATE",
    "PHOSPHATIDIC ACID", "ANDROGEN",
}

SALT_SUFFIXES = (
    "DIHYDROCHLORIDE", "HYDROCHLORIDE", "MONOHYDRATE", "DIHYDRATE", "TRIHYDRATE",
    "DIMALEATE", "MALEATE", "MESYLATE", "TOSYLATE", "BESYLATE", "FUMARATE",
    "SUCCINATE", "TARTRATE", "PHOSPHATE", "SULFATE", "SULPHATE", "CITRATE",
    "ACETATE", "PROPIONATE", "DIPROPIONATE", "VALERATE", "FUROATE", "BROMIDE",
    "CHLORIDE", "DISODIUM", "TRISODIUM", "SODIUM", "POTASSIUM", "CALCIUM",
    "MAGNESIUM", "ANHYDROUS", "MEGLUMINE", "TROMETHAMINE", "OLAMINE",
    "HEMIHYDRATE", "ESYLATE", "LACTATE", "GLUCONATE", "NITRATE", "OXIDE",
)

ACTIVE_STATUSES = {
    "RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION",
}
STOPPED_STATUSES = {"TERMINATED", "WITHDRAWN", "SUSPENDED"}

PHASE_RANK = {
    "PHASE4": 5,
    "PHASE3": 4,
    "PHASE2": 3,
    "PHASE1": 2,
    "EARLY_PHASE1": 1,
}

SAFETY_NEGATION_RE = re.compile(
    r"(data\s+safety\s+monitoring\s+board|safety\s+monitoring\s+(board|committee)|"
    r"not\s+(due\s+to|related\s+to|based\s+on|for|because\s+of)\s+(a\s+|any\s+)?safety|"
    r"non[- ]safety\s+related|"
    r"(assessment|evaluation|analysis|endpoint|profile)\s+of\s+safety|"
    r"no\s+safety\s+(concern|issue|signal|reason)|unrelated\s+to\s+safety|"
    r"without\s+safety\s+(concern|issue))",
    re.IGNORECASE,
)
SAFETY_RE = re.compile(
    r"\b(safety|toxic\w*|adverse|tolerab\w*|side effect|dlt|dose[- ]limiting|"
    r"sae|death|mortality|hepatotox\w*|cardiotox\w*|neurotox\w*|bleeding|infection)\b",
    re.IGNORECASE,
)
EFFICACY_RE = re.compile(
    r"\b(efficacy|futil\w*|lack of effect|no benefit|primary endpoint|ineffective|"
    r"failed to meet|did not meet|insufficient activity|benefit[- ]risk|inferior)\b",
    re.IGNORECASE,
)
ENROLLMENT_RE = re.compile(
    r"\b(accrual|enroll\w*|recruit\w*|few patients|slow|covid|pandemic|feasible|feasibility|"
    r"lack of participants|no longer looking for participants|unable to recruit|low rate|staff|"
    r"investigator left|pi left)\b",
    re.IGNORECASE,
)
FUNDING_RE = re.compile(
    r"\b(fund\w*|sponsor|strategic|business|commercial|financial|resource|budget|"
    r"grant|supply|drug availability|discontinu\w* product|portfolio|priorit\w*|billing|administrative)\b",
    re.IGNORECASE,
)


def clean_text(text: str, limit: int = 120) -> str:
    s = " ".join((text or "").replace("|", "/").replace("\t", " ").replace("\r", " ").replace("\n", " ").split())
    s = s.replace("\u2014", " - ").replace("\u2013", "-").replace("\u00b7", ",")
    s = s.replace("[", "(").replace("]", ")").replace(";;", "; ")
    if len(s) > limit:
        s = s[: limit - 3].rstrip() + "..."
    return s


def normalize_drug_name(raw: str) -> str:
    name = raw.strip().upper()
    if not name:
        return ""
    changed = True
    while changed:
        changed = False
        for suffix in SALT_SUFFIXES:
            token = " " + suffix
            if name.endswith(token) and len(name) > len(token) + 2:
                name = name[: -len(token)].strip()
                changed = True
    return name


def classify_stop_reason(reason: str) -> str:
    if not reason:
        return "unspecified"
    cleaned = SAFETY_NEGATION_RE.sub(" ", reason)
    if SAFETY_RE.search(cleaned):
        return "safety_toxicity"
    if EFFICACY_RE.search(cleaned):
        return "lack_of_efficacy"
    if ENROLLMENT_RE.search(cleaned):
        return "enrollment_accrual"
    if FUNDING_RE.search(cleaned):
        return "funding_business"
    return "other"


def fetch_drug_trials(drug: str) -> list[dict]:
    params = urllib.parse.urlencode(
        {
            "query.intr": f'"{drug}"',
            "query.cond": COND_QUERY,
            "filter.advanced": "AREA[StudyType]INTERVENTIONAL",
            "pageSize": 100,
            "fields": (
                "NCTId,BriefTitle,OverallStatus,Phase,WhyStopped,"
                "Condition,InterventionName,StartDate"
            ),
        }
    )
    url = f"{API_URL}?{params}"
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "HALO-Aging-Atlas/1.0 (https://github.com/bioassembly/halo)"},
            )
            with urllib.request.urlopen(req, timeout=30) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
            studies = payload.get("studies") or []
            drug_pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(drug) + r"(?![A-Za-z0-9])", re.IGNORECASE)
            matched: list[dict] = []
            for st in studies:
                ps = st.get("protocolSection") or {}
                id_mod = ps.get("identificationModule") or {}
                nct = (id_mod.get("nctId") or "").strip()
                if not nct:
                    continue
                interventions = (ps.get("armsInterventionsModule") or {}).get("interventions") or []
                intr_names = [str(i.get("name") or "") for i in interventions]
                if not any(drug_pat.search(n) for n in intr_names):
                    continue
                status_mod = ps.get("statusModule") or {}
                status = (status_mod.get("overallStatus") or "").strip()
                why = clean_text(status_mod.get("whyStopped") or "", limit=140)
                phases = (ps.get("designModule") or {}).get("phases") or []
                best_phase = max(phases, key=lambda p: PHASE_RANK.get(p, 0), default="NA")
                title = clean_text(id_mod.get("briefTitle") or "", limit=95)
                conditions = [str(c) for c in ((ps.get("conditionsModule") or {}).get("conditions") or [])]
                cond_blob = " ".join([title] + conditions)
                if PEDIATRIC_RE.search(cond_blob):
                    continue
                is_aging_specific = bool(AGING_SPECIFIC_RE.search(cond_blob))
                is_age_disease = bool(AGE_DISEASE_RE.search(cond_blob))
                if not is_aging_specific and not is_age_disease:
                    continue
                matched.append(
                    {
                        "nct": nct,
                        "drug": drug,
                        "status": status,
                        "phase": best_phase,
                        "why_stopped": why,
                        "stop_category": classify_stop_reason(why) if status in STOPPED_STATUSES else "",
                        "aging_specific": is_aging_specific,
                        "title": title,
                    }
                )
            return matched
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return []


def load_target_drugs() -> list[tuple[str, str, list[str]]]:
    ot_drugs: dict[str, list[str]] = {}
    all_symbols: dict[str, str] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            all_symbols[row["entrez"]] = row["symbol"]
            drugs: list[str] = []
            for part in (row.get("top_clinical_drugs") or "").split("|"):
                raw = part.split("[")[0].strip()
                norm = normalize_drug_name(raw)
                if norm and len(norm) >= 4 and norm not in ENDOGENOUS_SKIP and norm not in drugs:
                    drugs.append(norm)
            ot_drugs[row["entrez"]] = drugs

    signor_drugs: dict[str, list[str]] = {}
    if SIGNOR_FILE.exists():
        with SIGNOR_FILE.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("type_a") not in ("chemical", "smallmolecule"):
                    continue
                if (row.get("direct") or "").strip().upper() != "YES":
                    continue
                raw = (row.get("entity_a") or "").strip()
                # Skip IUPAC formulas with parentheses, commas, or long numeric prefixes
                if not raw or any(ch in raw for ch in "(),[]+") or len(raw) > 26:
                    continue
                norm = normalize_drug_name(raw)
                if not norm or len(norm) < 5 or norm in ENDOGENOUS_SKIP:
                    continue
                if re.fullmatch(r"[A-Z][A-Z0-9 -]{4,24}", norm):
                    entrez_b = row.get("entrez_b") or ""
                    if entrez_b:
                        signor_drugs.setdefault(entrez_b, [])
                        if norm not in signor_drugs[entrez_b]:
                            signor_drugs[entrez_b].append(norm)

    seen_entrez: set[str] = set()
    targets: list[tuple[str, str, list[str]]] = []
    with IND_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            entrez = row["entrez"]
            seen_entrez.add(entrez)
            symbol = row["symbol"]
            drugs: list[str] = []
            for norm in signor_drugs.get(entrez, []):
                if norm not in drugs:
                    drugs.append(norm)
            for col in ("top_non_oncology_drugs", "top_oncology_only_drugs"):
                for part in (row.get(col) or "").split("|"):
                    raw = part.split("(")[0].strip()
                    norm = normalize_drug_name(raw)
                    if norm and len(norm) >= 4 and norm not in ENDOGENOUS_SKIP and norm not in drugs:
                        drugs.append(norm)
            for norm in ot_drugs.get(entrez, []):
                if norm not in drugs:
                    drugs.append(norm)
            targets.append((entrez, symbol, drugs[:15]))

    # Also include HALO targets with curated SIGNOR drug modulators (e.g. PRKAA2 -> metformin)
    for entrez, s_drugs in sorted(signor_drugs.items()):
        if entrez in seen_entrez or entrez not in all_symbols:
            continue
        targets.append((entrez, all_symbols[entrez], s_drugs[:6]))
    return targets


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare ClinicalTrials.gov v2 aging trial outcomes for HALO.")
    parser.add_argument("--cache", type=Path, default=None, help="Optional JSON cache path for per-drug API results.")
    parser.add_argument("--workers", type=int, default=6, help="Concurrent API workers (default: 6).")
    args = parser.parse_args()

    targets = load_target_drugs()
    unique_drugs = sorted({d for _, _, drugs in targets for d in drugs})
    print(f"Targets: {len(targets)}, unique normalized clinical drugs: {len(unique_drugs)}")

    drug_results: dict[str, list[dict]] = {}
    if args.cache and args.cache.exists():
        drug_results = json.loads(args.cache.read_text(encoding="utf-8"))
        print(f"Loaded {len(drug_results)} cached drug queries from {args.cache}")

    missing = [d for d in unique_drugs if d not in drug_results]
    if missing:
        print(f"Querying ClinicalTrials.gov v2 for {len(missing)} drugs ({args.workers} workers)...")
        done = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(fetch_drug_trials, drug): drug for drug in missing}
            for fut in concurrent.futures.as_completed(futures):
                drug = futures[fut]
                drug_results[drug] = fut.result()
                done += 1
                if done % 50 == 0 or done == len(missing):
                    print(f"  completed {done}/{len(missing)} drugs")
        if args.cache:
            args.cache.parent.mkdir(parents=True, exist_ok=True)
            args.cache.write_text(json.dumps(drug_results), encoding="utf-8")

    out_rows: list[dict[str, str]] = []
    totals = {"targets_with_trials": 0, "targets_aging_specific": 0, "targets_stopped": 0, "safety_stopped": 0, "efficacy_stopped": 0}
    for entrez, symbol, drugs in sorted(targets, key=lambda item: (item[1], int(item[0]))):
        by_nct: dict[str, dict] = {}
        matched_drugs: list[str] = []
        for drug in drugs:
            trials = drug_results.get(drug) or []
            if trials and drug not in matched_drugs:
                matched_drugs.append(drug)
            for tr in trials:
                nct = tr["nct"]
                entry = dict(tr)
                entry["stop_category"] = (
                    classify_stop_reason(entry.get("why_stopped") or "")
                    if entry.get("status") in STOPPED_STATUSES
                    else ""
                )
                if nct not in by_nct:
                    by_nct[nct] = entry
                else:
                    if entry["aging_specific"] and not by_nct[nct]["aging_specific"]:
                        by_nct[nct] = entry
        studies = list(by_nct.values())
        if not studies:
            continue
        totals["targets_with_trials"] += 1
        aging_specific = sum(1 for s in studies if s["aging_specific"])
        active = sum(1 for s in studies if s["status"] in ACTIVE_STATUSES)
        completed = sum(1 for s in studies if s["status"] == "COMPLETED")
        stopped_list = [s for s in studies if s["status"] in STOPPED_STATUSES]
        stopped = len(stopped_list)
        safety_stopped = sum(1 for s in stopped_list if s["stop_category"] == "safety_toxicity")
        efficacy_stopped = sum(1 for s in stopped_list if s["stop_category"] == "lack_of_efficacy")
        enroll_fund_stopped = sum(
            1 for s in stopped_list if s["stop_category"] in ("enrollment_accrual", "funding_business")
        )
        if aging_specific:
            totals["targets_aging_specific"] += 1
        if stopped:
            totals["targets_stopped"] += 1
        if safety_stopped:
            totals["safety_stopped"] += 1
        if efficacy_stopped:
            totals["efficacy_stopped"] += 1

        max_phase = max((s["phase"] for s in studies), key=lambda p: PHASE_RANK.get(p, 0), default="NA")

        # Prioritize direct aging-specific trials, then safety/efficacy stopped, then active/completed high-phase
        def sample_sort_key(s: dict) -> tuple:
            cat_prio = 0 if s["stop_category"] in ("safety_toxicity", "lack_of_efficacy") else 1
            active_prio = 0 if s["status"] in ACTIVE_STATUSES else (1 if s["status"] == "COMPLETED" else 2)
            return (
                0 if s["aging_specific"] else 1,
                cat_prio,
                active_prio,
                -PHASE_RANK.get(s["phase"], 0),
                s["nct"],
            )

        sample_trials = sorted(studies, key=sample_sort_key)[:6]
        sample_ncts = ";;".join(
            f"{s['nct']}[{s['status']}|{s['phase']}|{'AGING' if s['aging_specific'] else 'AGE_DISEASE'}|{s['drug']}|{clean_text(s['title'], 95)}]"
            for s in sample_trials
        )

        # Prioritize informative whyStopped notes (safety & efficacy first)
        stop_rank = {"safety_toxicity": 0, "lack_of_efficacy": 1, "enrollment_accrual": 2, "funding_business": 3, "other": 4, "unspecified": 5}
        stopped_with_why = sorted(
            [s for s in stopped_list if s["why_stopped"]],
            key=lambda s: (stop_rank.get(s["stop_category"], 9), 0 if s["aging_specific"] else 1, s["nct"]),
        )[:4]
        why_samples = ";;".join(
            f"{s['nct']}[{s['stop_category']}|{s['drug']}]: {clean_text(s['why_stopped'], 140)}"
            for s in stopped_with_why
        )

        out_rows.append(
            {
                "entrez": entrez,
                "symbol": symbol,
                "matched_drugs": "|".join(matched_drugs[:6]),
                "total_trials": str(len(studies)),
                "aging_specific_trials": str(aging_specific),
                "active_trials": str(active),
                "completed_trials": str(completed),
                "stopped_trials": str(stopped),
                "safety_stopped": str(safety_stopped),
                "efficacy_stopped": str(efficacy_stopped),
                "enrollment_or_funding_stopped": str(enroll_fund_stopped),
                "max_phase": max_phase,
                "sample_ncts": sample_ncts,
                "why_stopped_samples": why_samples,
            }
        )

    fieldnames = [
        "entrez", "symbol", "matched_drugs", "total_trials", "aging_specific_trials",
        "active_trials", "completed_trials", "stopped_trials", "safety_stopped",
        "efficacy_stopped", "enrollment_or_funding_stopped", "max_phase",
        "sample_ncts", "why_stopped_samples",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    digest = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    print(f"Wrote {len(out_rows)} target rows to {OUT_PATH}")
    print(f"SHA-256: {digest}")
    print("Summary:", totals)


if __name__ == "__main__":
    main()
