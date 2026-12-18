"""Prepare NIH LINCS L1000 human small-molecule perturbation signatures matched to HALO compounds.

Downloads (or reads cached) Ma'ayan Lab SigCom LINCS / Enrichr
`LINCS_L1000_Chem_Pert_Consensus_Sigs` GMT library derived from NIH LINCS L1000 Phase I/II
human cell-line transcriptomic perturbation profiles (NCBI GEO GSE92742 / GSE70138), verifies
SHA-256 checksum, matches HALO's clinical drugs (Open Targets / ChEMBL), SIGNOR 4.0 chemical
modulators, and DrugAge geroprotectors, and computes per-compound:
- HALO aging genes empirically upregulated and downregulated in human cells
- SenMayo SASP empirical net suppression (senmayo_down - senmayo_up)
- 10-organ GTEx v8 empirical aging reversal vs aggravation profile

Citations:
- Subramanian et al. (2017), A Next Generation Connectivity Map: L1000 Platform and the First
  1,000,000 Profiles, Cell 171:1437-1452, doi:10.1016/j.cell.2017.10.049
- Evangelista et al. (2022), SigCom LINCS: data and metadata search engine for a million gene
  expression signatures, Nucleic Acids Research 50:W697-W709, doi:10.1093/nar/gkac328

Writes: data/sources/lincs_l1000_drugs.tsv
"""
from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
DRUG_MOA_FILE = SOURCES / "drug_moa.tsv"
SIGNOR_FILE = SOURCES / "signor_human.tsv"
DRUGAGE_FILE = SOURCES / "drugage.csv"
SENMAYO_FILE = SOURCES / "senmayo_human.tsv"
TISSUE_AGING_FILE = SOURCES / "tissue_aging_degs.tsv"
SYNONYMS_FILE = ROOT / "data" / "seed" / "synonyms.json"
OUT_PATH = SOURCES / "lincs_l1000_drugs.tsv"

ARCHIVE_URL = (
    "https://maayanlab.cloud/Enrichr/geneSetLibrary"
    "?mode=text&libraryName=LINCS_L1000_Chem_Pert_Consensus_Sigs"
)
EXPECTED_ARCHIVE_SHA256 = "bf0cd48341a75ad708f644af827b7aa779b3930563934963f3540209e732a103"

ORGANS = (
    "brain",
    "heart",
    "vascular",
    "lung",
    "liver",
    "kidney",
    "muscle",
    "adipose",
    "immune",
    "skin",
)

STAGE_RANK = {
    "APPROVAL": 5,
    "PHASE_4": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 2,
    "PHASE_2": 2,
    "PHASE_1_2": 1,
    "PHASE_1": 1,
}

_SALT_SUFFIX_RE = re.compile(
    r"\s+(?:anhydrous|hydrochloride|dihydrochloride|mesylate|dimesylate|maleate|sodium|disodium|"
    r"potassium|sulfate|citrate|carbonate|fumarate|tartrate|tosylate|calcium|acetate|benzoate|"
    r"phosphate|pamoate|pidolate|propanediol|l-proline|hemifumarate|succinate|malate|besylate|"
    r"bromide|chloride|nitrate|gluconate|lactate|oxalate|triflate|tromethamine|olamine|meglumine)$",
    re.IGNORECASE,
)

# Exact curated INN / research-code equivalences where ChEMBL or SIGNOR uses one identifier
# and LINCS L1000 uses the other.
EXACT_INN_ALIASES = {
    "sirolimus": "rapamycin",
    "rapamycin": "sirolimus",
    "acetylsalicylic acid": "aspirin",
    "alpelisib": "byl-719",
    "navitoclax": "abt-263",
    "venetoclax": "abt-199",
    "selinexor": "kpt-330",
    "baricitinib": "incb028050",
    "ruxolitinib": "incb018424",
    "tofacitinib": "cp-690550",
    "upadacitinib": "abt-494",
    "palbociclib": "pd-0332991",
    "abemaciclib": "ly2835219",
    "ribociclib": "lee011",
    "trametinib": "gsk1120212",
    "cobimetinib": "gdc-0973",
    "selumetinib": "azd6244",
    "olaparib": "azd2281",
    "panobinostat": "lbh589",
    "romidepsin": "fk228",
    "belinostat": "pxd101",
    "entinostat": "ms-275",
    "dactolisib": "nvp-bez235",
    "pictilisib": "gdc-0941",
    "idelalisib": "cal-101",
    "copanlisib": "bay-80-6946",
    "capivasertib": "azd5363",
    "ipatasertib": "gdc-0068",
    "afuresertib": "gsk2110183",
    "uprosertib": "gsk2141795",
    "sapanisertib": "mln0128",
    "vistusertib": "azd2014",
    "lenalidomide": "cc-5013",
    "pomalidomide": "cc-4047",
    "bortezomib": "ps-341",
    "carfilzomib": "pr-171",
    "ixazomib": "mln2238",
    "ibrutinib": "pci-32765",
    "acalabrutinib": "acp-196",
    "osimertinib": "azd9291",
    "crizotinib": "pf-02341066",
    "cabozantinib": "xl184",
    "vandetanib": "zd6474",
    "regorafenib": "bay-73-4506",
    "lenvatinib": "e7080",
    "axitinib": "ag-013736",
    "enzastaurin": "ly317615",
    "sotrastaurin": "aeb071",
    "ruboxistaurin": "ly333531",
    "danusertib": "pha-739358",
    "alisertib": "mln8237",
    "barasertib": "azd1152-hqpa",
    "volasertib": "bi-6727",
    "dinaciclib": "sch-727965",
    "flavopiridol": "alvocidib",
    "defactinib": "vs-6063",
    "birinapant": "tl32711",
    "idasanutlin": "rg7388",
    "fostamatinib": "r406",
    "fedratinib": "tg101348",
    "momelotinib": "cyt387",
    "pacritinib": "sb1518",
    "filgotinib": "glpg0634",
    "peficitinib": "asp015k",
}


def canonical_compound_key(raw: str) -> str:
    k = raw.strip().lower()
    for _ in range(2):
        nxt = _SALT_SUFFIX_RE.sub("", k).strip()
        if nxt == k or len(nxt) < 4:
            break
        k = nxt
    return k


def norm_alnum(raw: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", raw.lower())


def load_gmt_bytes() -> bytes:
    local_override = os.environ.get("HALO_LINCS_L1000_GMT")
    if local_override:
        raw = Path(local_override).read_bytes()
    else:
        req = urllib.request.Request(
            ARCHIVE_URL,
            headers={"User-Agent": "HALO-prepare-lincs-l1000/1.0"},
        )
        with urllib.request.urlopen(req, timeout=120) as resp:
            raw = resp.read()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != EXPECTED_ARCHIVE_SHA256:
        raise RuntimeError(
            f"LINCS_L1000_Chem_Pert_Consensus_Sigs SHA-256 mismatch: expected {EXPECTED_ARCHIVE_SHA256}, got {actual_sha}"
        )
    return raw


def load_halo_genes() -> dict[str, str]:
    genes: dict[str, str] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = row["symbol"].strip()
            if sym:
                genes[sym.upper()] = sym
    return genes


def load_senmayo_genes(halo_genes: dict[str, str]) -> set[str]:
    out: set[str] = set()
    with SENMAYO_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = (row.get("halo_symbol") or row.get("senmayo_symbol") or "").strip().upper()
            if sym in halo_genes:
                out.add(halo_genes[sym])
    return out


def load_organ_aging_signatures() -> dict[str, dict[str, set[str]]]:
    sigs: dict[str, dict[str, set[str]]] = {o: {"up": set(), "down": set()} for o in ORGANS}
    if not TISSUE_AGING_FILE.is_file():
        return sigs
    with TISSUE_AGING_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            org = row["organ"].strip()
            sym = row["symbol"].strip()
            direction = row["direction"].strip()
            if org in sigs and direction == "up_with_age":
                sigs[org]["up"].add(sym)
            elif org in sigs and direction == "down_with_age":
                sigs[org]["down"].add(sym)
    return sigs


def load_compound_synonyms() -> dict[str, list[str]]:
    alias_graph: dict[str, set[str]] = defaultdict(set)
    if SYNONYMS_FILE.is_file():
        data = json.loads(SYNONYMS_FILE.read_text(encoding="utf-8"))
        for entry in data.get("synonyms", []):
            if entry.get("type") != "Compound":
                continue
            members = [canonical_compound_key(entry["canonical"])] + [
                canonical_compound_key(v) for v in entry.get("variants", [])
            ]
            members = [m for m in members if m]
            for a in members:
                for b in members:
                    if a != b:
                        alias_graph[a].add(b)
    for a, b in EXACT_INN_ALIASES.items():
        alias_graph[a].add(b)
        alias_graph[b].add(a)
    return {k: sorted(v) for k, v in alias_graph.items()}


def load_halo_compounds() -> dict[str, dict]:
    """Collect all HALO clinical drugs, SIGNOR chemical modulators, and DrugAge compounds."""
    entries: dict[str, dict] = {}

    def register(name: str, source_tag: str, stage: str = "") -> None:
        clean = name.strip()
        if not clean:
            return
        key = canonical_compound_key(clean)
        if not key:
            return
        rec = entries.get(key)
        if rec is None:
            entries[key] = {
                "compound_key": key,
                "halo_compound": clean,
                "sources": {source_tag},
                "max_stage": stage,
            }
            return
        rec["sources"].add(source_tag)
        if STAGE_RANK.get(stage, 0) > STAGE_RANK.get(rec["max_stage"], 0):
            rec["max_stage"] = stage
        # Prefer clinical drug name over DrugAge/SIGNOR when higher priority
        if source_tag == "clinical":
            if (
                "clinical" not in rec["sources"]
                or STAGE_RANK.get(stage, 0) >= STAGE_RANK.get(rec["max_stage"], 0)
                and len(clean) < len(rec["halo_compound"])
            ):
                rec["halo_compound"] = clean

    # 1. Open Targets / ChEMBL clinical drugs from drug_moa.tsv + opentargets_targets.tsv
    with DRUG_MOA_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            for col in ("top_inhibitors", "top_agonists"):
                raw = (row.get(col) or "").strip()
                if not raw:
                    continue
                for chunk in raw.split(";;"):
                    m = re.match(r"^(.+?)\[([^|\]]+)\|([^\]]+)\]$", chunk.strip())
                    if m:
                        register(m.group(1).strip().upper(), "clinical", m.group(3).strip())

    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            raw = (row.get("top_clinical_drugs") or "").strip()
            if not raw:
                continue
            for m in re.finditer(r"([^|]+?)\[([^|\]]+)\|([^\]]+)\]", raw):
                register(m.group(1).strip().upper(), "clinical", m.group(2).strip())

    # 2. SIGNOR 4.0 chemical modulators
    with SIGNOR_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("type_a") or "").strip().lower() in ("smallmolecule", "chemical"):
                register((row.get("entity_a") or "").strip(), "signor")

    # 3. HAGR DrugAge longevity compounds
    with DRUGAGE_FILE.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh):
            nm = (row.get("compound_name") or "").strip()
            if nm:
                register(nm, "drugage")

    return entries


def main() -> None:
    raw = load_gmt_bytes()
    halo_genes = load_halo_genes()
    senmayo_genes = load_senmayo_genes(halo_genes)
    organ_sigs = load_organ_aging_signatures()
    aliases = load_compound_synonyms()
    halo_compounds = load_halo_compounds()

    # Parse LINCS L1000 consensus signatures restricted to HALO genes
    lincs_sigs: dict[str, dict] = defaultdict(lambda: {"name": "", "up": set(), "down": set()})
    for line in raw.decode("utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        hdr = parts[0].strip()
        if hdr.endswith(" Up"):
            name, direction = hdr[:-3].strip(), "up"
        elif hdr.endswith(" Down"):
            name, direction = hdr[:-5].strip(), "down"
        else:
            continue
        key = canonical_compound_key(name)
        rec = lincs_sigs[key]
        if not rec["name"]:
            rec["name"] = name
        for tok in parts[2:]:
            gu = tok.strip().upper()
            if gu in halo_genes:
                rec[direction].add(halo_genes[gu])

    lincs_by_alnum = {norm_alnum(k): k for k in lincs_sigs if len(norm_alnum(k)) >= 3}

    def match_lincs_key(comp_key: str) -> str | None:
        candidates = [comp_key] + aliases.get(comp_key, [])
        for cand in candidates:
            if cand in lincs_sigs:
                return cand
            an = norm_alnum(cand)
            if an in lincs_by_alnum:
                return lincs_by_alnum[an]
        return None

    # Deduplicate when two HALO keys (e.g. sirolimus and rapamycin) resolve to the same LINCS signature
    by_lincs: dict[str, dict] = {}
    for comp_key, entry in sorted(halo_compounds.items()):
        lk = match_lincs_key(comp_key)
        if not lk:
            continue
        sig = lincs_sigs[lk]
        up_genes = sorted(sig["up"] - sig["down"])
        down_genes = sorted(sig["down"] - sig["up"])
        if not up_genes and not down_genes:
            continue

        existing = by_lincs.get(lk)
        if existing is not None:
            existing["sources"].update(entry["sources"])
            if STAGE_RANK.get(entry["max_stage"], 0) > STAGE_RANK.get(existing["max_stage"], 0):
                existing["max_stage"] = entry["max_stage"]
                existing["halo_compound"] = entry["halo_compound"]
                existing["compound_key"] = comp_key
            existing["alt_keys"].add(comp_key)
            continue

        by_lincs[lk] = {
            "compound_key": comp_key,
            "alt_keys": {comp_key},
            "halo_compound": entry["halo_compound"],
            "lincs_name": sig["name"],
            "sources": set(entry["sources"]),
            "max_stage": entry["max_stage"],
            "up_genes": up_genes,
            "down_genes": down_genes,
        }

    out_rows: list[dict] = []
    for rec in by_lincs.values():
        up_set = set(rec["up_genes"])
        dn_set = set(rec["down_genes"])
        sm_dn = len(dn_set & senmayo_genes)
        sm_up = len(up_set & senmayo_genes)
        sm_net = sm_dn - sm_up

        organ_scores: list[str] = []
        rev_organs: list[str] = []
        agg_organs: list[str] = []
        for org in ORGANS:
            o_up = organ_sigs[org]["up"]
            o_dn = organ_sigs[org]["down"]
            rev = len(o_up & dn_set) + len(o_dn & up_set)
            agg = len(o_up & up_set) + len(o_dn & dn_set)
            net = rev - agg
            if net != 0:
                sign = "+" if net > 0 else ""
                organ_scores.append(f"{org}:{sign}{net}")
            if net >= 2:
                rev_organs.append(org)
            elif net <= -2:
                agg_organs.append(org)

        # Preserve canonical source order
        src_order = [s for s in ("clinical", "signor", "drugage") if s in rec["sources"]]
        alt_list = sorted(k for k in rec["alt_keys"] if k != rec["compound_key"])
        out_rows.append({
            "compound_key": rec["compound_key"],
            "alt_keys": "|".join(alt_list),
            "halo_compound": rec["halo_compound"],
            "lincs_name": rec["lincs_name"],
            "catalog_sources": "|".join(src_order),
            "max_stage": rec["max_stage"],
            "up_count": len(rec["up_genes"]),
            "down_count": len(rec["down_genes"]),
            "senmayo_down": sm_dn,
            "senmayo_up": sm_up,
            "senmayo_net": sm_net,
            "gtex_organ_scores": "|".join(organ_scores),
            "reverses_organs": "|".join(rev_organs),
            "aggravates_organs": "|".join(agg_organs),
            "up_genes": "|".join(rec["up_genes"]),
            "down_genes": "|".join(rec["down_genes"]),
        })

    out_rows.sort(
        key=lambda r: (
            "clinical" not in r["catalog_sources"],
            -STAGE_RANK.get(r["max_stage"], 0),
            r["compound_key"],
        )
    )

    fields = [
        "compound_key",
        "alt_keys",
        "halo_compound",
        "lincs_name",
        "catalog_sources",
        "max_stage",
        "up_count",
        "down_count",
        "senmayo_down",
        "senmayo_up",
        "senmayo_net",
        "gtex_organ_scores",
        "reverses_organs",
        "aggravates_organs",
        "up_genes",
        "down_genes",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    n_clin = sum(1 for r in out_rows if "clinical" in r["catalog_sources"])
    n_sig = sum(1 for r in out_rows if "signor" in r["catalog_sources"])
    n_da = sum(1 for r in out_rows if "drugage" in r["catalog_sources"])
    n_tradeoff = sum(1 for r in out_rows if r["reverses_organs"] and r["aggravates_organs"])

    print(f"Wrote {len(out_rows)} LINCS L1000 matched HALO compounds to {OUT_PATH}")
    print(f"SHA256: {sha}")
    print(f"Breakdown: clinical={n_clin}, signor={n_sig}, drugage={n_da}, cross-organ trade-offs={n_tradeoff}")
    top_sasp = sorted(out_rows, key=lambda r: (-r["senmayo_net"], -r["senmayo_down"], r["compound_key"]))[:10]
    print("Top empirical SenMayo SASP suppressors:")
    for r in top_sasp:
        print(f"  {r['halo_compound']:24s} ({r['catalog_sources']:16s}) SASP -{r['senmayo_down']}/+{r['senmayo_up']} (net {r['senmayo_net']:+d})  rev=[{r['reverses_organs']}]  agg=[{r['aggravates_organs']}]")
    tradeoffs = [r for r in out_rows if r["reverses_organs"] and r["aggravates_organs"] and "clinical" in r["catalog_sources"]][:8]
    print("Sample clinical drugs with empirical cross-organ trade-offs:")
    for r in tradeoffs:
        print(f"  {r['halo_compound']:24s} ({r['max_stage']:10s}) rev=[{r['reverses_organs']}]  agg=[{r['aggravates_organs']}]")


if __name__ == "__main__":
    main()
