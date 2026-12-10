"""Prepare Open Targets 26.09 / ChEMBL (CC0 1.0) clinical drug mechanism-of-action directionality.

Queries the Open Targets Platform GraphQL API across all 255 clinical-stage HALO aging
targets to extract ChEMBL actionType polarity (inhibitor/antagonist vs agonist/activator)
for every clinical candidate acting directly on each target. Enables automated concordance
checks against human causal aging direction (SMR), senescence polarity and plasma aging
trajectories.

Writes: data/sources/drug_moa.tsv
"""
from __future__ import annotations

import csv
import hashlib
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
IND_FILE = SOURCES / "clinical_indications.tsv"
OUT_PATH = SOURCES / "drug_moa.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY = """
query($ensemblIds: [String!]!) {
  targets(ensemblIds: $ensemblIds) {
    id
    approvedSymbol
    drugAndClinicalCandidates {
      rows {
        maxClinicalStage
        drug {
          id
          name
          mechanismsOfAction {
            rows {
              actionType
              mechanismOfAction
              targets { id }
            }
          }
        }
      }
    }
  }
}
"""

STAGE_RANK = {
    "APPROVAL": 6,
    "PHASE_4": 5,
    "PHASE_3": 4,
    "PHASE_2_3": 3,
    "PHASE_2": 3,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "EARLY_PHASE_1": 1,
}

INHIBITORY_ACTIONS = {
    "INHIBITOR",
    "ANTAGONIST",
    "BLOCKER",
    "NEGATIVE ALLOSTERIC MODULATOR",
    "NEGATIVE MODULATOR",
    "INVERSE AGONIST",
    "DEGRADER",
    "DISRUPTING AGENT",
    "SEQUESTERING AGENT",
    "ANTISENSE INHIBITOR",
    "RNAI INHIBITOR",
    "RELEASING AGENT",
}

ACTIVATING_ACTIONS = {
    "AGONIST",
    "ACTIVATOR",
    "POSITIVE ALLOSTERIC MODULATOR",
    "POSITIVE MODULATOR",
    "PARTIAL AGONIST",
    "OPENER",
    "STABILISER",
}


def gql_post(ensembl_ids: list[str]) -> list[dict]:
    payload = json.dumps({"query": QUERY, "variables": {"ensemblIds": ensembl_ids}}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-drug-moa/1.0"},
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(str(data["errors"]))
            return data["data"]["targets"]
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return []


def clean_field(text: str) -> str:
    return " ".join((text or "").replace("|", "/").replace(";;", "; ").replace("\t", " ").split())


def main() -> None:
    targets: list[tuple[str, str, str]] = []
    with IND_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            targets.append((row["entrez"], row["symbol"], row["ensembl_id"]))

    ens_ids = [ens for _, _, ens in targets]
    fetched: dict[str, dict] = {}
    batch_size = 35
    for i in range(0, len(ens_ids), batch_size):
        chunk = ens_ids[i : i + batch_size]
        for item in gql_post(chunk):
            fetched[item["id"]] = item
        print(f"Fetched {min(i + batch_size, len(ens_ids))}/{len(ens_ids)} clinical targets")

    out_rows: list[dict[str, str]] = []
    summary = {"inhibitor_only": 0, "agonist_only": 0, "bidirectional": 0, "modulator_other": 0}
    for entrez, symbol, ens in sorted(targets, key=lambda x: (x[1], int(x[0]))):
        t = fetched.get(ens)
        if not t:
            continue
        inhib_drugs: list[tuple[int, str, str]] = []
        activ_drugs: list[tuple[int, str, str]] = []
        other_drugs: list[tuple[int, str, str]] = []
        action_types: set[str] = set()
        seen_drugs: set[str] = set()

        for row in (t.get("drugAndClinicalCandidates") or {}).get("rows") or []:
            drug = row.get("drug") or {}
            dname = clean_field(drug.get("name") or "")
            stage = (row.get("maxClinicalStage") or "").strip()
            if not dname or dname in seen_drugs:
                continue
            moa_rows = (drug.get("mechanismsOfAction") or {}).get("rows") or []
            matched_actions: list[str] = []
            for m in moa_rows:
                t_ids = {x.get("id") for x in (m.get("targets") or [])}
                if ens in t_ids and m.get("actionType"):
                    matched_actions.append(str(m["actionType"]).strip().upper())
            if not matched_actions:
                continue
            seen_drugs.add(dname)
            for a in matched_actions:
                action_types.add(a)
            srank = STAGE_RANK.get(stage, 0)
            is_inh = any(a in INHIBITORY_ACTIONS for a in matched_actions)
            is_act = any(a in ACTIVATING_ACTIONS for a in matched_actions)
            primary_action = matched_actions[0]
            if is_inh:
                inhib_drugs.append((-srank, dname, f"{dname}[{primary_action}|{stage}]"))
            if is_act:
                activ_drugs.append((-srank, dname, f"{dname}[{primary_action}|{stage}]"))
            if not is_inh and not is_act:
                other_drugs.append((-srank, dname, f"{dname}[{primary_action}|{stage}]"))

        if not (inhib_drugs or activ_drugs or other_drugs):
            continue
        if inhib_drugs and activ_drugs:
            direction = "bidirectional"
        elif inhib_drugs:
            direction = "inhibitor_only"
        elif activ_drugs:
            direction = "agonist_only"
        else:
            direction = "modulator_other"
        summary[direction] += 1

        inhib_drugs.sort()
        activ_drugs.sort()
        other_drugs.sort()

        out_rows.append(
            {
                "entrez": entrez,
                "symbol": symbol,
                "ensembl_id": ens,
                "moa_direction": direction,
                "inhibitor_count": str(len(inhib_drugs)),
                "agonist_count": str(len(activ_drugs)),
                "other_moa_count": str(len(other_drugs)),
                "action_types": "|".join(sorted(action_types)),
                "top_inhibitors": ";;".join(x[2] for x in inhib_drugs[:5]),
                "top_agonists": ";;".join(x[2] for x in activ_drugs[:5]),
            }
        )

    fieldnames = [
        "entrez", "symbol", "ensembl_id", "moa_direction",
        "inhibitor_count", "agonist_count", "other_moa_count",
        "action_types", "top_inhibitors", "top_agonists",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    digest = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    print(f"Wrote {len(out_rows)} targets to {OUT_PATH}")
    print(f"SHA-256: {digest}")
    print("Summary:", summary)


if __name__ == "__main__":
    main()
