#!/usr/bin/env python3
"""Ingest GTEx v8 human age-associated alternative splicing events across 46 tissues (GRCh38, CC BY 4.0).

Produces:
  data/sources/human_aging_splicing.tsv (65th pinned HALO open-license source, CC BY 4.0)
  Statistically significant (adj.P < 0.05) age-altered SUPPA2 alternative splicing events
  (Skipped Exon SE, Retained Intron RI, Alt 5'/3' splice sites A5/A3, Alt First/Last exons AF/AL,
  Mutually Exclusive exons MX) across 46 GTEx v8 human tissues mapped to HALO aging genes with
  exact GRCh38 coordinates, tissue counts, and direction with human age.

Upstream source:
  García-Pérez et al. (2023), Cell Genomics 3(2):100244 (doi:10.1016/j.xgen.2022.100244, PMID:36924903)
  Zenodo record 10.5281/zenodo.6797627 (Data_set_6.rds, CC BY 4.0).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import struct
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE_DIR = ROOT / ".cache" / "mele_gtex_splicing"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OUT_TSV = SOURCES / "human_aging_splicing.tsv"
MANIFEST_PATH = SOURCES / "manifest.json"
ZENODO_URL = "https://zenodo.org/api/records/6797627/files/Data_set_6.rds/content"

EVENT_LABELS = {
    "SE": "Skipped exon",
    "RI": "Retained intron",
    "A5": "Alternative 5' splice site",
    "A3": "Alternative 3' splice site",
    "AF": "Alternative first exon",
    "AL": "Alternative last exon",
    "MX": "Mutually exclusive exon",
}


class RdsReader:
    """Minimal pure-Python R XDR v3 RDS reader for standard lists/data.frames."""

    def __init__(self, data: bytes) -> None:
        self.data = data
        self.pos = 0
        self.refs: list = []

    def i32(self) -> int:
        v = struct.unpack_from(">i", self.data, self.pos)[0]
        self.pos += 4
        return v

    def u32(self) -> int:
        v = struct.unpack_from(">I", self.data, self.pos)[0]
        self.pos += 4
        return v

    def read_bytes(self, n: int) -> bytes:
        b = self.data[self.pos : self.pos + n]
        self.pos += n
        return b

    def read_length(self) -> int:
        n = self.i32()
        if n == -1:
            return (self.u32() << 32) | self.u32()
        return n

    def read_rds(self):
        magic = self.read_bytes(2)
        if magic != b"X\n":
            raise ValueError(f"Unexpected RDS header: {magic!r}")
        fmt_ver = self.i32()
        self.i32()
        self.i32()
        if fmt_ver >= 3:
            self.read_bytes(self.i32())
        return self.read_item()

    def read_item(self):
        flags = self.u32()
        sxptype = flags & 0xFF
        has_attr = bool(flags & (1 << 9))
        has_tag = bool(flags & (1 << 10))
        if sxptype == 254:
            return None
        if sxptype == 255:
            idx = flags >> 8
            if idx == 0:
                idx = self.i32()
            return self.refs[idx - 1]
        if sxptype == 1:
            name = self.read_item()
            self.refs.append(name)
            return name
        if sxptype == 9:
            n = self.i32()
            return None if n == -1 else self.read_bytes(n).decode("utf-8", "replace")
        if sxptype == 2:
            attrs = {}
            ca, ct = has_attr, has_tag
            while True:
                if ca:
                    self.read_item()
                tag = self.read_item() if ct else None
                car = self.read_item()
                if tag is not None:
                    attrs[tag] = car
                cf = self.u32()
                if (cf & 0xFF) == 254:
                    break
                ca, ct = bool(cf & (1 << 9)), bool(cf & (1 << 10))
            return attrs
        if sxptype in (10, 13):
            n = self.read_length()
            vals = list(struct.unpack_from(f">{n}i", self.data, self.pos))
            self.pos += 4 * n
            attrs = self.read_item() if has_attr else None
            return (vals, attrs) if attrs else vals
        if sxptype == 14:
            n = self.read_length()
            vals = list(struct.unpack_from(f">{n}d", self.data, self.pos))
            self.pos += 8 * n
            attrs = self.read_item() if has_attr else None
            return (vals, attrs) if attrs else vals
        if sxptype == 16:
            n = self.read_length()
            vals = [self.read_item() for _ in range(n)]
            attrs = self.read_item() if has_attr else None
            return (vals, attrs) if attrs else vals
        if sxptype == 19:
            n = self.read_length()
            vals = [self.read_item() for _ in range(n)]
            attrs = self.read_item() if has_attr else None
            if isinstance(attrs, dict) and "names" in attrs:
                names = attrs["names"][0] if isinstance(attrs["names"], tuple) else attrs["names"]
                return dict(zip(names, vals))
            return vals
        if sxptype == 238:
            return ("ALTREP", self.read_item(), self.read_item(), self.read_item())
        raise ValueError(f"Unsupported R SXP type {sxptype}")


def fetch_rds() -> Path:
    dest = CACHE_DIR / "Data_set_6.rds"
    if not dest.is_file() or dest.stat().st_size < 100_000:
        print("Downloading GTEx v8 age-splicing Data_set_6.rds (Zenodo 6797627, CC BY 4.0)...")
        req = urllib.request.Request(ZENODO_URL, headers={"User-Agent": "HALO-Research/1.5"})
        with urllib.request.urlopen(req, timeout=45) as resp:
            dest.write_bytes(resp.read())
    return dest


def load_halo_genes() -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    by_sym: dict[str, tuple[str, str]] = {}
    by_ens: dict[str, tuple[str, str]] = {}
    with (SOURCES / "gene_dna_architecture.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ent = (row.get("entrez") or "").strip()
            sym = (row.get("gene_symbol") or "").strip()
            ens = (row.get("ensembl_id") or "").strip().split(".")[0]
            if ent and sym:
                by_sym[sym.upper()] = (ent, sym)
                if ens:
                    by_ens[ens] = (ent, sym)
    return by_sym, by_ens


def parse_suppa_event(event_id: str) -> tuple[str, str, int, int, str]:
    """Parse SUPPA2 event_id into (event_type, chrom_bare, start_bp, end_bp, strand)."""
    body = event_id.split(";", 1)[1] if ";" in event_id else event_id
    parts = body.split(":")
    ev_type = parts[0] if parts else "AS"
    chrom = parts[1].removeprefix("chr") if len(parts) > 1 else ""
    strand = parts[-1] if parts and parts[-1] in ("+", "-") else "+"
    coords = [int(x) for x in re.findall(r"\d+", ":".join(parts[2:-1]))]
    start_bp = min(coords) if coords else 0
    end_bp = max(coords) if coords else 0
    return ev_type, chrom, start_bp, end_bp, strand


def col_vals(df: dict, key: str) -> list:
    v = df[key]
    return v[0] if isinstance(v, tuple) else v


def main() -> None:
    by_sym, by_ens = load_halo_genes()
    raw = gzip.decompress(fetch_rds().read_bytes())
    top = RdsReader(raw).read_rds()
    age_df = top["Age"]

    event_ids = col_vals(age_df, "event_id")
    ens_ids = col_vals(age_df, "ensembl_id")
    gene_names = col_vals(age_df, "gene_name")
    n_ds_list = col_vals(age_df, "n_DS")
    n_pos_list = col_vals(age_df, "n_positive_beta")
    n_neg_list = col_vals(age_df, "n_negative_beta")
    n_as_list = col_vals(age_df, "n_AS")

    rows: list[dict] = []
    type_counts: Counter[str] = Counter()
    seen: set[tuple[str, str]] = set()

    for i in range(len(event_ids)):
        ev_id = str(event_ids[i] or "").strip()
        ens = str(ens_ids[i] or "").strip().split(".")[0]
        gname = str(gene_names[i] or "").strip().upper()
        hit = by_ens.get(ens) or by_sym.get(gname)
        if not hit:
            continue
        ent, sym = hit
        if (ent, ev_id) in seen:
            continue
        seen.add((ent, ev_id))

        n_ds = int(round(float(n_ds_list[i])))
        n_pos = int(round(float(n_pos_list[i])))
        n_neg = int(round(float(n_neg_list[i])))
        n_as = int(round(float(n_as_list[i])))
        if n_ds <= 0:
            continue

        ev_type, chrom, start_bp, end_bp, strand = parse_suppa_event(ev_id)
        if n_pos > 0 and n_neg == 0:
            direction = "spliced_in_with_age"
        elif n_neg > 0 and n_pos == 0:
            direction = "spliced_out_with_age"
        else:
            direction = "tissue_divergent"

        type_counts[ev_type] += 1
        rows.append({
            "entrez": ent,
            "gene_symbol": sym,
            "ensembl_id": ens,
            "event_id": ev_id,
            "event_type": ev_type,
            "event_label": EVENT_LABELS.get(ev_type, ev_type),
            "chromosome": chrom,
            "start_bp": start_bp,
            "end_bp": end_bp,
            "strand": strand,
            "age_altered_tissues": n_ds,
            "spliced_in_tissues": n_pos,
            "spliced_out_tissues": n_neg,
            "tissues_alternatively_spliced": n_as,
            "direction_with_age": direction,
        })

    rows.sort(
        key=lambda r: (
            int(r["entrez"]),
            -r["age_altered_tissues"],
            r["event_type"],
            r["start_bp"],
        )
    )

    fieldnames = [
        "entrez", "gene_symbol", "ensembl_id", "event_id", "event_type", "event_label",
        "chromosome", "start_bp", "end_bp", "strand",
        "age_altered_tissues", "spliced_in_tissues", "spliced_out_tissues",
        "tissues_alternatively_spliced", "direction_with_age",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    unique_genes = len({r["entrez"] for r in rows})
    multi_tissue = sum(1 for r in rows if r["age_altered_tissues"] >= 2)
    ri_count = type_counts.get("RI", 0)
    se_count = type_counts.get("SE", 0)

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["human_aging_splicing"] = {
        "title": "GTEx v8 Human Age-Associated Alternative Splicing Events across 46 Tissues (GRCh38)",
        "file": "human_aging_splicing.tsv",
        "rows": len(rows),
        "build": "GTEx_v8_SUPPA2_GRCh38",
        "release_date": "2023-02",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "url": "https://zenodo.org/records/6797627",
        "doi": "10.1016/j.xgen.2022.100244",
        "pmids": ["36924903"],
        "citation": (
            "García-Pérez et al. (2023), Cell Genomics 3(2):100244 (doi:10.1016/j.xgen.2022.100244, "
            "PMID:36924903; GTEx v8 46-tissue SUPPA2 differential splicing with age via Zenodo "
            "10.5281/zenodo.6797627 Data_set_6.rds, CC BY 4.0)."
        ),
        "sha256": sha,
        "notes": (
            f"{len(rows):,} statistically significant (adj.P<0.05) GRCh38 age-altered alternative splicing events "
            f"across {unique_genes} HALO genes in 46 GTEx v8 human tissues ({multi_tissue} multi-tissue >=2; "
            f"{se_count} skipped exons, {ri_count} retained introns, types={dict(type_counts)})."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"Wrote {len(rows):,} GTEx v8 age-altered alternative splicing events across {unique_genes} HALO genes "
        f"({multi_tissue} multi-tissue, types={dict(type_counts)})"
    )
    print(f"Pinned human_aging_splicing in manifest.json (sha256={sha[:12]})")


if __name__ == "__main__":
    main()
