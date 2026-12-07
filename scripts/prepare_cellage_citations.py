"""Refresh the PubMed citations for the papers in the bundled CellAge release."""
import csv
import html
import json
import re
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


def main():
    sources = ROOT / "data/sources"
    cellage = json.loads((sources / "manifest.json").read_text())["cellage"]
    with (sources / cellage["file"]).open(encoding="utf-8-sig", newline="") as handle:
        pmids = sorted({row["Reference"] for row in csv.DictReader(handle, delimiter="\t")}, key=int)
    papers = {}
    for start in range(0, len(pmids), 100):
        batch = pmids[start:start + 100]
        if start:
            time.sleep(0.35)
        params = urlencode({"db": "pubmed", "id": ",".join(batch), "retmode": "json", "tool": "HALO"})
        with urlopen(f"{ESUMMARY}?{params}", timeout=45) as response:
            records = json.load(response)["result"]
        for pmid in batch:
            record = records[pmid]
            if record["uid"] != pmid or not record.get("title"):
                raise ValueError(f"Missing PubMed citation for {pmid}")
            title = html.unescape(re.sub(r"</?(?:i|b|sup|sub|u)>", "", record["title"], flags=re.I))
            papers[pmid] = {"title": title, "journal": record["source"], "date": record["pubdate"]}
    target = ROOT / "frontend/src/data/cellage-papers.json"
    lines = [f'  "{pmid}": ' + json.dumps(paper, ensure_ascii=False) for pmid, paper in papers.items()]
    target.write_text("{\n" + ",\n".join(lines) + "\n}\n", encoding="utf-8")


if __name__ == "__main__":
    main()
