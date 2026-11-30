# data/inbox — operator drop-zone for source database exports (FR-03)

Adapters stage **pending-only** triples from these files (or one live-fetch
attempt). Nothing here is auto-approved. Drop a UTF-8 tab-delimited file with
one of these names; headers are case-insensitive.

## genage.tsv (HAGR GenAge — genomics.senescence.info/genes)

| symbol* | name | entrez | effect | organism | url |
|---|---|---|---|---|---|
- `symbol`: gene symbol, e.g. `FOXO3` (required)
- `effect`: free text; containing "longevity" stages ASSOCIATED_WITH at 0.45,
  otherwise PARTICIPATES_IN Deregulated nutrient-sensing at 0.4
- `organism`: default `Homo sapiens`

## drugage.tsv (HAGR DrugAge)

| compound* | target | organism | effect | url |
|---|---|---|---|---|
- `compound`: e.g. `Rapamycin` (required). Stages Compound
  -ASSOCIATED_WITH-> Organism at 0.45 (model-organism observation; never a
  human claim) + optional Compound -PARTICIPATES_IN-> target Gene at 0.4.
- `organism`: default `Mus musculus`

## opengenes.tsv (open-genes.com, CC-BY-4.0)

| symbol* | name | function | homologue | url |
|---|---|---|---|---|
- `symbol` required. Function text mentioning senescence/inflammation/SASP
  stages Gene -ASSOCIATED_WITH-> Cellular senescence at 0.4, else
  PARTICIPATES_IN Deregulated nutrient-sensing at 0.35.

Run: `POST /api/v1/ingest/adapters {"source": "genage"|"drugage"|"opengenes"}`
(curator+). Every staged edge carries source + retrieval date as `curated_db`
evidence and requires curator approval before serving.
