# Local source imports

HALO bootstraps its pinned public releases from `data/sources/`. Drop an additional UTF-8, tab-delimited export here to propose records for review. Local imports are excluded from Git. Headers are case-insensitive.

| Filename | Required columns | Optional columns | Proposed relationship |
| --- | --- | --- | --- |
| `genage.tsv` | `symbol` | `entrez`, `organism`, `effect`, `url` | Human gene listed in the GenAge catalogue |
| `opengenes.tsv` | `symbol` | `entrez`, `organism`, `function`, `url` | Human gene listed in Open Genes |
| `drugage.tsv` | `compound`, `organism` | `effect`, `target`, `url` | Compound associated with the reported organism |

Provide the record URL for each imported entry when available. Gene list observations preserve the source annotation as text. DrugAge targets are retained as reported text because the input lacks a species-specific target identifier.

Sign in as a curator, then send `POST /api/v1/ingest/adapters` with a bearer token and a JSON body such as `{"source":"genage"}`. The response counts staged, duplicate and rejected records. Repeating the same import preserves existing decisions. Missing files report `origin: unavailable`. The adapter reads only the local inbox.
