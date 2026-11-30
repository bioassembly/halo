// Read-only checks against a running local HALO instance.
import assert from 'node:assert/strict';

const base = process.env.PUBLIC_HALO_API_URL || 'http://127.0.0.1:8000';
async function api(path, body) {
  const response = await fetch(new URL(path, base), body && {
    method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(body)
  });
  assert.equal(response.status, 200, path);
  return response.json();
}
assert.equal((await api('/healthz')).status, 'ok');
assert.ok((await api('/api/v1/entities?type=Gene&size=1')).total >= 1060);
const detail = await api('/api/v1/entities/gene:foxo3');
assert.equal(detail.entity.ids.entrez, '2309');
assert.ok(detail.relations.some(r => r.evidence.some(e => e.url || e.pmid)));
const result = await api('/api/v1/search', {query: 'FOXO3'});
assert.ok(result.answer_card.bullets.every(b => detail.relations.some(r => r.id === b.edge)));
assert.ok(result.total > 0);
const graph = await api('/api/v1/export', {format: 'json'});
assert.ok(graph.relations.every(r => ['source_curated', 'approved'].includes(r.curator_status) && !r.tenant_id));
console.log(`Passed API smoke checks at ${base}`);
