// HALO smoke test (Playwright fallback adapter).
// Browser download is blocked in this environment, so this zero-dependency
// Node script verifies the same contract surface instead:
//   1. FastAPI endpoints (health, entities, entity detail, relations, search
//      hero + RUO refusal, export) return the shapes the islands consume.
//   2. Astro dist/ contains every route with RUO banner, nav, and island bundles.
// Usage: PUBLIC_HALO_API_URL=http://localhost:8000 npm run smoke
// (expects `astro build` already run and the API reachable).

import { readFileSync, existsSync } from 'node:fs';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = join(dirname(fileURLToPath(import.meta.url)));
const API = process.env.PUBLIC_HALO_API_URL ?? 'http://localhost:8000';
let failures = 0;

function check(name, cond, extra = '') {
  if (cond) console.log(`  ok   ${name}`);
  else {
    failures++;
    console.log(`  FAIL ${name} ${extra}`);
  }
}

async function api(path, opts) {
  const r = await fetch(API + path, opts);
  if (!r.ok) throw new Error(`${path} -> ${r.status}`);
  return r.json();
}

console.log(`HALO smoke: API=${API}`);
try {
  const h = await api('/healthz');
  check('healthz ok', h.status === 'ok');

  const ents = await api('/api/v1/entities?size=5');
  check('entities list shape', Array.isArray(ents.data) && typeof ents.total === 'number');
  const eid = ents.data[0]?.id;
  check('entities non-empty', !!eid);
  if (eid) {
    const one = await api(`/api/v1/entities/${encodeURIComponent(eid)}`);
    check('entity detail shape', !!one.entity && Array.isArray(one.relations));
  }

  const rels = await api('/api/v1/relations?limit=5&min_confidence=0');
  check('relations shape', Array.isArray(rels.data));

  const hero = await api('/api/v1/search', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ query: 'Show compounds that inhibit cellular senescence' })
  });
  check('search hero mode', hero.mode === 'senescence_inhibitors', JSON.stringify(hero).slice(0, 120));
  check('search answer card cited', (hero.answer_card?.bullets?.length ?? 0) > 0);

  const refused = await api('/api/v1/search', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ query: 'what dose should i take to treat my aging' })
  });
  check('RUO refusal', refused.refused === true);

  const csv = await api('/api/v1/export', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ format: 'csv' })
  });
  check('export csv', typeof csv.content === 'string' && csv.content.includes('from,to,type'));

  const login = await api('/api/v1/auth/login', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ email: 'curator@halo.local', password: 'curator-pass' })
  });
  const H = { 'Content-Type': 'application/json', Authorization: `Bearer ${login.access_token}` };
  check('curator login', !!login.access_token);

  const badProp = await fetch(API + '/api/v1/relations', {
    method: 'POST', headers: H,
    body: JSON.stringify({ from_id: 'gene:mtor', to_id: 'compound:sirolimus', type: 'INHIBITS',
      confidence: 0.6, evidence: [{ source: 'smoke', species: 'Mus musculus', study_type: 'in_vivo_mouse' }] })
  });
  check('R4 directionality enforced', badProp.status === 422);

  const priv = await api('/api/v1/relations?workspace=smoke-lab', {
    method: 'POST', headers: H,
    body: JSON.stringify({ from_id: 'compound:smokecpd', to_id: 'gene:mtor', type: 'PARTICIPATES_IN',
      confidence: 0.4, evidence: [{ source: 'smoke', species: 'Mus musculus', study_type: 'in_vivo_mouse' }] })
  });
  check('workspace propose', priv.workspace === 'smoke-lab');
  const pubRels = await api('/api/v1/relations?limit=500');
  check('workspace isolation', pubRels.data.every((r) => r.tenant_id == null));

  const saved401 = await fetch(API + '/api/v1/saved');
  check('saved requires auth', saved401.status === 401);
  await api('/api/v1/saved', { method: 'POST', headers: H,
    body: JSON.stringify({ kind: 'search', name: 'smoke-q', payload: { query: 'x' } }) });
  const saved = await api('/api/v1/saved', { headers: H });
  check('saved roundtrip', saved.data.some((i) => i.name === 'smoke-q'));
  await fetch(API + '/api/v1/saved/search/smoke-q', { method: 'DELETE', headers: H });
} catch (e) {
  failures++;
  console.log(`  FAIL api reachable: ${String(e)}`);
}

console.log('HALO smoke: dist/');
const routes = ['index.html', 'dashboard/index.html', 'explorer/index.html', 'search/index.html', 'export/index.html', 'admin/index.html', 'entity/index.html'];
const islandMarker = {
  'explorer/index.html': 'ExplorerIsland',
  'search/index.html': 'SearchIsland',
  'export/index.html': 'ExportIsland',
  'admin/index.html': 'AdminIsland',
  'entity/index.html': 'EntityIsland'
};
for (const r of routes) {
  const p = join(ROOT, 'dist', r);
  check(`dist has ${r}`, existsSync(p));
  if (!existsSync(p)) continue;
  const html = readFileSync(p, 'utf8');
  check(`${r} RUO banner`, html.includes('Research-use-only'));
  check(`${r} nav`, html.includes('/explorer') && html.includes('/admin'));
  if (islandMarker[r]) check(`${r} island`, html.includes(islandMarker[r]));
}

if (failures > 0) {
  console.log(`SMOKE FAILED (${failures})`);
  process.exit(1);
}
console.log('SMOKE PASSED');
