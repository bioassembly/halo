// HALO browser smoke (Playwright-core + system Chrome).
// Spins up the API (uvicorn :8000) and a static server for frontend/dist,
// then drives every Astro route in headless Chromium and asserts the
// islands actually hydrate: Cytoscape canvas, cited search bullets,
// entity provenance, export output, curation queue.
// Usage: npm run smoke:browser   (expects `astro build` already run)
// Env: PW_CHROME overrides the Chrome binary (default /usr/bin/google-chrome).
'use strict';

const { spawn } = require('node:child_process');
const http = require('node:http');
const fs = require('node:fs');
const path = require('node:path');
const { chromium } = require('playwright-core');

const ROOT = path.join(__dirname, '..');
const DIST = path.join(__dirname, 'dist');
const API_PORT = 8000;
const WEB_PORT = 4333;
const CHROME = process.env.PW_CHROME ?? '/usr/bin/google-chrome';
let failures = 0;

function check(name, cond, extra = '') {
  if (cond) console.log(`  ok   ${name}`);
  else {
    failures++;
    console.log(`  FAIL ${name} ${extra}`);
  }
}

const MIME = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css', '.json': 'application/json', '.svg': 'image/svg+xml', '.png': 'image/png' };

function startStatic() {
  return new Promise((resolve) => {
    const srv = http.createServer((req, res) => {
      try {
        let rel = decodeURIComponent(new URL(req.url, 'http://x').pathname).replace(/^\/+/, '');
        let file = path.join(DIST, rel);
        if (rel === '' || rel.endsWith('/')) file = path.join(DIST, rel, 'index.html');
        if (!fs.existsSync(file) || fs.statSync(file).isDirectory()) {
          const withHtml = file + '.html';
          if (fs.existsSync(withHtml)) file = withHtml;
          else {
            // SPA-ish fallback for nested routes like /entity?id=
            const idx = path.join(DIST, rel.split('/')[0], 'index.html');
            if (fs.existsSync(idx)) file = idx;
            else {
              res.writeHead(404);
              res.end('not found');
              return;
            }
          }
        }
        res.writeHead(200, { 'Content-Type': MIME[path.extname(file)] ?? 'application/octet-stream' });
        fs.createReadStream(file).pipe(res);
      } catch {
        res.writeHead(500);
        res.end('error');
      }
    });
    srv.listen(WEB_PORT, '127.0.0.1', () => resolve(srv));
  });
}

function startApi() {
  const proc = spawn('python3', ['-m', 'uvicorn', 'backend.app.main:app', '--port', String(API_PORT)], {
    cwd: ROOT,
    stdio: ['ignore', 'pipe', 'pipe']
  });
  return proc;
}

async function waitForApi(tries = 40) {
  for (let i = 0; i < tries; i++) {
    try {
      const r = await fetch(`http://127.0.0.1:${API_PORT}/healthz`);
      if (r.ok) return true;
    } catch { /* warming up */ }
    await new Promise((r) => setTimeout(r, 500));
  }
  return false;
}

(async () => {
  console.log(`HALO browser smoke: chrome=${CHROME}`);
  const api = startApi();
  const web = await startStatic();
  const browser = await chromium.launch({ executablePath: CHROME });
  const page = await browser.newPage();
  const base = `http://127.0.0.1:${WEB_PORT}`;

  try {
    if (!(await waitForApi())) throw new Error('API did not start');

    await page.goto(base + '/', { waitUntil: 'networkidle' });
    check('landing h1', (await page.textContent('h1'))?.includes('map of why we age'));
    check('landing RUO', (await page.content()).includes('Research-use-only'));

    await page.goto(base + '/dashboard', { waitUntil: 'networkidle' });
    check('dashboard h1', ((await page.textContent('h1')) ?? '').includes('Dashboard'));

    await page.goto(base + '/explorer', { waitUntil: 'networkidle' });
    await page.waitForSelector('canvas', { timeout: 30000 });
    check('explorer cytoscape canvas', true);
    const info = await page.textContent('main');
    check('explorer loaded counts', /entities.*relations loaded/.test(info ?? ''), (info ?? '').slice(0, 120));

    await page.goto(base + '/search', { waitUntil: 'networkidle' });
    await page.fill('input', 'Show compounds that inhibit cellular senescence');
    await page.click('button:has-text("Ask HALO")');
    await page.waitForSelector('li', { timeout: 20000 });
    const searchBody = await page.textContent('main');
    check('search cited bullets', /PMID:/.test(searchBody ?? ''), (searchBody ?? '').slice(0, 200));

    await page.goto(base + '/entity?id=gene:mtor', { waitUntil: 'networkidle' });
    await page.waitForSelector('h1', { timeout: 20000 });
    check('entity h1 MTOR', ((await page.textContent('h1')) ?? '').includes('MTOR'));
    const pmidHrefs = await page.$$eval('main a[href*="pubmed.ncbi.nlm.nih.gov"]', (as) => as.map((a) => a.href));
    check('entity provenance', pmidHrefs.length > 0, `pmid links: ${pmidHrefs.length}`);

    await page.goto(base + '/export', { waitUntil: 'networkidle' });
    await page.selectOption('select', 'csv');
    await page.click('button:has-text("Export")');
    await page.waitForSelector('pre', { timeout: 20000 });
    check('export csv content', ((await page.textContent('pre')) ?? '').includes('from,to,type'));

    await page.goto(base + '/admin', { waitUntil: 'networkidle' });
    const adminBody = await page.textContent('main');
    check('admin queue renders', /Review queue/.test(adminBody ?? ''));
  } catch (e) {
    failures++;
    console.log(`  FAIL browser run: ${String(e).split('\n')[0]}`);
  } finally {
    await browser.close().catch(() => {});
    web.close();
    api.kill();
  }

  if (failures > 0) {
    console.log(`BROWSER SMOKE FAILED (${failures})`);
    process.exit(1);
  }
  console.log('BROWSER SMOKE PASSED');
})().catch((e) => {
  console.error('FATAL', e);
  process.exit(1);
});
