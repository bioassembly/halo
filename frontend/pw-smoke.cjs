// Exercise the built UI against a new database on an OS-assigned loopback port.
const assert = require('node:assert/strict');
const { spawn } = require('node:child_process');
const { once } = require('node:events');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const { chromium } = require('playwright-core');

const root = path.resolve(__dirname, '..');
const state = fs.mkdtempSync(path.join(os.tmpdir(), 'halo-browser-'));
const localPython = path.join(root, '.venv/bin/python');
const python = process.env.HALO_PYTHON || (fs.existsSync(localPython) ? localPython : 'python3');
const api = spawn(python, ['-m', 'uvicorn', 'backend.app.main:app', '--host', '127.0.0.1', '--port', '0'], {
  cwd: root, env: {...process.env, HALO_DB_PATH: path.join(state, 'test.db')},
  stdio: ['ignore', 'ignore', 'pipe']
});
async function serverURL() {
  let log = '';
  for await (const chunk of api.stderr) {
    log += chunk;
    const url = log.match(/Uvicorn running on (http:\/\/127\.0\.0\.1:\d+)/);
    if (url) return url[1];
  }
  throw new Error(log || 'Local API failed to start');
}

(async () => {
  let browser;
  try {
    const base = await serverURL();
    browser = await chromium.launch({executablePath: process.env.PW_CHROME || '/usr/bin/google-chrome'});
    const page = await browser.newPage({ baseURL: base });
    const errors = [];
    const requests = [];
    page.on('request', req => requests.push([req.method(), new URL(req.url()).pathname]));
    page.on('pageerror', err => errors.push(err.message));
    await page.goto('/');
    await page.keyboard.press('Tab');
    await page.getByRole('link', {name:'Skip to content'}).and(page.locator(':focus')).waitFor();
    await page.keyboard.press('Enter');
    await page.locator('main:focus').waitFor();
    const map = page.getByRole('region', {name:'Gene atlas'});
    const network = map.locator('svg.gene-network-svg');
    await network.waitFor();
    assert.equal(await network.locator('[data-gene]').count(), 1060);
    assert.equal(await network.locator('path[data-pairs]').getAttribute('data-pairs'), '6932');
    assert.ok(requests.some(([method, path]) => method === 'GET' && path === '/api/v1/export/map'));
    assert.ok(!requests.some(([,path]) => path === '/api/v1/export'));
    assert.ok((await map.locator('.graph-stage').boundingBox()).height >= 390);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    await map.getByLabel('Find a gene or graph node').fill('FOXO3');
    await map.getByRole('button', {name:'Find'}).click();
    await page.locator('svg.research-figure-svg').waitFor();
    await page.getByRole('link', {name:'Open records for FOXO3', exact:true}).click();
    await page.getByRole('link', {name:'PMID 15741276'}).waitFor();
    assert.match(await page.locator('main').innerText(), /model,human_link/);
    await page.goto('/search/');
    await page.getByLabel('Gene or research question').fill('MTOR');
    await page.getByRole('button', {name:'Search', exact:true}).click();
    await page.getByRole('link', {name:'PMID 31219803'}).waitFor();
    await page.getByLabel('Gene or research question').fill('genes that inhibit cellular senescence');
    await page.getByRole('button', {name:'Search', exact:true}).click();
    await page.getByText('Showing 1–10 of 510 records.').waitFor();
    const results = page.getByRole('region', {name:'Search results'});
    const first = await results.getByRole('link', {name:/Open record for/}).first().getAttribute('href');
    await page.getByLabel('Gene or research question').fill('FOXO3');
    await page.getByRole('button', {name:'Next page'}).click();
    await page.getByText('Showing 11–20 of 510 records.').waitFor();
    const next = results.getByRole('link', {name:/Open record for/}).first();
    const href = await next.getAttribute('href');
    assert.notEqual(href, first);
    await next.click();
    const record = page.locator(new URL(href, base).hash);
    await record.locator('a[href*="pubmed.ncbi.nlm.nih.gov"]').waitFor();
    await record.and(page.locator(':focus')).waitFor();
    await page.goto('/search/');
    await page.getByLabel('Gene or research question').fill('no-such-gene-abc123');
    await page.getByRole('button', {name:'Search', exact:true}).click();
    await page.getByText('No records match this search.').waitFor();
    await page.getByRole('link', {name:'Data', exact:true}).click();
    assert.equal(await page.getByRole('link', {name:'Data', exact:true}).getAttribute('aria-current'), 'page');
    await page.getByRole('link', {name:'Source coverage', exact:true}).click();
    await page.getByText('1060 genes and 8188 public relations in this graph.').waitFor();
    await page.getByRole('link', {name:'Downloads', exact:true}).click();
    await page.getByRole('button', {name:'Export'}).click();
    const download = page.waitForEvent('download');
    await page.getByRole('link', {name:'Download halo.json'}).click();
    const graph = JSON.parse(fs.readFileSync(await (await download).path(), 'utf8'));
    assert.equal(graph.relations.length, 8188);
    await page.locator('.nav-more summary').click();
    await page.getByRole('link', {name:'Curation', exact:true}).click();
    await page.getByLabel('Password').fill('curator-pass');
    await page.getByRole('button', {name:'Open review queue'}).click();
    await page.getByRole('heading', {name:'Awaiting review (20)'}).waitFor();
    await page.getByRole('button', {name:'Reject', exact:true}).first().click();
    await page.getByRole('heading', {name:'Awaiting review (19)'}).waitFor();
    await page.setViewportSize({width: 390, height: 844});
    await page.goto('/explorer/?q=TERT');
    await page.getByRole('link', {name:/Open records for TERT/}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    await require('./check-reactions.cjs')(page, base);
    await require('./check-gene-pairs.cjs')(page, base);
    assert.deepEqual(errors, []);
    console.log(`Passed browser smoke checks in Chromium ${browser.version()}`);
  } finally {
    await browser?.close();
    if (api.exitCode === null && api.signalCode === null) {
      const done = once(api, 'exit');
      api.kill();
      await done;
    }
    fs.rmSync(state, {recursive:true, force:true});
  }
})().catch(err => { console.error(err); process.exitCode = 1; });
