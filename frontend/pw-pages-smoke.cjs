// Exercise the Pages build at /halo/ without FastAPI. Set HALO_PAGES_URL to check a deployed build.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const http = require('node:http');
const path = require('node:path');
const { chromium } = require('playwright-core');

const root = path.join(__dirname, 'pages-dist');
const types = {'.html':'text/html', '.js':'text/javascript', '.css':'text/css', '.json':'application/json', '.svg':'image/svg+xml'};

async function serve() {
  const server = http.createServer((request, response) => {
    const url = new URL(request.url, 'http://localhost');
    const relative = decodeURIComponent(url.pathname.slice('/halo/'.length));
    const file = path.resolve(root, relative.endsWith('/') || !relative ? relative + 'index.html' : relative);
    if (!url.pathname.startsWith('/halo/') || !file.startsWith(root + path.sep) || !fs.existsSync(file)) {
      response.writeHead(404).end();
      return;
    }
    response.writeHead(200, {'Content-Type': types[path.extname(file)] ?? 'application/octet-stream'});
    fs.createReadStream(file).pipe(response);
  });
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  return server;
}

async function openBeforeIslandLoads(page, url, island) {
  let allowScript;
  const scriptReady = new Promise(resolve => { allowScript = resolve; });
  await page.route('**/_astro/' + island + '.*.js', async route => {
    await scriptReady;
    await route.continue();
  }, {times: 1});
  await page.goto(url, {waitUntil:'domcontentloaded'});
  return allowScript;
}

(async () => {
  const server = process.env.HALO_PAGES_URL ? null : await serve();
  const base = new URL(process.env.HALO_PAGES_URL || `http://127.0.0.1:${server.address().port}/halo/`);
  let browser;
  try {
    browser = await chromium.launch({executablePath: process.env.PW_CHROME || '/usr/bin/google-chrome'});
    const page = await browser.newPage({ viewport: {width: 390, height: 844} });
    const errors = [];
    const requests = [];
    page.on('pageerror', error => errors.push(error.message));
    page.on('request', request => requests.push(request.url()));
    await page.goto(base.href);
    await page.locator('a.brand img').evaluate(img => img.decode());
    await page.context().grantPermissions(['clipboard-read', 'clipboard-write'], {origin: base.origin});
    const readme = fs.readFileSync(path.join(__dirname, '..', 'README.md'), 'utf8');
    for (const [format, locator, button, status] of [
      ['text', '#citation-apa', 'Copy citation', 'Citation copied.'],
      ['bibtex', '#citation-bibtex', 'Copy BibTeX', 'BibTeX copied.']
    ]) {
      const text = await page.locator(locator).textContent();
      assert.ok(readme.includes('```' + format + '\n' + text + '\n```'), 'Website and README citations differ');
      await page.getByRole('button', {name:button, exact:true}).click();
      await page.getByText(status, {exact:true}).waitFor();
      assert.equal(await page.evaluate(() => navigator.clipboard.readText()), text);
    }
    const pathway = page.getByRole('region', {name:'Pathway knowledge graph'});
    const figure = pathway.locator('svg.research-figure-svg');
    await figure.waitFor();
    assert.equal(await pathway.getByLabel('View', {exact:true}).count(), 0);
    assert.ok(!requests.some(url => url.endsWith('/data/map.json')), 'The pathway loaded the full atlas');
    await figure.getByRole('button', {name:'mTORC1 phosphorylates 4E-BP1', exact:true}).press('Enter');
    assert.equal(await pathway.getByRole('link', {name:'Reactome R-HSA-165692'}).getAttribute('href'), 'https://reactome.org/content/detail/R-HSA-165692');
    await pathway.getByRole('link', {name:'PubMed 12150926'}).waitFor();
    await pathway.getByRole('link', {name:'mTORC1 in Autophagy initiation'}).click();
    await pathway.getByRole('heading', {name:'Autophagy initiation', exact:true}).waitFor();
    assert.equal(new URL(page.url()).searchParams.get('molecule'), 'mtorc1');
    await figure.getByRole('button', {name:'mTORC1 phosphorylates ULK1 (Ser758)', exact:true}).press('Enter');
    await pathway.getByRole('link', {name:'Reactome R-HSA-5672010'}).waitFor();
    await pathway.getByLabel('Pathway', {exact:true}).selectOption('dna-damage');
    await pathway.getByLabel('Relationship').selectOption('atm-tp53');
    await page.reload();
    await pathway.getByRole('link', {name:'PubMed 9733514'}).waitFor();
    assert.equal(new URL(page.url()).searchParams.get('pathway'), 'dna-damage');
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    const pathwayData = await page.request.get(new URL('data/pathways.json', base).href);
    assert.equal(pathwayData.status(), 200);
    assert.equal((await pathwayData.json()).pathways.length, 3);
    await page.getByRole('link', {name:'Gene atlas', exact:true}).click();
    const map = page.getByRole('region', {name:'Gene atlas'});
    const atlas = map.locator('svg.research-figure-svg');
    await atlas.getByRole('link', {name:'mTORC1 phosphorylates ULK1 (Ser758)', exact:true}).waitFor();
    assert.equal(await atlas.locator('[data-molecule="mtorc1"]').count(), 1);
    assert.equal(await atlas.locator('[data-relationship]').count(), 13);
    const figureDownload = page.waitForEvent('download');
    await map.getByRole('button', {name:'Download figure (SVG)'}).click();
    const downloadedFigure = fs.readFileSync(await (await figureDownload).path(), 'utf8');
    assert.match(downloadedFigure, /<svg[^>]+xmlns="http:\/\/www.w3.org\/2000\/svg"/);
    assert.match(downloadedFigure, /Reactome 98/);
    assert.match(downloadedFigure, /data-reactome="R-HSA-5672010"/);
    assert.match(downloadedFigure, /stroke-dasharray="6 4"/);
    assert.doesNotMatch(downloadedFigure, /<a\s/);
    await atlas.getByRole('link', {name:'mTORC1 phosphorylates ULK1 (Ser758)', exact:true}).press('Enter');
    await pathway.getByRole('link', {name:'Reactome R-HSA-5672010'}).waitFor();
    await page.goBack();
    await atlas.waitFor();
    assert.ok((await map.locator('.graph-stage').boundingBox()).height >= 390);
    const panelBounds = await map.boundingBox();
    const findBounds = await map.getByRole('button', {name:'Find'}).boundingBox();
    assert.ok(findBounds.x + findBounds.width < panelBounds.x + panelBounds.width, 'The map clipped its search button');
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    await map.getByLabel('Find a gene or graph node').fill('FRAP1');
    await map.getByRole('button', {name:'Find'}).click();
    assert.equal(new URL(page.url()).searchParams.get('node'), 'gene:mtor');
    await page.goto(new URL('?node=gene%3Amtor', base).href);
    await page.getByRole('heading', {name:/MTOR connections/}).waitFor();
    await map.getByText('12 of 29 connections shown', {exact:true}).waitFor();
    await atlas.getByText('BioGRID physical association', {exact:true}).waitFor();
    assert.equal(await atlas.locator('[data-relationship] path[transform]').count(), 0, 'Atlas associations acquired directional arrowheads');
    await map.getByRole('button', {name:'Pathway overview'}).click();
    await atlas.getByRole('link', {name:'mTORC1 phosphorylates ULK1 (Ser758)', exact:true}).waitFor();
    assert.equal(new URL(page.url()).searchParams.get('view'), 'atlas');
    await page.goBack();
    await map.getByText('12 of 29 connections shown', {exact:true}).waitFor();
    await map.getByRole('combobox', {name:'Show'}).selectOption('aging');
    const connections = map.getByRole('table', {name:'MTOR connections'});
    await connections.getByText('Senescence observation', {exact:true}).waitFor();
    await connections.getByText('Catalogue listing', {exact:true}).waitFor();
    assert.equal(await connections.getByRole('row').count(), 3);
    await connections.getByRole('button', {name:'Preview MTOR and Cellular senescence'}).click();
    await map.getByRole('region', {name:'Selected relationship'}).getByText(/effects observed in senescence studies/).waitFor();
    await map.getByRole('combobox', {name:'Show'}).selectOption('interactions');
    await map.getByLabel('Filter connections').fill('RICTOR');
    await map.getByRole('button', {name:'Preview MTOR and RICTOR'}).click();
    const preview = map.getByRole('region', {name:'Selected interaction'});
    await preview.getByRole('link', {name:'Jacinto E (2004)'}).waitFor();
    await preview.getByText(/association within a complex/).waitFor();
    assert.equal(new URL(page.url()).searchParams.get('edge'), 'biogrid-2475-253260');
    await page.reload();
    await preview.getByRole('link', {name:'Jacinto E (2004)'}).waitFor();
    assert.equal(await map.getByRole('combobox', {name:'Show'}).inputValue(), 'interactions');
    await preview.getByRole('link', {name:'View all 85 records'}).click();
    const interaction = page.locator('#record-biogrid-2475-253260');
    await interaction.getByRole('link', {name:'PMID 15467718'}).first().waitFor();
    await interaction.getByLabel('Experimental method').selectOption('Affinity Capture-MS');
    await interaction.getByRole('link', {name:'PMID 15268862'}).first().waitFor();
    assert.ok(requests.some(url => url.endsWith('/data/map.json')));
    assert.ok(requests.some(url => url.endsWith('/data/entities/gene--mtor.json')));
    assert.ok(requests.every(url => !url.endsWith('/data/halo.json')), 'Map browsing fetched the full download');
    await page.goBack();
    await page.getByRole('link', {name:'Open records for MTOR', exact:true}).click();
    await page.getByRole('link', {name:'PMID 31219803'}).waitFor();
    const pathwayLink = await page.getByRole('link', {name:'View in mTOR signaling'}).getAttribute('href');
    assert.equal(new URL(pathwayLink, base).href, new URL('?pathway=mtor&molecule=mtor', base).href);
    await page.getByLabel('Filter aging records').selectOption('genage_release');
    assert.equal(await page.getByRole('link', {name:'PMID 31219803'}).count(), 0);
    assert.equal(new URL(page.url()).pathname, new URL('entity/', base).pathname);

    const searchUrl = await page.getByRole('link', {name:'Search records', exact:true}).getAttribute('href');
    const allowSearchScript = await openBeforeIslandLoads(page, new URL(searchUrl, base).href, 'SearchIsland');
    const query = page.getByLabel('Gene or research question');
    assert.ok(await query.isDisabled(), 'Search accepted input before its script loaded');
    assert.ok(await page.getByRole('button', {name:'Search', exact:true}).isDisabled());
    allowSearchScript();
    await query.fill('RICTOR + FRAP1');
    await page.getByRole('button', {name:'Search', exact:true}).click();
    await page.getByText('BioGRID physical association between MTOR and RICTOR', {exact:true}).waitFor();
    await query.fill('genes that inhibit cellular senescence');
    await page.getByRole('button', {name:'Search', exact:true}).click();
    await page.getByText('Showing 1–10 of 510 records.').waitFor();
    await page.getByRole('button', {name:'Next page'}).click();
    await page.getByText('Showing 11–20 of 510 records.').waitFor();
    assert.equal(new URL(page.url()).searchParams.get('offset'), '10');
    await page.reload();
    await page.getByText('Showing 11–20 of 510 records.').waitFor();
    await page.getByRole('link', {name:/Open record for/}).first().click();
    const record = page.locator(new URL(page.url()).hash);
    await record.locator('a[href*="pubmed.ncbi.nlm.nih.gov"]').waitFor();
    await record.and(page.locator(':focus')).waitFor();

    await page.getByRole('link', {name:'Coverage'}).click();
    await page.getByText('1060 genes and 8188 public relations in this graph.').waitFor();
    await page.getByRole('link', {name:'Export', exact:true}).click();
    const downloadLink = page.getByRole('link', {name:'Download halo.json', exact:true});
    await downloadLink.waitFor();
    assert.equal(new URL(await downloadLink.getAttribute('href'), base).href, new URL('data/halo.json', base).href);
    assert.ok(requests.every(url => !url.endsWith('/data/halo.json')), 'Export prefetched the full graph');
    const [saved] = await Promise.all([page.waitForEvent('download'), downloadLink.click()]);
    const graph = JSON.parse(fs.readFileSync(await saved.path(), 'utf8'));
    assert.equal(graph.relations.length, 8188);
    assert.ok(graph.relations.every(r => r.curator_status === 'source_curated' && r.tenant_id == null));
    for (const extension of ['csv', 'jsonld', 'graphml', 'cypher', 'ttl']) {
      const response = await page.request.get(new URL('data/halo.' + extension, base).href);
      assert.equal(response.status(), 200, extension);
      assert.ok((await response.body()).length > 1000, extension);
    }
    assert.ok(requests.every(url => url.startsWith(base.href)), 'Pages made a request outside its project path');
    assert.deepEqual(errors, []);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    console.log(`Passed Pages checks in Chromium ${browser.version()} at ${base.href}`);
  } finally {
    await browser?.close();
    server?.close();
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
