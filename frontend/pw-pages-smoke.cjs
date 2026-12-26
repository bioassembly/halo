// Exercise the Pages build at /halo/ without FastAPI. Set HALO_PAGES_URL to check a deployed build.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const http = require('node:http');
const path = require('node:path');
const { chromium } = require('playwright-core');

const root = path.join(__dirname, 'pages-dist');
const types = {'.html':'text/html', '.js':'text/javascript', '.css':'text/css', '.json':'application/json', '.svg':'image/svg+xml', '.png':'image/png', '.csv':'text/csv', '.txt':'text/plain'};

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

async function checkPathwayLabels(page) {
  const figure = page.locator('.research-figure-svg');
  const problems = await figure.evaluate(svg => {
    const labels = [...svg.querySelectorAll('[data-relationship] text')];
    const plot = svg.getBoundingClientRect();
    const boxes = [...svg.querySelectorAll('[data-molecule] .figure-mark')].map(node => node.getBoundingClientRect());
    const lines = [...svg.querySelectorAll('[data-relationship] path.figure-mark')];
    const hits = (a, b) => a.left < b.right && b.left < a.right && a.top < b.bottom && b.top < a.bottom;
    const crossesLabel = (line, label) => {
      if (line.closest('[data-relationship]') === label.closest('[data-relationship]')) return false;
      const box = label.getBBox();
      const length = line.getTotalLength();
      for (let distance = 0; distance < length; distance += 2) {
        const {x, y} = line.getPointAtLength(distance);
        if (x > box.x && x < box.x + box.width && y > box.y && y < box.y + box.height) return true;
      }
      return false;
    };
    return labels.filter((label, i) => {
      const box = label.getBoundingClientRect();
      const pixels = label.getScreenCTM().a * Number(label.getAttribute('font-size'));
      return pixels < 10 || box.left < plot.left || box.right > plot.right ||
        boxes.some(node => hits(box, node)) || lines.some(line => crossesLabel(line, label)) ||
        labels.slice(i + 1).some(other => hits(box, other.getBoundingClientRect()));
    }).map(label => label.textContent);
  });
  assert.deepEqual(problems, [], 'Small or obscured labels at ' + page.viewportSize().width + ' px on ' + page.url());
}

async function checkPhosphorylation(page, base) {
  const panel = page.getByRole('region', {name:'Pathway knowledge graph'});
  const figure = panel.locator('svg.research-figure-svg');
  const reactionName = 'Phosphorylation of 4E-BP1 by activated mTORC1';
  const source = 'pathway/R-HSA-165159/#reactionVertex_165692_102';
  const reaction = figure.getByRole('link', {name:reactionName, exact:true});
  await reaction.waitFor();
  assert.equal(await reaction.getAttribute('href'), new URL(source, base).pathname + '#reactionVertex_165692_102');
  assert.equal(await figure.locator('[data-relationship="c1-4ebp1"]').count(), 0);
  assert.equal(await figure.locator('[data-relationship]').count(), 7);
  for (const role of ['Input', 'Output', 'Catalysis', 'Inhibition']) {
    await figure.getByText(role, {exact:true}).waitFor();
  }
  assert.equal(await figure.getByText('Stimulation', {exact:true}).count(), 0);
  for (const [role, participant] of [
    ['Input', 'ATP'], ['Input', 'eIF4E:4E-BP'], ['Output', 'eIF4E:4E-BP1-P'], ['Output', 'ADP'],
    ['Catalysis', 'Active mTORC1 complex'], ['Inhibition', 'FKBP1A:sirolimus'], ['Inhibition', 'mTORC1:RHEB:GTP:AKT1S1']
  ]) {
    const label = `${role} (${participant})`;
    const control = figure.getByRole('button', {name:label, exact:true});
    const directed = await control.locator('.figure-mark').evaluate((line, {participant, output}) => {
      const plot = line.ownerSVGElement;
      const molecule = [...plot.querySelectorAll('[data-molecule]')]
        .find(node => node.textContent.replace(/\s/g, '') === participant.replace(/\s/g, ''));
      const event = plot.querySelector('[data-molecule="reactionVertex_165692_102"]');
      const distance = (point, node) => {
        const box = node.querySelector('.figure-mark').getBBox();
        return Math.hypot(point.x - box.x - box.width / 2, point.y - box.y - box.height / 2);
      };
      const start = line.getPointAtLength(0);
      const end = line.getPointAtLength(line.getTotalLength());
      const [from, to] = output ? [event, molecule] : [molecule, event];
      return distance(start, from) < distance(start, to) && distance(end, to) < distance(end, from);
    }, {participant, output:role === 'Output'});
    assert.ok(directed, `Wrong direction for ${label}`);
    if (participant === 'ATP') await control.click();
    else await control.press('Enter');
    assert.equal(await control.getAttribute('aria-current'), 'true');
    assert.equal(await panel.getByRole('status').textContent(), label);
  }
  await reaction.click();
  await page.waitForURL(new URL(source, base).href);
  await page.locator('#reactionVertex_165692_102').getByRole('button', {name:'Locate in diagram'}).waitFor();
  await page.goBack();
  await reaction.waitFor();
  await panel.getByRole('button', {name:'Show pathway overview'}).click();
  await figure.getByRole('button', {name:'mTORC1 phosphorylates 4E-BP1', exact:true}).waitFor();
}

async function checkAtlasPan(page, size) {
  const plot = page.getByRole('region', {name:'Gene network figure'});
  const controls = page.getByRole('group', {name:'Map zoom controls'});
  const zoom = controls.getByRole('button', {name:'Zoom in'});
  const reset = controls.getByRole('button', {name:'Reset view'});
  const toolbarBox = async () => {
    const box = await controls.boundingBox();
    const figure = await plot.boundingBox();
    assert.ok(box.x >= figure.x + figure.width && box.y < figure.y + figure.height,
      'Place the zoom controls beside the map on ' + size);
    return box;
  };
  await controls.getByText('100%', {exact:true}).waitFor();
  await toolbarBox();
  const widths = await plot.evaluate(el => {
    const root = document.documentElement;
    const saved = root.style.overflowY;
    const before = el.clientWidth;
    root.style.overflowY = 'hidden';
    const withoutPageScrollbar = el.clientWidth;
    root.style.overflowY = saved;
    return [before, withoutPageScrollbar, el.clientWidth];
  });
  assert.deepEqual(widths, [widths[0], widths[0], widths[0]], 'Showing the page scrollbar changed the plot width on ' + size);
  assert.ok(await controls.getByRole('button').evaluateAll(buttons => buttons.every(button => {
    const {width, height} = button.getBoundingClientRect();
    return width >= 44 && height >= 44;
  })), 'The map buttons need touch-sized targets');
  const viewport = () => plot.evaluate(el => {
    const svg = el.firstElementChild;
    return [el.scrollLeft, el.scrollTop, svg.getScreenCTM().a, svg.viewBox.baseVal.width];
  });
  const checkCenterAnchor = async (mode, mark) => {
    await zoom.evaluate(button => button.scrollIntoView({block:'center'}));
    const center = await plot.evaluate((el, mark) => {
      const rect = el.getBoundingClientRect();
      const x = (Math.max(0, rect.left) + Math.min(rect.left + el.clientWidth, innerWidth)) / 2;
      const y = (Math.max(0, rect.top) + Math.min(rect.top + el.clientHeight, innerHeight)) / 2;
      if (mark) {
        const bounds = el.querySelector(mark).getBoundingClientRect();
        el.scrollBy(bounds.x + bounds.width / 2 - x, bounds.y + bounds.height / 2 - y);
      }
      return {x, y};
    }, mark);
    const coordinates = () => plot.evaluate((el, {center, mark}) => {
      const svg = el.firstElementChild;
      const point = new DOMPoint(center.x, center.y).matrixTransform(svg.getScreenCTM().inverse());
      if (!mark) return [point.x, point.y];
      const circle = svg.querySelector(mark);
      return [point.x - circle.cx.baseVal.value, point.y - circle.cy.baseVal.value];
    }, {center, mark});
    const initial = await viewport();
    const anchor = await coordinates();
    if (mark) assert.ok(Math.hypot(...anchor) <= 2, 'Could not center ZMYND11 on ' + size);
    await zoom.click();
    const zoomed = await viewport();
    assert.ok(zoomed[2] > initial[2] && zoomed[2] < 2 * initial[2], 'Zoom should increase in smaller increments');
    assert.equal(zoomed[3], initial[3], 'The scrollbar should not change the map layout width');
    const afterZoom = await coordinates();
    assert.ok(afterZoom.every((value, i) => Math.abs(value - anchor[i]) <= 1),
      `Zoom moved the visible center in ${mode} on ${size} (from ${anchor} to ${afterZoom})`);
    return {initial, zoomed};
  };
  assert.match(await plot.locator('svg').evaluate(svg => getComputedStyle(svg).cursor), /^url\(.+, default$/);
  const {initial, zoomed} = await checkCenterAnchor('Overview');
  await controls.getByText('125%', {exact:true}).waitFor();
  assert.match(await plot.locator('svg').evaluate(svg => getComputedStyle(svg).cursor), /^url\(.+, grab$/);
  const toolbarBeforePan = await toolbarBox();

  const pointInPlot = gene => plot.evaluate((el, gene) => {
    const rect = el.getBoundingClientRect();
    const inside = (x, y) => x > Math.max(rect.left, 0) + 32 && y > Math.max(rect.top, 0) + 32 &&
      x < Math.min(rect.right, innerWidth) - 32 && y < Math.min(rect.bottom, innerHeight) - 32;
    if (gene) {
      for (const mark of el.querySelectorAll('[data-gene] circle:first-of-type')) {
        const bounds = mark.getBoundingClientRect();
        const x = bounds.left + bounds.width / 2, y = bounds.top + bounds.height / 2;
        const link = mark.parentElement;
        if (inside(x, y) && document.elementFromPoint(x, y)?.closest('[data-gene]') === link) {
          return {x, y, id:link.dataset.gene};
        }
      }
    } else {
      for (let y = Math.max(rect.top, 0) + 40; y < Math.min(rect.bottom, innerHeight) - 32; y += 15) {
        for (let x = rect.left + 40; x < rect.right - 32; x += 15) {
          if (inside(x, y) && document.elementFromPoint(x, y)?.matches('svg.gene-network-svg > rect')) return {x, y};
        }
      }
    }
    throw new Error('No visible ' + (gene ? 'gene' : 'plot background') + ' to test');
  }, gene);

  const touch = size === 'phone' ? await page.context().newCDPSession(page) : null;
  if (touch) await touch.send('Emulation.setTouchEmulationEnabled', {enabled:true, maxTouchPoints:1});
  const gesture = async ({x, y}, distance) => {
    if (touch) {
      await touch.send('Input.dispatchTouchEvent', {type:'touchStart', touchPoints:[{x, y}]});
      if (distance) await touch.send('Input.dispatchTouchEvent', {type:'touchMove', touchPoints:[{x:x + distance, y:y + distance}]});
      await touch.send('Input.dispatchTouchEvent', {type:'touchEnd', touchPoints:[]});
    } else {
      await page.mouse.move(x, y);
      await page.mouse.down();
      if (distance) await page.mouse.move(x + distance, y + distance, {steps:4});
      await page.mouse.up();
    }
  };
  try {
    await gesture(await pointInPlot(false), -24);
    const panned = await viewport();
    assert.ok(panned[0] > zoomed[0] && panned[1] > zoomed[1], 'Dragging the plot background should pan on ' + size);
    assert.deepEqual(await toolbarBox(), toolbarBeforePan, 'Panning moved the zoom controls on ' + size);
    await gesture(await pointInPlot(true), 24);
    const afterDrag = await viewport();
    assert.ok(afterDrag[0] < panned[0] && afterDrag[1] < panned[1], 'A drag beginning on a gene should pan on ' + size);
    assert.equal(new URL(page.url()).searchParams.get('node'), null, 'Dragging opened a gene on ' + size);
    await plot.press('ArrowRight');
    await plot.press('ArrowDown');
    const beforeInspection = await viewport();
    assert.ok(beforeInspection[0] > afterDrag[0] && beforeInspection[1] > afterDrag[1], 'Arrow keys should pan the plot');

    const gene = await pointInPlot(true);
    await gesture(gene, touch ? 0 : 2);
    const back = page.getByRole('button', {name:'Back to gene network'});
    await back.waitFor();
    assert.equal(new URL(page.url()).searchParams.get('node'), gene.id);
    await back.click();
    assert.deepEqual(await viewport(), beforeInspection, 'Returning from a gene moved the viewport on ' + size);
    await reset.press('Enter');
    assert.deepEqual(await viewport(), initial, 'Keyboard reset should restore the full map');
    await controls.getByText('100%', {exact:true}).waitFor();
  } finally {
    if (touch) {
      await touch.send('Emulation.setTouchEmulationEnabled', {enabled:false});
      await touch.detach();
    }
  }
  const mode = page.getByRole('combobox', {name:'Gene labels'});
  await mode.selectOption({label:'All labels'});
  await checkCenterAnchor('All labels', '[data-gene="gene:zmynd11"] circle');
  await mode.selectOption({label:'Overview'});
  await reset.press('Enter');
  const color = page.getByRole('combobox', {name:'Color genes by'});
  assert.equal(await color.inputValue(), 'senescence', 'Atlas must default to senescence effect color mode');
  assert.equal(await color.locator('option[value="connections"]').count(), 0, 'Connections color option must be removed');
  await plot.locator('[data-gene][data-color-group="induces"]').first().waitFor();
  await plot.locator('[data-gene][data-color-group="genage-only"]').first().waitFor();
  assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Color mode overflows on ' + size);
  if (size === 'desktop') {
    const svgColored = page.waitForEvent('download');
    await page.getByRole('button', {name:'Download figure (SVG)'}).click();
    const coloredText = fs.readFileSync(await (await svgColored).path(), 'utf8');
    assert.match(coloredText, /Induces senescence/);
    assert.match(coloredText, /Inhibits senescence/);
  }
  await color.selectOption('source');
  await plot.locator('[data-gene][data-color-group="both"]').first().waitFor();
  await color.selectOption('senescence');
}

async function checkAtlasComparison(page, size) {
  const plot = page.getByRole('region', {name:'Gene network figure'});
  const compare = page.getByLabel('Highlight or hide a gene', {exact:true});
  const pathway = page.getByLabel('Reactome pathway', {exact:true});
  const tp53 = plot.getByRole('link', {name:'TP53', exact:true});
  const marked = () => plot.locator('[data-gene][data-highlighted]').evaluateAll(nodes => nodes.map(node => node.dataset.gene));
  const touch = size === 'phone' ? await page.context().newCDPSession(page) : null;
  if (touch) await touch.send('Emulation.setTouchEmulationEnabled', {enabled:true, maxTouchPoints:1});
  const activate = async name => {
    const button = page.getByRole('button', {name, exact:true});
    if (!touch) return button.press('Enter');
    await button.scrollIntoViewIfNeeded();
    const {x, y, width, height} = await button.boundingBox();
    await touch.send('Input.dispatchTouchEvent', {type:'touchStart', touchPoints:[{x:x + width / 2, y:y + height / 2}]});
    await touch.send('Input.dispatchTouchEvent', {type:'touchEnd', touchPoints:[]});
  };
  try {
    await compare.fill('TP53');
    await activate('Highlight');
    await page.getByText('Highlighted TP53', {exact:true}).waitFor();
    await compare.fill('EGFR');
    await activate('Highlight');
    if (!touch) await plot.locator('[data-label-for="gene:egfr"]').hover();
    await page.getByText('Highlighted EGFR, TP53', {exact:true}).waitFor();
    assert.equal(await page.getByRole('link', {name:'Compare EGFR and TP53'}).getAttribute('href'),
      new URL('compare/?a=EGFR&b=TP53', page.url()).pathname + '?a=EGFR&b=TP53');
    assert.deepEqual(await marked(), ['gene:egfr', 'gene:tp53']);
    assert.equal(new URL(page.url()).searchParams.get('node'), null, 'Comparing should keep the map open');
    await tp53.press('Enter');
    assert.equal(new URL(page.url()).searchParams.get('node'), 'gene:tp53');
    await page.getByRole('button', {name:'Back to gene network'}).press('Enter');
    assert.deepEqual(await marked(), ['gene:egfr', 'gene:tp53'], 'Returning from details lost the highlights');

    await compare.fill('TP53');
    await activate('Hide');
    await page.getByText('1,059 genes · 6,709 physical associations', {exact:true}).waitFor();
    assert.equal(await tp53.count(), 0);
    assert.deepEqual(await marked(), ['gene:egfr']);
    await page.getByText('Gene index (1,059)', {exact:true}).waitFor();
    await pathway.selectOption('R-HSA-111448');
    await page.getByText('2 genes · 1 physical association', {exact:true}).waitFor();
    assert.match(await pathway.locator('option:checked').textContent(), /\(2\)$/, 'Hidden pathway member counted on ' + size);
    assert.equal(await plot.locator('[data-gene]').count(), 2);
    assert.deepEqual(await marked(), []);
    const edgePath = plot.locator('path[data-pairs]');
    assert.equal((await edgePath.getAttribute('d')).split('M').length - 1, 1);
    await activate('Restore');
    await page.getByText('3 genes · 3 physical associations', {exact:true}).waitFor();
    assert.match(await pathway.locator('option:checked').textContent(), /\(3\)$/, 'Restored pathway member missing from count on ' + size);
    assert.equal((await edgePath.getAttribute('d')).split('M').length - 1, 3);
    assert.deepEqual(await marked(), ['gene:tp53']);
    assert.equal(new URL(await tp53.getAttribute('href'), page.url()).searchParams.get('reactome'), 'R-HSA-111448');
    await pathway.selectOption('');
    assert.deepEqual(await marked(), ['gene:egfr', 'gene:tp53'], 'Pathway filtering lost the comparison');
    await activate('Highlight');
    assert.deepEqual(await marked(), ['gene:egfr'], 'Highlight should toggle off');
    await page.getByRole('button', {name:'Show only highlighted genes', exact:true}).click();
    assert.equal(await plot.locator('[data-gene]').count(), 1, 'Show only highlighted should narrow the atlas');
    assert.equal(new URL(page.url()).searchParams.get('scope'), 'highlighted');
    await page.getByRole('button', {name:'Clear highlights', exact:true}).click();
    assert.deepEqual(await marked(), [], 'Clear highlights should remove all highlights');
    assert.equal(await plot.locator('[data-gene]').count(), 1060, 'Clear highlights should restore all atlas genes');
    assert.equal(new URL(page.url()).searchParams.get('highlight'), null, 'Clear highlights should remove highlight URL params');
    assert.equal(new URL(page.url()).searchParams.get('scope'), null, 'Clear highlights should remove scope URL param');
    await compare.fill('TP53');
    await activate('Highlight');
    assert.deepEqual(await marked(), ['gene:tp53']);
    await page.getByRole('button', {name:'Remove highlight for TP53', exact:true}).click();
    assert.deepEqual(await marked(), [], 'Clicking highlight chip remove should unhighlight TP53');
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Comparison controls overflow on ' + size);
  } finally {
    if (touch) {
      await touch.send('Emulation.setTouchEmulationEnabled', {enabled:false});
      await touch.detach();
    }
  }
}

async function checkAtlasLabels(page, size) {
  const plot = page.getByRole('region', {name:'Gene network figure'});
  const mode = page.getByRole('combobox', {name:'Gene labels'});
  const sample = () => plot.evaluate(el => {
    const {left, top} = el.getBoundingClientRect();
    const right = left + el.clientWidth, bottom = top + el.clientHeight;
    const visible = [...el.querySelectorAll('[data-gene]')].filter(link => {
      const mark = link.querySelector('circle').getBoundingClientRect();
      const x = (mark.left + mark.right) / 2, y = (mark.top + mark.bottom) / 2;
      return x >= left && x < right && y >= top && y < bottom;
    });
    const labels = [...el.querySelectorAll('[data-label-for]')];
    const names = new Map(labels.map(link => [link.dataset.labelFor, link.textContent]));
    const boxes = labels.map(link => link.firstElementChild.getBoundingClientRect());
    return {
      visible: visible.length,
      labels: labels.length,
      unlabeled: visible.filter(link => names.get(link.dataset.gene) !== link.getAttribute('aria-label')).map(link => link.dataset.gene),
      obscured: boxes.flatMap((a, i) => a.left < left - 1 || a.top < top - 1 || a.right > right + 1 || a.bottom > bottom + 1 ||
        a.height < 11 || boxes.slice(i + 1).some(b => a.left < b.right && a.right > b.left && a.top < b.bottom && a.bottom > b.top)
        ? [labels[i].textContent] : [])
    };
  });
  await page.mouse.move(0, 0);
  assert.equal(await mode.inputValue(), 'overview');
  const initial = await sample();
  assert.ok(initial.labels > 0 && initial.labels < initial.visible);

  const gene = plot.locator(`[data-gene="${initial.unlabeled[0]}"]`);
  await gene.focus();
  await plot.locator(`[data-label-for="${initial.unlabeled[0]}"]`).waitFor();
  await mode.focus();
  const zoom = page.getByRole('button', {name:'Zoom in'});
  for (let step = 0; step < 12; step++) await zoom.click();
  await page.getByRole('group', {name:'Map zoom controls'}).getByText('400%', {exact:true}).waitFor();
  const zoomed = await sample();
  assert.ok(zoomed.labels / zoomed.visible > initial.labels / initial.visible, 'Overview should label more of the visible genes at 4× on ' + size);
  assert.deepEqual(zoomed.obscured, [], 'Overview labels should fit at 4× on ' + size);

  await mode.selectOption({label:'All labels'});
  for (const pan of [false, true]) {
    if (pan) await plot.press('ArrowRight');
    const all = await sample();
    assert.ok(all.visible > 0, 'The labeled plot is empty on ' + size);
    assert.deepEqual(all.unlabeled, [], 'All visible genes should have names on ' + size);
    assert.deepEqual(all.obscured, [], 'All labels should fit on ' + size);
  }
  if (size === 'desktop') {
    const download = page.waitForEvent('download');
    await page.getByRole('button', {name:'Download figure (SVG)'}).click();
    const svg = fs.readFileSync(await (await download).path(), 'utf8');
    assert.equal([...svg.matchAll(/<text [^>]*text-anchor=/g)].length, 1060, 'The full SVG should include every gene name');
    assert.match(svg, /BioGRID 4\.4\.244 · GenAge 21 · CellAge 3/);
  }
  await mode.selectOption({label:'Overview'});
  await page.getByRole('button', {name:'Reset view'}).press('Enter');
}

async function inspectLayouts(page, base) {
  const directory = process.env.HALO_POLISH_IMAGES;
  if (directory) fs.mkdirSync(directory, {recursive:true});
  for (const [size, width, height] of [['desktop', 1440, 960], ['phone', 390, 844]]) {
    await page.setViewportSize({width, height});
    for (const [name, query] of [
      ['pathway', '?pathway=mtor&step=c1-4ebp1'],
      ['telomerase', '?pathway=telomere-extension&step=telomere-elongation'],
      ['atlas', '?view=atlas'],
      ['members', '?view=atlas&reactome=R-HSA-171319'],
      ['reactome', 'pathway/R-HSA-171319/'],
      ['reaction-search', 'reactions/?gene=7015'],
      ['gene-pairs', 'compare/?a=TP53&b=CDKN1A'],
      ['reaction-location', 'pathway/R-HSA-157579/#reactionVertex_164616_26'],
      ['pair', '?node=gene%3Amtor&layer=interactions&filter=RICTOR&edge=biogrid-2475-253260'],
      ['assays', 'entity/?id=gene%3Amtor&pmid=15268862&method=Affinity+Capture-Western#record-biogrid-2475-253260'],
      ['senescence', '?node=gene%3Aatf6&layer=aging']
    ]) {
      await page.goto(new URL(query, base).href);
      if (name === 'gene-pairs') {
        await page.getByRole('heading', {name:'TP53 and CDKN1A', exact:true}).waitFor();
        await page.getByRole('region', {name:'Shared pathway reactions (1)'}).getByRole('link', {name:'R-HSA-4647613'}).waitFor();
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Gene comparison overflows on ' + size);
        if (directory) await page.locator('main').screenshot({path:path.join(directory, size + '-' + name + '.png')});
        continue;
      }
      if (name === 'reaction-search') {
        await page.getByText('7 reactions assigned to TERT', {exact:true}).waitFor();
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Reaction search overflows on ' + size);
        if (directory) await page.locator('main').screenshot({path:path.join(directory, size + '-' + name + '.png')});
        continue;
      }
      if (name === 'reaction-location') {
        await page.locator('#reactionVertex_164616_26').getByRole('button', {name:'Locate in diagram'}).click();
        const plot = page.locator('.source-plot');
        await plot.locator('img').evaluate(image => image.decode());
        assert.equal(await plot.locator('[data-selected]').getAttribute('data-glyph'), 'reactionVertex_164616_26');
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Located reaction overflows on ' + size);
        if (directory) await plot.screenshot({path:path.join(directory, size + '-' + name + '.png')});
        continue;
      }
      if (name === 'reactome') {
        await page.locator('.source-plot img').evaluate(image => image.decode());
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Source diagram overflows on ' + size);
        if (directory) await page.locator('.source-plot').screenshot({path:path.join(directory, size + '-reactome.png')});
        continue;
      }
      if (name === 'assays') {
        const card = page.locator('#record-biogrid-2475-253260');
        await card.getByText('2 assay records from 1 paper.', {exact:true}).waitFor();
        assert.ok(await card.locator('td:last-child').evaluateAll(cells => cells.every(cell => {
          const digits = document.createRange();
          digits.selectNodeContents(cell);
          return digits.getClientRects().length === 1;
        })), `A BioGRID ID breaks across lines on ${size}`);
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `Assay table overflows on ${size}`);
        if (directory) await card.screenshot({path:path.join(directory, size + '-assays.png')});
        continue;
      }
      if (name === 'senescence') {
        await page.getByRole('button', {name:'Preview ATF6 and Cellular senescence'}).click();
        const card = page.getByRole('region', {name:'Selected relationship'});
        await card.getByText('6 observations from 2 papers.', {exact:true}).waitFor();
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `CellAge table overflows on ${size}`);
        if (directory) await card.screenshot({path:path.join(directory, size + '-senescence.png')});
        continue;
      }
      if (name === 'pathway') await page.getByRole('link', {name:'PubMed 12150926'}).waitFor();
      if (name === 'telomerase') await page.getByRole('link', {name:'PubMed 2805070'}).waitFor();
      if (name === 'atlas' || name === 'members') {
        const svg = page.locator('.gene-network-svg');
        await svg.waitFor();
        await page.waitForFunction(() => {
          const plot = document.querySelector('.network-viewport');
          return Math.abs(plot.clientWidth - plot.firstElementChild.getBoundingClientRect().width) < 2;
        });
        assert.equal(await svg.locator('[data-gene]').count(), name === 'atlas' ? 1060 : 8);
        assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `${name} overflows on ${size}`);
        if (directory) await page.locator('.graph-panel').screenshot({path:path.join(directory, size + '-' + name + '.png')});
        if (name === 'atlas') {
          await checkAtlasPan(page, size);
          await checkAtlasLabels(page, size);
          await checkAtlasComparison(page, size);
        } else {
          await page.getByRole('combobox', {name:'Gene labels'}).selectOption({label:'All labels'});
          assert.equal(await svg.locator('[data-label-for]').count(), 8);
        }
        continue;
      }
      if (name === 'pair') await page.getByRole('link', {name:'Jacinto E (2004)'}).waitFor();
      const figure = page.locator('.research-figure-plot');
      // Wait for the SVG to take its desktop or phone layout after hydration.
      await page.waitForFunction(narrow => {
        const label = document.querySelector('.research-figure-svg [data-molecule] text');
        return label?.getAttribute('font-size') === (narrow ? '11' : '14');
      }, size === 'phone');
      const scrolls = await figure.evaluate(el => el.scrollWidth > el.clientWidth);
      assert.equal(await page.locator('.figure-scroll').count(), Number(scrolls), `${name} scroll hint on ${size}`);
      if (name === 'pathway' || name === 'telomerase') await checkPathwayLabels(page);
      if (name === 'pair') {
        const labelClear = await figure.evaluate(el => {
          const text = el.querySelector('[data-relationship] text').getBoundingClientRect();
          return [...el.querySelectorAll('[data-molecule] .figure-mark')].every(node => {
            const box = node.getBoundingClientRect();
            return text.bottom <= box.top || text.top >= box.bottom || text.right <= box.left || text.left >= box.right;
          });
        });
        assert.ok(labelClear, `A gene box covers the relationship label on ${size}`);
      }
      assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `${name} overflows on ${size}`);
      if (directory) await page.locator(name === 'pathway' || name === 'telomerase' ? '.pathway-panel' : '.graph-panel')
        .screenshot({path:path.join(directory, size + '-' + name + '.png')});
      if (name === 'pathway') await checkPhosphorylation(page, base);
    }
  }
  for (const width of [320, 1200]) {
    await page.setViewportSize({width, height:900});
    await page.goto(new URL('pathway/R-HSA-1632852/', base).href);
    const targets = page.locator('.reaction-targets');
    await targets.scrollIntoViewIfNeeded();
    const missed = await targets.evaluate(svg => [...svg.querySelectorAll('a')].filter(anchor => {
      const circle = anchor.querySelector('circle');
      const center = new DOMPoint(circle.cx.baseVal.value, circle.cy.baseVal.value).matrixTransform(svg.getScreenCTM());
      return document.elementFromPoint(center.x, center.y)?.closest('[data-glyph]') !== anchor;
    }).map(anchor => anchor.dataset.glyph));
    assert.deepEqual(missed, [], 'A neighboring reaction captures the center of a macroautophagy symbol at ' + width);
    if (width === 320) {
      await page.goto(new URL('?view=atlas', base).href);
      await page.waitForFunction(() => {
        const plot = document.querySelector('.network-viewport');
        return plot?.querySelector('svg')?.viewBox.baseVal.width === plot?.clientWidth && !!plot;
      });
      assert.ok(await page.locator('.network-viewport').evaluate(plot => plot.scrollWidth === plot.clientWidth),
        'The full map should fit horizontally at 100% on a narrow screen');
    }
    await page.goto(new URL('?view=atlas&reactome=R-HSA-5696395', base).href);
    const svg = page.locator('.gene-network-svg');
    await svg.waitFor();
    await page.waitForFunction(() => document.querySelector('.network-viewport').clientWidth === document.querySelector('.gene-network-svg').clientWidth);
    const clear = await svg.evaluate(drawing => {
      const boxes = [...drawing.querySelectorAll('[data-label-for] text')].map(label => label.getBBox());
      return boxes.length === 23 && boxes.every((a, i) =>
        a.x >= 0 && a.x + a.width <= drawing.viewBox.baseVal.width &&
        boxes.slice(i + 1).every(b => a.x + a.width <= b.x || b.x + b.width <= a.x || a.y + a.height <= b.y || b.y + b.height <= a.y));
    });
    assert.ok(clear, 'Dense pathway gene labels overlap or fall outside the figure at ' + width + 'px');
    await page.getByRole('combobox', {name:'Gene labels'}).selectOption({label:'All labels'});
    assert.equal(await svg.locator('[data-label-for]').count(), 23);
  }
  for (const width of [320, 768, 1024]) {
    await page.setViewportSize({width, height:900});
    await page.goto(new URL('?pathway=telomere-extension', base).href);
    await page.waitForFunction(() => {
      const input = document.querySelector('[data-molecule="terc"] .figure-mark');
      const complex = document.querySelector('[data-molecule="telomerase-rnp"] .figure-mark');
      return input && complex && input.getBoundingClientRect().bottom < complex.getBoundingClientRect().top;
    });
    await checkPathwayLabels(page);
    await page.getByLabel('Relationship').selectOption('telomere-elongation');
    await page.getByRole('link', {name:'PubMed 2805070'}).waitFor();
    const roleFigure = page.locator('.research-figure-svg');
    assert.equal(await roleFigure.locator('[data-relationship]').count(), 7);
    assert.ok(await roleFigure.evaluate(plot => {
      const boxes = [...plot.querySelectorAll('[data-molecule] rect.figure-mark')].map(node => node.getBBox());
      return boxes.every((a, i) => boxes.slice(i + 1).every(b =>
        a.x + a.width <= b.x || b.x + b.width <= a.x || a.y + a.height <= b.y || b.y + b.height <= a.y
      ));
    }), 'Telomere elongation participant boxes overlap at ' + width + ' px');
    await page.getByLabel('Relationship').selectOption('telomerase-recruitment');
    const stimulator = roleFigure.getByRole('button', {name:/^Stimulation \(/});
    await stimulator.press('Enter');
    await page.locator('.pathway-role').getByText(/^Stimulation \(/).waitFor();
    assert.equal(await roleFigure.locator('[aria-current="true"] path[transform]').count(), 1);
    assert.equal(await page.getByRole('link', {name:'Reaction in the source diagram'}).getAttribute('href'),
      new URL('pathway/R-HSA-157579/#reactionVertex_163096_25', base).pathname + '#reactionVertex_163096_25');
  }
}

(async () => {
  const server = process.env.HALO_PAGES_URL ? null : await serve();
  const base = new URL(process.env.HALO_PAGES_URL || `http://127.0.0.1:${server.address().port}/halo/`);
  let browser;
  try {
    browser = await chromium.launch({
      executablePath: process.env.PW_CHROME || '/usr/bin/google-chrome',
      ignoreDefaultArgs:['--hide-scrollbars']
    });
    const page = await browser.newPage({ viewport: {width: 390, height: 844} });
    const errors = [];
    const requests = [];
    page.on('pageerror', error => errors.push(error.message));
    page.on('request', request => requests.push(request.url()));
    await page.goto(new URL('?pathway=mtor', base).href);
    const brand = await page.locator('a.brand img').evaluate(async img => {
      await img.decode();
      return img.currentSrc;
    });
    const tabIcon = await page.locator('link[rel="icon"]').evaluate(link => link.href);
    assert.equal(tabIcon, brand, 'The favicon must use the header mark');
    assert.ok(tabIcon.startsWith(new URL('_astro/', base).href), 'The favicon must use the fingerprinted Pages asset');
    const iconFile = await page.request.get(tabIcon);
    assert.ok(iconFile.ok());
    assert.match(iconFile.headers()['content-type'], /^image\/svg\+xml/);
    assert.deepEqual(await iconFile.body(), fs.readFileSync(path.join(__dirname, 'src/assets/halo.svg')));
    const bookmarkedMark = await page.request.get(new URL('halo.svg', base).href);
    assert.ok(bookmarkedMark.ok());
    assert.deepEqual(await bookmarkedMark.body(), await iconFile.body());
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
    const { pathways } = await pathwayData.json();
    const reactionSources = {
      'c1-4ebp1': ['R-HSA-165159', 'reactionVertex_165692_102'],
      'c1-s6k1': ['R-HSA-165159', 'reactionVertex_165718_68'],
      'c1-ulk1': ['R-HSA-1632852', 'reactionVertex_5672010_10'],
      'ampk-ulk1': ['R-HSA-1632852', 'reactionVertex_5665868_14'],
      'ulk1-becn1': ['R-HSA-1632852', 'reactionVertex_5679205_12220'],
      'atm-tp53': ['R-HSA-2559586', 'reactionVertex_5693609_9999539'],
      'tp53-cdkn1a': ['R-HSA-69620', 'reactionVertex_6803388_9999552'],
      'telomerase-recruitment': ['R-HSA-157579', 'reactionVertex_163096_25'],
      'telomerase-alignment': ['R-HSA-157579', 'reactionVertex_163099_27'],
      'telomere-elongation': ['R-HSA-157579', 'reactionVertex_163090_21']
    };
    for (const excerpt of pathways) {
      await pathway.getByLabel('Pathway', {exact:true}).selectOption(excerpt.id);
      const labels = new Map(excerpt.nodes.map(node => [node.id, node.label]));
      for (const edge of excerpt.edges) {
        const title = edge.title ?? [labels.get(edge.from), edge.label, labels.get(edge.to)].join(' ');
        const step = figure.getByRole('button', {name:title, exact:true});
        await step.press('Enter');
        assert.equal(await pathway.getByLabel('Relationship').inputValue(), edge.id);
        const reactionSource = reactionSources[edge.id];
        const selected = reactionSource
          ? figure.locator('[data-molecule="' + reactionSource[1] + '"] a')
          : step;
        assert.equal(await selected.getAttribute('aria-current'), 'true', title);
        if (reactionSource) {
          const [diagram, glyph] = reactionSource;
          const href = new URL('pathway/' + diagram + '/#' + glyph, base);
          assert.equal(await selected.getAttribute('href'), href.pathname + href.hash);
          await figure.locator('[data-relationship][data-reactome="' + edge.reactome + '"]').first().waitFor();
        }
        const source = pathway.getByRole('link', {name:'Reactome ' + edge.reactome, exact:true});
        assert.equal(await source.getAttribute('href'), 'https://reactome.org/content/detail/' + edge.reactome);
        for (const pmid of edge.pmids) {
          assert.equal(await pathway.getByRole('link', {name:'PubMed ' + pmid}).getAttribute('href'),
            'https://pubmed.ncbi.nlm.nih.gov/' + pmid + '/');
        }
        if (reactionSource) await pathway.getByRole('button', {name:'Show pathway overview'}).click();
      }
    }
    await page.getByRole('link', {name:'Pathways (178)', exact:true}).click();
    const directory = page.getByRole('region', {name:'Reactome pathway directory'});
    await directory.getByText('178 of 178 pathways').waitFor();
    assert.equal(await directory.locator('tbody tr').count(), 178);
    await directory.getByLabel('Process', {exact:true}).selectOption('R-HSA-157579');
    await directory.getByLabel('Find a pathway').fill('R-HSA-171319');
    assert.equal(await directory.locator('tbody tr').count(), 1);
    await directory.getByRole('link', {name:'Telomere Extension By Telomerase', exact:true}).waitFor();
    assert.equal(await directory.getByRole('link', {name:/Reactome diagram for/}).getAttribute('href'),
      'https://reactome.org/PathwayBrowser/#/R-HSA-171319');
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Pathway directory overflows');
    await directory.getByRole('link', {name:'Telomere Extension By Telomerase', exact:true}).click();
    await page.getByRole('heading', {name:'Parent diagram', exact:true}).waitFor();
    const chart = page.getByRole('region', {name:'Diagram for Telomere Maintenance', exact:true});
    await chart.getByRole('img').evaluate(image => image.decode());
    await chart.getByRole('button', {name:'Actual size'}).click();
    assert.ok(await chart.locator('.source-plot').evaluate(plot => plot.scrollWidth > plot.clientWidth));
    await chart.getByRole('button', {name:'Fit diagram'}).click();
    await chart.getByLabel('Find a reaction or participant').fill('RUVBL2');
    const named = chart.locator('#reactionVertex_164616_26');
    await named.locator(':scope > summary').click();
    await named.getByText('Stimulators', {exact:true}).waitFor();
    assert.equal(await named.getByRole('link', {name:'Reactome R-HSA-164616'}).getAttribute('href'),
      'https://reactome.org/content/detail/R-HSA-164616');
    await named.getByText('RUVBL2, RUVBL1', {exact:true}).waitFor();
    const href = await named.getByRole('link', {name:/Link to/}).getAttribute('href');
    await named.getByRole('link', {name:/Link to/}).click();
    await page.reload();
    assert.ok(await page.locator(href).evaluate(details => details.open));
    const reactionsHref = await chart.getByRole('link', {name:'Download reaction JSON'}).getAttribute('href');
    const reactionData = await (await page.request.get(new URL(reactionsHref, base).href)).json();
    assert.equal(reactionData.diagram, 'R-HSA-157579');
    assert.deepEqual(reactionData.reactions.find(row => '#' + row.glyph === href).outputs, ['Telomerase RNP']);
    await page.goto(new URL('pathway/R-HSA-73894/', base).href);
    await page.getByRole('heading', {name:'Pathway diagram', exact:true}).waitFor();
    assert.ok(await page.locator('details.subpathways').evaluate(details => details.open));
    assert.equal(await page.getByLabel('Find a reaction or participant').count(), 0);
    await page.goto(new URL('?view=pathways&q=R-HSA-171319&process=R-HSA-157579', base).href);
    await directory.getByText('1 of 178 pathways').waitFor();
    await directory.getByRole('link', {name:'Explore Telomere Extension By Telomerase genes', exact:true}).click();
    await page.locator('.gene-network-svg [data-pairs="6"]').waitFor();
    await page.goBack();
    await directory.getByText('1 of 178 pathways').waitFor();
    assert.equal(await directory.getByLabel('Process', {exact:true}).inputValue(), 'R-HSA-157579');
    await page.getByRole('link', {name:'Simplified diagrams (4)', exact:true}).click();
    const diagrams = page.getByRole('region', {name:'Simplified pathway diagrams', exact:true});
    await diagrams.getByText(/links to 57 original Reactome diagrams/).waitFor();
    const overview = diagrams.locator('svg.research-figure-svg');
    await overview.getByRole('link', {name:'mTORC1 phosphorylates ULK1 (Ser758)', exact:true}).waitFor();
    assert.equal(await overview.locator('[data-molecule="mtorc1"]').count(), 1);
    assert.equal(await overview.locator('[data-relationship]').count(), pathways.reduce((n, p) => n + p.edges.length, 0));
    const figureDownload = page.waitForEvent('download');
    await diagrams.getByRole('button', {name:'Download figure (SVG)'}).click();
    const downloadedFigure = fs.readFileSync(await (await figureDownload).path(), 'utf8');
    assert.match(downloadedFigure, /<svg[^>]+xmlns="http:\/\/www.w3.org\/2000\/svg"/);
    assert.match(downloadedFigure, /Reactome 98/);
    assert.match(downloadedFigure, /data-reactome="R-HSA-5672010"/);
    for (const title of ['mTOR signaling and autophagy initiation', 'DNA damage response', 'Telomere extension']) {
      await overview.getByText(title, {exact:true}).waitFor();
      assert.ok(downloadedFigure.includes('>' + title + '</text>'), 'Missing SVG heading for ' + title);
    }
    assert.match(downloadedFigure, /stroke-dasharray="6 4"/);
    assert.doesNotMatch(downloadedFigure, /<a\s/);
    await overview.getByRole('link', {name:'mTORC1 phosphorylates ULK1 (Ser758)', exact:true}).press('Enter');
    await pathway.getByRole('link', {name:'Reactome R-HSA-5672010'}).waitFor();
    await page.goBack();
    await overview.waitFor();
    await overview.getByRole('link', {name:'Telomerase extends the telomeric G strand'}).press('Enter');
    await pathway.getByRole('link', {name:'Reactome R-HSA-163090'}).waitFor();
    await pathway.getByRole('button', {name:'Show pathway overview'}).click();
    await figure.getByRole('button', {name:'TERT', exact:true}).press('Enter');
    await pathway.getByRole('link', {name:'Gene page for TERT'}).click();
    const telomereLink = page.getByRole('link', {name:'View in Telomere extension'});
    assert.equal(new URL(await telomereLink.getAttribute('href'), base).href,
      new URL('?pathway=telomere-extension&molecule=tert', base).href);
    await page.locator('.pathway-memberships summary').click();
    await page.getByRole('link', {name:'Telomere Extension By Telomerase', exact:true}).waitFor();
    await page.goto(base.href);
    const map = page.getByRole('region', {name:'Gene atlas'});
    const atlas = map.locator('svg.research-figure-svg');
    const network = map.locator('svg.gene-network-svg');
    await network.waitFor();
    const snapshot = await (await page.request.get(new URL('data/map.json', base).href)).json();
    const assignments = await (await page.request.get(new URL('data/reactome-pathways.json', base).href)).json();
    const catalog = snapshot.entities.filter(gene => gene.type === 'Gene');
    const pairs = snapshot.relations.filter(link => link.extraction_method === 'biogrid_release');
    const expectedIds = list => list.map(gene => gene.id).sort();
    const shownIds = () => network.locator('[data-gene]').evaluateAll(nodes => nodes.map(n => n.dataset.gene).sort());
    assert.deepEqual(await shownIds(), expectedIds(catalog));
    assert.equal(await network.locator('[data-degree="0"]').count(), 175);
    assert.equal(await network.locator('path[data-pairs]').getAttribute('data-pairs'), '6932');
    const pick = map.getByRole('combobox', {name:'Reactome pathway', exact:true});
    assert.equal(await pick.locator('optgroup').count(), 14);
    assert.equal(await pick.locator('optgroup option').count(), assignments.pathways.length);
    assert.equal(assignments.pathways.length, 178);
    const first = network.locator('[data-gene][tabindex="0"]');
    await first.focus();
    await page.keyboard.press('ArrowRight');
    assert.equal(await first.getAttribute('aria-label'), catalog.map(g => g.label).sort((a,b) => a.localeCompare(b))[1]);
    await map.getByRole('button', {name:'Zoom in'}).click();
    assert.ok(await map.locator('.network-viewport').evaluate(el => el.scrollWidth > el.clientWidth));
    await map.getByRole('button', {name:'Zoom out'}).click();
    const solo = network.locator('[data-degree="0"]').first();
    const single = await solo.getAttribute('data-gene');
    await solo.press('Enter');
    await map.locator('#map-selection-title:focus').waitFor();
    assert.equal(new URL(page.url()).searchParams.get('node'), single);
    await page.goBack();
    await solo.and(page.locator(':focus')).waitFor();
    await pick.selectOption('unassigned');
    assert.equal((await shownIds()).length, 732);
    await pick.selectOption('R-HSA-73894');
    assert.equal((await shownIds()).length, 83);
    await pick.selectOption('R-HSA-171319');
    const members = assignments.pathways.find(pathway => pathway.id === 'R-HSA-171319').genes;
    const selectedGenes = catalog.filter(gene => Object.hasOwn(members, gene.ids.entrez));
    assert.deepEqual(await shownIds(), expectedIds(selectedGenes));
    const memberIds = new Set(expectedIds(selectedGenes));
    const selectedPairs = pairs.filter(edge => memberIds.has(edge.from) && memberIds.has(edge.to));
    const geometry = await network.evaluate(svg => ({
      positions:Object.fromEntries([...svg.querySelectorAll('[data-gene]')].map(link => {
        const node = link.querySelector('circle');
        return [link.dataset.gene, node.getAttribute('cx') + ' ' + node.getAttribute('cy')];
      })),
      lines:svg.querySelector('path[data-pairs]').getAttribute('d').split('M').filter(Boolean).sort()
    }));
    assert.deepEqual(geometry.lines, selectedPairs.map(p => geometry.positions[p.from] + 'L' + geometry.positions[p.to]).sort());
    assert.equal(selectedPairs.length, 6);
    await page.reload();
    await map.getByRole('heading', {name:'Telomere Extension By Telomerase', exact:true}).waitFor();
    const networkDownload = page.waitForEvent('download');
    await map.getByRole('button', {name:'Download figure (SVG)'}).click();
    const vector = fs.readFileSync(await (await networkDownload).path(), 'utf8');
    assert.match(vector, /BioGRID 4.4.244/);
    assert.match(vector, /R-HSA-171319/);
    assert.match(vector, /data-pairs="6"/);
    assert.doesNotMatch(vector, /<a\s/);
    await map.locator('.network-directory summary').click();
    const entry = map.locator('.network-directory').getByRole('link', {name:'TERT', exact:true});
    await entry.waitFor();
    assert.equal(await map.locator('.network-directory li').count(), 8);
    await map.getByRole('button', {name:'Zoom in'}).click();
    await entry.press('Enter');
    await map.locator('#map-selection-title:focus').waitFor();
    await map.getByRole('button', {name:'Back to gene network'}).press('Enter');
    await entry.and(page.locator(':focus')).waitFor();
    assert.equal(await pick.inputValue(), 'R-HSA-171319');
    assert.ok(await map.locator('.network-viewport').evaluate(el => el.scrollWidth > el.clientWidth));
    await map.getByRole('link', {name:'Simplified diagram', exact:true}).click();
    await pathway.getByRole('heading', {name:'Telomere extension', exact:true}).waitFor();
    await page.goto(new URL('?view=atlas', base).href);
    await network.waitFor();
    const colorModeSelect = map.getByLabel('Color genes by');
    await colorModeSelect.selectOption('regime');
    await map.locator('[data-gene="gene:ctsb"][data-color-group="safe_editable"]').waitFor();
    await map.locator('[data-gene="gene:tp53"][data-color-group="locked_clonal"]').waitFor();
    await colorModeSelect.selectOption('sc_organs');
    await map.locator('[data-gene="gene:ctsb"][data-color-group="pan-organ"]').waitFor();
    await colorModeSelect.selectOption('trials');
    await map.locator('[data-gene="gene:mtor"][data-color-group="stopped-flag"]').waitFor();
    await colorModeSelect.selectOption('causal');
    await map.locator('[data-gene="gene:bcl2l1"][data-color-group="damaging-mr"]').waitFor();
    await map.locator('[data-gene="gene:cdkn2b"][data-color-group="protective-mr"]').waitFor();
    await colorModeSelect.selectOption('transcriptomics');
    await map.locator('[data-gene="gene:mif"][data-color-group="blood-down"]').waitFor();
    await map.locator('[data-gene="gene:cdkn1a"][data-color-group="blood-up"]').waitFor();
    await colorModeSelect.selectOption('methylation');
    await map.locator('[data-gene="gene:foxo3"][data-color-group="mortality"]').waitFor();
    await map.locator('[data-gene="gene:prkaa2"][data-color-group="clock"]').waitFor();
    await colorModeSelect.selectOption('structure');
    await map.locator('[data-gene="gene:mif"][data-color-group="well-ordered"]').waitFor();
    await map.locator('[data-gene="gene:foxo3"][data-color-group="disordered"]').waitFor();
    await colorModeSelect.selectOption('senescence');
    assert.ok((await map.locator('.graph-stage').boundingBox()).height >= 390);
    const panelBounds = await map.boundingBox();
    const findBounds = await map.getByRole('button', {name:'Find'}).boundingBox();
    assert.ok(findBounds.x + findBounds.width < panelBounds.x + panelBounds.width, 'The map clipped its search button');
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    await map.getByLabel('Find a gene or graph node').fill('FRAP1');
    await map.getByRole('button', {name:'Find'}).click();
    assert.equal(new URL(page.url()).searchParams.get('node'), 'gene:mtor');
    await page.goto(new URL('?node=gene%3Afoxa1', base).href);
    await page.getByRole('heading', {name:/FOXA1 connections/}).waitFor();
    const foxa1Anchor = atlas.locator('[data-molecule="gene:foxa1"]');
    assert.equal(await foxa1Anchor.getAttribute('data-senescence-group'), 'induces', 'FOXA1 center node must use induces senescence color group');
    assert.equal(await foxa1Anchor.locator('rect').getAttribute('stroke'), '#c44d34', 'FOXA1 center box stroke must match Induces senescence (#c44d34)');
    await page.goto(new URL('?node=gene%3Amtor', base).href);
    await page.getByRole('heading', {name:/MTOR connections/}).waitFor();
    await map.getByText('29 connections shown', {exact:true}).waitFor();
    assert.equal(await atlas.locator('[data-relationship]').count(), 29);
    const connections = map.getByRole('table', {name:'MTOR connections'});
    assert.equal(await connections.locator('tbody tr').count(), 29);
    const radialBox = await atlas.evaluate(svg => {
      const vb = svg.viewBox.baseVal;
      const center = svg.querySelector('[data-molecule="gene:mtor"] rect').getBBox();
      const cx = center.x + center.width / 2, cy = center.y + center.height / 2;
      const partners = [...svg.querySelectorAll('[data-molecule^="partner-"] .figure-mark')].map(el => {
        const b = el.getBBox();
        return { x: b.x + b.width / 2, y: b.y + b.height / 2 };
      });
      return {
        height: vb.height,
        above: partners.some(p => p.y < cy - 60),
        below: partners.some(p => p.y > cy + 60),
        left: partners.some(p => p.x < cx - 80),
        right: partners.some(p => p.x > cx + 80),
      };
    });
    assert.ok(radialBox.height < 950, 'MTOR radial figure should stay compact without tall vertical overflow');
    assert.ok(radialBox.above && radialBox.below && radialBox.left && radialBox.right, 'MTOR partners should surround the center on all sides');
    assert.match(await map.locator('.radial-canvas').evaluate(el => getComputedStyle(el).cursor), /^url\(.+, grab$/, 'Gene connections canvas should use black hand cursor');
    const [radialSvgDl] = await Promise.all([
      page.waitForEvent('download'),
      map.getByRole('button', {name:'Download figure (SVG)'}).click(),
    ]);
    assert.match(fs.readFileSync(await radialSvgDl.path(), 'utf8'), /BioGRID physical association/);
    assert.equal(await atlas.locator('[data-relationship] path[transform]').count(), 0, 'Atlas associations acquired directional arrowheads');
    const canvasBox = await map.locator('.radial-canvas').boundingBox();
    await page.mouse.move(canvasBox.x + 18, canvasBox.y + 18);
    await page.mouse.down();
    await page.mouse.move(canvasBox.x + 78, canvasBox.y + 42, {steps: 5});
    await page.mouse.up();
    const panXAfter = Number(await atlas.locator('.radial-camera').getAttribute('data-pan-x'));
    assert.ok(panXAfter > 10, 'Dragging radial canvas at 100% zoom should pan smoothly (got panX=' + panXAfter + ')');
    await map.getByRole('button', {name:'Reset', exact:true}).click();
    const firstPartner = atlas.locator('[data-molecule^="partner-"]').first();
    const pBox = await firstPartner.boundingBox();
    await page.mouse.move(pBox.x + pBox.width / 2, pBox.y + pBox.height / 2);
    await page.mouse.down();
    await page.mouse.move(pBox.x + pBox.width / 2 + 45, pBox.y + pBox.height / 2 + 30, {steps: 5});
    await page.mouse.up();
    assert.equal(await firstPartner.getAttribute('data-moved'), 'true', 'Dragging a partner node should reposition it');
    await map.getByRole('button', {name:'Reset', exact:true}).click();
    const legendGroup = map.getByRole('group', {name:'Filter diagram highlight by interaction line type'});
    await legendGroup.getByRole('button', {name:/^Inhibits \(\d+\)$/}).waitFor();
    await legendGroup.getByRole('button', {name:/^Activates \(\d+\)$/}).waitFor();
    assert.ok(await atlas.locator('[data-interaction-kind="inhibits"]').count() > 0, 'MTOR should show distinct inhibits edges');
    assert.ok(await atlas.locator('[data-interaction-kind="activates"]').count() > 0, 'MTOR should show distinct activates edges');
    await legendGroup.getByRole('button', {name:/^Inhibits \(\d+\)$/}).click();
    await legendGroup.getByRole('button', {name:'Show all', exact:true}).click();
    const interactionSelect = map.getByLabel('Interaction type');
    await interactionSelect.selectOption('shared-reaction');
    await map.getByText('5 connections shown', {exact:true}).waitFor();
    assert.equal(await connections.locator('tbody tr').count(), 5);
    await connections.getByRole('button', {name:'Preview MTOR and RPTOR'}).click();
    const rptorPreview = map.getByRole('region', {name:'Selected interaction'});
    await rptorPreview.getByText('Directed causal signaling (SIGNOR 4.0)', {exact:true}).waitFor();
    await rptorPreview.getByText('Shared Reactome reactions (15)', {exact:true}).waitFor();
    await rptorPreview.getByText(/Opposite to MTOR/).waitFor();
    await rptorPreview.getByRole('button', {name:'Clear pair preview'}).click();
    await interactionSelect.selectOption('');
    await map.getByText('29 connections shown', {exact:true}).waitFor();
    await page.goto(new URL('?node=gene%3Amyc', base).href);
    await map.getByText('231 connections shown', {exact:true}).waitFor();
    assert.equal(await atlas.locator('[data-relationship]').count(), 231);
    const mycHeight = await atlas.evaluate(svg => svg.viewBox.baseVal.height);
    assert.ok(mycHeight < 1450, 'High-degree hub MYC should stay compact in radial layout (got ' + mycHeight + ')');
    await page.getByRole('button', {name:'Zoom in connections'}).click();
    await page.getByRole('group', {name:'Connection diagram zoom'}).getByText('150%', {exact:true}).waitFor();
    await page.getByRole('button', {name:'Rotate diagram clockwise'}).click();
    await map.locator('.radial-meta-pill').getByText(/360° layout, 30°/).waitFor();
    await page.getByRole('button', {name:'Fullscreen', exact:true}).click();
    const fsDialog = page.locator('figure[data-fullscreen="true"]');
    await fsDialog.waitFor();
    await fsDialog.getByRole('button', {name:'Exit fullscreen', exact:true}).first().waitFor();
    await fsDialog.getByLabel('Spotlight partner gene').fill('TP53');
    await fsDialog.getByLabel('Spotlight partner gene').press('Enter');
    await fsDialog.getByRole('region', {name:'Selected connection summary'}).waitFor();
    await page.keyboard.press('Escape');
    assert.equal(await fsDialog.count(), 0, 'Escape should exit fullscreen radial view');
    await page.getByRole('button', {name:'Reset', exact:true}).click();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'MYC radial hub overflows');
    await page.goto(new URL('?node=gene%3Amtor', base).href);
    await map.getByText('29 connections shown', {exact:true}).waitFor();
    await map.getByRole('button', {name:'Fullscreen', exact:true}).waitFor();
    await map.getByRole('button', {name:'Zoom in connections'}).waitFor();
    await map.getByRole('button', {name:'Back to gene network'}).click();
    await network.waitFor();
    assert.equal(new URL(page.url()).searchParams.get('view'), 'atlas');
    await page.goBack();
    await map.getByText('29 connections shown', {exact:true}).waitFor();
    await map.getByRole('combobox', {name:'Show'}).selectOption('aging');
    await connections.getByText('Senescence observation', {exact:true}).waitFor();
    await connections.getByText('Catalogue listing', {exact:true}).waitFor();
    assert.equal(await connections.getByRole('row').count(), 3);
    await connections.getByRole('button', {name:'Preview MTOR and Cellular senescence'}).click();
    await map.getByRole('region', {name:'Selected relationship'}).getByRole('link', {name:'PMID 31219803'}).waitFor();
    await map.getByRole('combobox', {name:'Show'}).selectOption('interactions');
    const filter = map.getByLabel('Filter connections');
    await filter.fill('RICTOR');
    assert.equal(await atlas.locator('[data-relationship]').count(), 1, 'The diagram must follow the connection filter');
    assert.equal(await connections.getByRole('row').count(), 2);
    await atlas.getByRole('button', {name:/Physical association.*RICTOR/i}).press('Enter');
    const preview = map.getByRole('region', {name:'Selected interaction'});
    await preview.getByRole('link', {name:'Jacinto E (2004)'}).waitFor();
    await preview.getByText(/association within a complex/).waitFor();
    assert.equal(new URL(page.url()).searchParams.get('edge'), 'biogrid-2475-253260');
    await page.reload();
    await preview.getByRole('link', {name:'Jacinto E (2004)'}).waitFor();
    assert.equal(await filter.inputValue(), 'RICTOR');
    await filter.fill('no-such-partner');
    assert.equal(await preview.count(), 0, 'An excluded pair still has an open preview');
    assert.equal(await atlas.locator('[data-relationship]').count(), 0);
    assert.equal(await connections.count(), 0);
    await map.getByRole('button', {name:'Clear filter', exact:true}).click();
    assert.equal(await atlas.locator('[data-relationship]').count(), 27);
    await filter.fill('RICTOR');
    await connections.getByRole('button', {name:'Preview MTOR and RICTOR'}).click();
    await preview.getByRole('link', {name:'Jacinto E (2004)'}).waitFor();
    assert.equal(await map.getByRole('combobox', {name:'Show'}).inputValue(), 'interactions');
    const paper = preview.getByRole('listitem').filter({hasText:'Sarbassov DD (2004)'});
    assert.match(await paper.innerText(), /Affinity Capture-Western/, 'A second method from the same paper was omitted');
    await paper.getByRole('link', {name:'View 3 assays for PMID 15268862'}).click();
    const interaction = page.locator('#record-biogrid-2475-253260');
    const assays = interaction.getByRole('table', {name:'MTOR and RICTOR assay records'});
    await interaction.getByText('3 assay records from 1 paper.', {exact:true}).waitFor();
    assert.equal(await interaction.getByLabel('Paper', {exact:true}).inputValue(), '15268862');
    assert.match(await interaction.getByLabel('Paper', {exact:true}).locator('option:checked').textContent(), /^PMID 15268862/);
    await interaction.getByLabel('Experimental method').selectOption('Affinity Capture-Western');
    await page.reload();
    await interaction.getByText('2 assay records from 1 paper.', {exact:true}).waitFor();
    assert.deepEqual(await assays.locator('tbody tr td:last-child').allTextContents(), ['251020', '251021']);
    const [paperTsv] = await Promise.all([
      page.waitForEvent('download'), interaction.getByRole('button', {name:'Download assays (TSV)'}).click()
    ]);
    assert.equal(paperTsv.suggestedFilename(), 'halo-mtor-rictor-pmid-15268862-affinity-capture-western.tsv');
    const studyRows = fs.readFileSync(await paperTsv.path(), 'utf8').trimEnd().split('\n').slice(1);
    assert.deepEqual(studyRows.map(row => row.split('\t').slice(3, 5)), [['251020', '15268862'], ['251021', '15268862']]);
    await interaction.getByLabel('Experimental method').selectOption('Two-hybrid');
    await interaction.getByText('No assays match these filters.', {exact:true}).waitFor();
    assert.ok(await interaction.getByRole('button', {name:'Download assays (TSV)'}).isDisabled());
    await interaction.getByRole('button', {name:'Clear filters'}).click();
    assert.equal(await interaction.getByRole('status').textContent(), '85 assay records from 55 papers.');
    assert.ok(!new URL(page.url()).searchParams.has('pmid'));
    await page.goBack();
    await preview.getByRole('link', {name:'View all 85 records'}).click();
    await interaction.getByRole('link', {name:'PMID 15467718'}).first().waitFor();
    await interaction.getByLabel('Experimental method').selectOption('Affinity Capture-MS');
    await interaction.getByRole('link', {name:'PMID 15268862'}).first().waitFor();
    await page.reload();
    await interaction.getByRole('link', {name:'PMID 15268862'}).first().waitFor();
    assert.equal(await interaction.getByLabel('Experimental method').inputValue(), 'Affinity Capture-MS');
    assert.equal(await interaction.getByRole('status').textContent(), '10 assay records from 8 papers.');
    assert.equal(await assays.locator('tbody tr').count(), 10);
    const [tsv] = await Promise.all([
      page.waitForEvent('download'), interaction.getByRole('button', {name:'Download assays (TSV)'}).click()
    ]);
    assert.equal(tsv.suggestedFilename(), 'halo-mtor-rictor-affinity-capture-ms.tsv');
    const raw = fs.readFileSync(await tsv.path(), 'utf8').trimEnd().split('\n');
    const fields = raw.shift().split('\t');
    const records = raw.map(line => Object.fromEntries(line.split('\t').map((value, i) => [fields[i], value])));
    const detail = await (await page.request.get(new URL('data/entities/gene--mtor.json', base).href)).json();
    const pair = detail.relations.find(r => r.id === 'biogrid-2475-253260');
    const expected = pair.evidence.filter(record => record.experimental_method === 'Affinity Capture-MS');
    assert.deepEqual(records.map(r => [r.biogrid_id, r.pmid, r.source_a, r.source_b, r.source_release]),
      expected.map(r => [r.source_id, r.pmid, ...r.source_participants, r.source]));
    await interaction.getByLabel('Experimental method').selectOption('');
    assert.equal(await interaction.getByRole('status').textContent(), '85 assay records from 55 papers.');
    assert.equal(await assays.locator('tbody tr').count(), 15);
    const [allAssays] = await Promise.all([
      page.waitForEvent('download'), interaction.getByRole('button', {name:'Download assays (TSV)'}).click()
    ]);
    assert.equal(fs.readFileSync(await allAssays.path(), 'utf8').trimEnd().split('\n').length, 86);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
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
    await page.getByRole('tab', {name:/Clinical & safety/}).click();
    await page.getByRole('heading', {name:/Clinical drugs & tractability/}).waitFor();
    await page.getByRole('tab', {name:/Expression & mouse model/}).click();
    await page.getByRole('heading', {name:/Human organ expression across 10 aging tissues/}).waitFor();
    await page.getByRole('heading', {name:/Mammalian mouse knockout model/}).waitFor();
    await page.getByRole('tab', {name:/Network & signaling/}).click();
    await page.getByRole('heading', {name:/SIGNOR 4\.0 directed causal signaling/}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Entity profile page overflows');
    assert.equal(new URL(page.url()).pathname, new URL('entity/', base).pathname);

    await page.goto(new URL('explorer/', base).href);
    const lookup = page.getByLabel('Gene symbol, name or NCBI Gene ID');
    const summary = page.getByRole('region', {name:'Gene summary'});
    await lookup.fill('FOXO');
    await page.getByRole('button', {name:'Find genes'}).click();
    await page.getByRole('button', {name:/^FOXO3\b/}).click();
    await summary.getByRole('heading', {name:'FOXO3', exact:true}).waitFor();
    assert.equal(new URL(page.url()).searchParams.get('q'), 'FOXO');
    await summary.getByRole('link', {name:'Explore FOXO3 in the atlas'}).click();
    await map.getByRole('heading', {name:'FOXO3', exact:true}).waitFor();
    await page.goBack();
    await page.reload();
    await summary.getByRole('heading', {name:'FOXO3', exact:true}).waitFor();
    assert.equal(await lookup.inputValue(), 'FOXO');
    await lookup.fill('');
    await page.getByRole('button', {name:'Find genes'}).click();
    await page.getByRole('button', {name:'Next', exact:true}).click();
    await page.getByText(/Showing 21–40 of/).waitFor();
    await page.reload();
    await page.getByText(/Showing 21–40 of/).waitFor();
    await page.goBack();
    await page.getByText(/Showing 1–20 of/).waitFor();

    const allowSearchScript = await openBeforeIslandLoads(page, new URL('search/', base).href, 'SearchIsland');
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

    await page.getByRole('link', {name:'Data', exact:true}).click();
    await page.getByRole('link', {name:'Source coverage', exact:true}).click();
    await page.getByText('1060 genes and 8188 public relations in this graph.').waitFor();
    await page.getByRole('link', {name:'Downloads', exact:true}).click();
    const tsvHref = await page.getByRole('link', {name:'Download gene-to-pathway assignments (TSV)'}).getAttribute('href');
    const exported = await (await page.request.get(new URL(tsvHref, base).href)).text();
    const [tsvHeader, ...memberships] = exported.trimEnd().split('\n');
    assert.equal(tsvHeader.split('\t')[0], 'ncbi_gene_id');
    assert.equal(memberships.length, 2064);
    assert.ok(memberships.some(row => row === '7015\tR-HSA-171319\tTelomere Extension By Telomerase\tTAS\tR-HSA-157579\t98'));
    const downloadLink = page.getByRole('link', {name:'Download halo.json', exact:true});
    await downloadLink.waitFor();
    assert.equal(new URL(await downloadLink.getAttribute('href'), base).href, new URL('data/halo.json', base).href);
    assert.ok(requests.every(url => !url.endsWith('/data/halo.json')), 'Export prefetched the full graph');
    const [saved] = await Promise.all([page.waitForEvent('download'), downloadLink.click()]);
    const graph = JSON.parse(fs.readFileSync(await saved.path(), 'utf8'));
    assert.equal(graph.relations.length, 8188);
    assert.ok(graph.relations.every(r => r.curator_status === 'source_curated' && r.tenant_id == null));
    const crateHref = await page.getByRole('link', {name:'RO-Crate 1.1 metadata', exact:true}).getAttribute('href');
    const crateJson = await (await page.request.get(new URL(crateHref, base).href)).json();
    assert.equal(crateJson['@context'], 'https://w3id.org/ro/crate/1.1/context');
    assert.ok(crateJson['@graph'].some(n => n['@id'] === 'age-disease-proxies.tsv' && n.sha256));
    for (const [label, expectedRows] of [
      ['target-profiles.tsv', 1060],
      ['clinical-tractability.tsv', 1060],
      ['senmayo-sasp.tsv', 125],
      ['age-disease-proxies.tsv', 1155],
      ['mouse-knockouts.tsv', 891],
      ['tissue-expression.tsv', 1058],
      ['single-cell-expression.tsv', 1058],
      ['clinical-indications.tsv', 255],
      ['drug-moa.tsv', 255],
      ['clinical-drugs.tsv', 653],
      ['structural-druggability.tsv', 1057],
      ['gendr-dietary-restriction.tsv', 36],
      ['human-aging-transcriptomics.tsv', 635],
      ['epigenetic-methylation.tsv', 453],
      ['plasma-biomarkers.tsv', 438],
      ['clinical-trials.tsv', 124],
      ['causal-aging-genetics.tsv', 120],
      ['nia-itp-outcomes.tsv', 54],
      ['causal-interactions.tsv', 2545],
      ['chemical-modulators.tsv', 325],
      ['compound-hallmark-screen.tsv', 226],
      ['opposing-reaction-pairs.tsv', 116],
      ['senescence-gap-candidates.tsv', 44],
      ['switchpoint-reactions.tsv', 296],
      ['process-bridges.tsv', 1111],
      ['feedback-loops.tsv', 225],
      ['causal-paradoxes.tsv', 784],
      ['genomic-regimes.tsv', 1060],
      ['dna-epigenetic-guides.tsv', 1787],
      ['dna-tf-motifs.tsv', 10721],
      ['dna-3d-enhancer-links.tsv', 6372],
      ['dna-organ-enhancer-guides.tsv', 1457],
      ['dna-causal-cpg-clocks.tsv', 2390],
    ]) {
      const href = await page.getByRole('link', {name:label, exact:true}).getAttribute('href');
      const text = await (await page.request.get(new URL(href, base).href)).text();
      assert.equal(text.trimEnd().split('\n').length - 1, expectedRows, label);
    }
    for (const extension of ['csv', 'jsonld', 'graphml', 'cypher', 'ttl']) {
      const response = await page.request.get(new URL('data/halo.' + extension, base).href);
      assert.equal(response.status(), 200, extension);
      assert.ok((await response.body()).length > 1000, extension);
      if (extension === 'jsonld') {
        const linked = await response.json();
        const publicSite = new URL('https://bioassembly.github.io/halo/');
        const pair = linked['@graph'].find(row => row.id === 'biogrid-2475-253260');
        const record = new URL(pair['@id']);
        assert.equal(record.href, new URL('entity/?id=gene%3Amtor#record-biogrid-2475-253260', publicSite).href);
        const context = await page.request.get(new URL('data/context.jsonld', base).href);
        assert.deepEqual((await context.json())['@context'], linked['@context']);
        const vocab = await page.request.get(new URL('data/vocabulary.jsonld', base).href);
        assert.ok((await vocab.json())['@graph'].some(term => term['@id'] === linked['@context']['@vocab'] + pair.rel));
        await page.goto(new URL(record.pathname + record.search + record.hash, base).href);
        await page.locator(record.hash).getByRole('link', {name:'PMID 15467718'}).first().waitFor();
      }
    }
    await page.goto(new URL('?node=gene%3Aatf6&layer=aging', base).href);
    const [dossierDl] = await Promise.all([
      page.waitForEvent('download'),
      page.getByRole('button', {name:'Download target dossier (MD)', exact:true}).click(),
    ]);
    const dossierMd = fs.readFileSync(await dossierDl.path(), 'utf8');
    assert.match(dossierMd, /# HALO Translational Target Validation Dossier: ATF6/);
    assert.match(dossierMd, /gnomAD evolutionary constraint/);
    assert.match(dossierMd, /Human organ expression window/);
    assert.match(dossierMd, /Mammalian mouse knockout model/);
    await map.getByRole('button', {name:'Preview ATF6 and Cellular senescence'}).click();
    const senescence = map.getByRole('region', {name:'Selected relationship'});
    await senescence.getByText('6 observations from 2 papers.', {exact:true}).waitFor();
    const studies = senescence.getByRole('table', {name:'CellAge observations'});
    assert.equal(await studies.locator('tbody tr').count(), 6);
    assert.equal(await studies.getByRole('link', {name:/PMID/}).count(), 2);
    await studies.getByRole('link', {name:'PMID 28803844'}).waitFor();
    const observation = studies.locator('tbody').filter({has:page.getByRole('link', {name:'PMID 28803844'})})
      .getByRole('link', {name:'Replicative', exact:true});
    await observation.click();
    const cellageRecord = page.locator(new URL(page.url()).hash);
    await cellageRecord.getByRole('link', {name:'PMID 28803844'}).waitFor();
    await cellageRecord.and(page.locator(':focus')).waitFor();
    await require('./check-reactions.cjs')(page, base);
    await require('./check-gene-pairs.cjs')(page, base);
    await page.goto(new URL('enrich/', base).href);
    await page.getByRole('button', {name:'Try demo VCF', exact:true}).click();
    await page.getByText(/Matched 8 of 8 inputs/).waitFor();
    await page.getByRole('link', {name:'LMNA', exact:true}).waitFor();
    await page.getByRole('link', {name:'FOXO3', exact:true}).waitFor();
    await page.getByRole('button', {name:'Try demo CpGs', exact:true}).click();
    await page.getByText(/Matched 10 of 10 inputs/).waitFor();
    await page.getByText(/Ying 2024 Causal Clocks \(browser-local\):/).waitFor();
    await page.getByText(/dCas9-TET1/).first().waitFor();
    await page.getByRole('tab', {name:'Live Guide Designer', exact:true}).click();
    await page.getByRole('table', {name:'Designed CRISPR guides and BsmBI cloning oligos'}).waitFor();
    await page.getByText(/Fwd: CACC/).first().waitFor();
    await page.getByLabel('Load GRCh38 DNA example', {exact:true}).selectOption('foxo3_prime_locus');
    await page.getByRole('button', {name:'Download epegRNA + PE3 (.fasta)', exact:true}).waitFor();
    await page.getByText(/PE3 nick/).first().waitFor();
    await page.getByRole('button', {name:/Copy epegRNA/}).first().waitFor();
    await page.getByText(/JASPAR 2024:/).first().waitFor();
    await page.getByText(/Clean 12-nt seed/).first().waitFor();
    await page.getByRole('link', {name:'Check hg38', exact:true}).first().waitFor();
    await page.getByRole('tab', {name:'RNA-seq & Gene List', exact:true}).click();
    await page.getByLabel('Gene symbols, aliases, or NCBI Gene IDs').fill('TP53, CDKN1A, ATM, CHEK2, MDM2, RB1, CDK2, BRCA1, H2AFX, RPA1');
    await page.getByRole('button', {name:'Analyze', exact:true}).click();
    await page.getByText(/Matched 10 of 10 input genes/).waitFor();
    await page.locator('.bar-title').getByText('Cellular Senescence', {exact:true}).waitFor();
    await page.getByRole('tab', {name:/Network/}).click();
    await page.getByRole('heading', {name:/Internal signaling edges/}).waitFor();
    await page.getByRole('link', {name:'View on Atlas', exact:true}).waitFor();
    await page.locator('.export-menu summary').click();
    const [enrichGml] = await Promise.all([
      page.waitForEvent('download'),
      page.getByRole('button', {name:'Subnetwork (GraphML)', exact:true}).click(),
    ]);
    const enrichGmlText = fs.readFileSync(await enrichGml.path(), 'utf8');
    assert.match(enrichGmlText, /<graphml/);
    assert.match(enrichGmlText, /SIGNOR_causal/);
    await page.getByRole('button', {name:'Try demo', exact:true}).click();
    await page.locator('.demo-note').getByRole('link', {name:'doi:10.1038/s41467-022-32552-1'}).waitFor();
    await page.getByRole('tab', {name:'Pathways & aging', exact:true}).click();
    await page.getByRole('heading', {name:'Human aging organs', exact:true}).waitFor();
    await page.getByText(/SenMayo SASP panel: 125 of 125 matched/).waitFor();
    await page.getByRole('tab', {name:/Drugs & regulators/}).click();
    await page.getByRole('heading', {name:/Candidate drugs/}).waitFor();
    await page.getByRole('button', {name:/Clinical drugs/}).waitFor();
    await page.getByRole('heading', {name:/Upstream regulators/}).waitFor();
    await page.getByRole('tab', {name:'Up / Down DEG', exact:true}).click();
    await page.getByRole('button', {name:'Try demo', exact:true}).click();
    await page.locator('.deg-config-meta').getByText(/peters2015_human_blood_aging_deg\.csv/).waitFor();
    await page.locator('.deg-config-meta').getByText('54 Up', {exact:true}).waitFor();
    await page.locator('.deg-config-meta').getByText('68 Down', {exact:true}).waitFor();
    await page.locator('.demo-note').getByRole('link', {name:'doi:10.1038/ncomms9570'}).waitFor();
    await page.getByRole('heading', {name:/Drugs predicted to reverse this signature/}).waitFor();
    await page.getByRole('button', {name:/Clinical drugs/}).waitFor();
    await page.getByRole('tab', {name:/Regulators/}).click();
    await page.getByRole('heading', {name:/Upstream regulators/}).waitFor();
    await page.getByRole('tab', {name:'Pathways', exact:true}).click();
    await page.getByRole('heading', {name:'Up vs Down pathway enrichment', exact:true}).waitFor();
    await page.getByRole('heading', {name:'Human aging organ enrichment', exact:true}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Enrich page overflows');
    await page.goto(new URL('targets/', base).href);
    await page.getByText(/1,060 human aging targets/).waitFor();
    const presetSelect = page.getByLabel('Preset view', {exact:true});
    await presetSelect.selectOption('SenMayo in-vivo SASP targets with clinical drugs');
    await page.getByText(/15 human aging targets/).waitFor();
    await page.getByRole('link', {name:'IL6', exact:true}).waitFor();
    await page.getByRole('button', {name:'Details', exact:true}).first().click();
    const targetDialog = page.getByRole('dialog', {name:/Target profile for/});
    await targetDialog.waitFor();
    await targetDialog.getByRole('link', {name:'Open full risk check & blueprint', exact:true}).waitFor();
    await page.getByRole('button', {name:'Close target details', exact:true}).click();
    await presetSelect.selectOption('Approved-drug, non-essential targets with human genetics');
    await page.getByText(/21 human aging targets/).waitFor();
    await page.getByRole('link', {name:'TERT', exact:true}).waitFor();
    await presetSelect.selectOption('Human genetics + non-cancer senescence + compound');
    await page.getByText(/12 human aging targets/).waitFor();
    await page.getByRole('region', {name:'Active filters'}).getByRole('button', {name:/Remove filter LongevityMap/}).waitFor();
    await page.getByRole('link', {name:'MTOR', exact:true}).waitFor();
    await page.getByRole('button', {name:'Pin', exact:true}).first().click();
    await page.getByRole('button', {name:'Shortlist (1)', exact:true}).click();
    const slDialog = page.getByRole('dialog', {name:'Pinned target shortlist'});
    await slDialog.waitFor();
    const [slMd] = await Promise.all([
      page.waitForEvent('download'),
      slDialog.getByRole('button', {name:'Combined dossiers (MD)', exact:true}).click(),
    ]);
    assert.match(fs.readFileSync(await slMd.path(), 'utf8'), /# HALO Combined Translational Target Dossier Packet/);
    await slDialog.getByRole('button', {name:'Clear all', exact:true}).click();
    await slDialog.getByRole('button', {name:'Close shortlist', exact:true}).click();
    await page.getByRole('link', {name:'Enrich cohort (12)', exact:true}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Targets page overflows');
    await page.goto(new URL('targets/?disease=MONDO_0004975', base).href);
    await page.getByRole('region', {name:'Active filters'}).getByRole('button', {name:/Alzheimer/}).waitFor();
    await page.goto(new URL('targets/?trials=safety_stopped', base).href);
    await page.getByText(/14 human aging targets/).waitFor();
    await page.getByRole('link', {name:'IKBKB', exact:true}).waitFor();
    await page.goto(new URL('targets/?causal_genetics=causal_mr', base).href);
    await page.getByText(/11 human aging targets/).waitFor();
    await page.getByRole('link', {name:'BCL2L1', exact:true}).waitFor();
    await page.goto(new URL('targets/?transcriptomics=plasma_discordant', base).href);
    await page.getByText(/23 human aging targets/).waitFor();
    await page.getByRole('link', {name:'MIF', exact:true}).waitFor();
    await page.goto(new URL('entity/?id=gene%3Amif', base).href);
    await page.getByRole('tab', {name:/Expression & mouse model/}).click();
    await page.getByRole('heading', {name:'Human chronological aging transcriptomics (Peters 2015 + Yamamoto 2022, CC BY 4.0)'}).waitFor();
    await page.getByText(/Compartment divergence/).waitFor();
    await page.getByRole('heading', {name:'Human DNA methylation aging & mortality CpGs (Bernabeu 2023 + Horvath 2013, CC BY)'}).waitFor();
    await page.goto(new URL('targets/?methylation=mortality_ewas', base).href);
    await page.getByText(/55 human aging targets/).waitFor();
    await page.getByRole('link', {name:'FOXO3', exact:true}).waitFor();
    await page.goto(new URL('entity/?id=gene%3Amtor', base).href);
    await page.getByRole('tab', {name:/Clinical & safety/}).click();
    await page.getByRole('heading', {name:'Aging and age-disease clinical trials (ClinicalTrials.gov)'}).waitFor();
    await page.getByRole('link', {name:'NCT04139915', exact:true}).first().waitFor();
    await page.getByRole('heading', {name:'3D structural druggability (UniProtKB + AlphaFold DB v6, CC BY 4.0)'}).waitFor();
    await page.getByRole('link', {name:'P42345', exact:true}).waitFor();
    await page.getByRole('tab', {name:/Expression & mouse model/}).click();
    await page.getByRole('heading', {name:'Dietary restriction orthologs (HAGR GenDR Build 4)'}).waitFor();
    await page.getByText(/let-363/).waitFor();
    await page.goto(new URL('entity/?id=gene%3Acdkn2b', base).href);
    await page.getByRole('heading', {name:'Human causal aging genetics (CC BY 4.0)'}).waitFor();
    await page.getByText(/adaptive \/ compensatory shift/).waitFor();
    await page.goto(new URL('entity/?id=gene%3Abcl2l1', base).href);
    await page.getByRole('tab', {name:/Expression & mouse model/}).click();
    await page.getByRole('heading', {name:'Human single-cell cell-type expression (HPA 26.0, CC BY 4.0)'}).waitFor();
    await page.getByText('platelets', {exact:true}).waitFor();
    await page.goto(new URL('entity/?id=gene%3Abcl2l1#risk-check', base).href);
    await page.getByRole('heading', {name:'10-point target risk check', exact:true}).waitFor();
    const stTable = page.getByRole('table', {name:'10-point target risk check'});
    assert.equal(await stTable.locator('tbody tr').count(), 10);
    await stTable.getByText(/476\.1 nCPM/).first().waitFor();
    await page.getByRole('heading', {name:'Wet-Lab & Phase 1/2 Trial Blueprint', exact:true}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Stress test tab overflows');
    await page.goto(new URL('cascade/?gene=MTOR&action=inhibit', base).href);
    await page.getByText(/Reaches 124 downstream aging genes/).waitFor();
    await page.getByRole('img', {name:'Signed signaling diagram'}).waitFor();
    const cascadeCursor = await page.locator('.cascade-canvas').evaluate(el => getComputedStyle(el).cursor);
    assert.match(cascadeCursor, /url\(/, 'Cascade diagram canvas should use custom black grab cursor');
    const cascadeDock = page.getByRole('toolbar', {name:'Signaling diagram camera controls'});
    await cascadeDock.getByRole('button', {name:'Zoom in'}).click();
    await cascadeDock.getByText('135%', {exact:true}).waitFor();
    await cascadeDock.getByRole('button', {name:'Fullscreen', exact:true}).click();
    assert.equal(await page.locator('.cascade-figure').getAttribute('data-fullscreen'), 'true');
    await page.keyboard.press('Escape');
    assert.equal(await page.locator('.cascade-figure').getAttribute('data-fullscreen'), null);
    await cascadeDock.getByRole('button', {name:'Reset', exact:true}).click();
    await page.locator('.cascade-node').nth(2).click();
    await page.locator('.cascade-inspector').getByRole('button', {name:'Close node details'}).click();
    await page.getByText(/Detected 7 signed feedback loops/).waitFor();
    await page.getByRole('button', {name:'Rapamycin (sirolimus)', exact:true}).click();
    await page.getByText(/HAGR DrugAge \(Rapamycin\)/).waitFor();
    await page.getByRole('combobox', {name:'Drug or curated compound', exact:true}).selectOption('ANAKINRA');
    await page.getByRole('heading', {name:'ANAKINRA (ChEMBL: CHEMBL1201570)', exact:true}).waitFor();
    await page.getByText(/Reaches 39 downstream aging genes/).waitFor();
    await page.getByRole('button', {name:'Multi-target stack', exact:true}).click();
    await page.getByRole('button', {name:'Navitoclax senolytic (BCL2 + BCL2L1)', exact:true}).click();
    await page.getByRole('heading', {name:/Custom multi-target stack \(inhibit BCL2 \+ inhibit BCL2L1\)/}).waitFor();
    await page.getByRole('tab', {name:'Drug combination', exact:true}).click();
    await page.getByText(/Combined reach: 326 aging genes/).waitFor();
    await page.getByRole('img', {name:'Drug combination overlap diagram'}).waitFor();
    await page.getByRole('button', {name:'Navitoclax (BCL2/BCL2L1) + Dasatinib-like (SRC/ABL1)', exact:true}).click();
    await page.getByRole('heading', {name:/BCL2- \+ BCL2L1- \+ SRC- \+ ABL1-/}).waitFor();
    const safetyAudit = page.getByRole('region', {name:'Combination Safety & Trial-Readiness Audit'});
    await safetyAudit.waitFor();
    await safetyAudit.getByText('High risk', {exact:true}).waitFor();
    await safetyAudit.getByRole('table', {name:'Critical single-cell toxicity exposure'}).getByText('476.1 (BCL2L1)', {exact:true}).waitFor();
    await page.getByRole('button', {name:'Anakinra (IL1R1) + Rapamycin (MTOR)', exact:true}).click();
    await page.getByRole('heading', {name:'ANAKINRA + sirolimus', exact:true}).waitFor();
    await safetyAudit.waitFor();
    const [comboGml] = await Promise.all([
      page.waitForEvent('download'),
      page.getByRole('button', {name:'Download subnetwork (GraphML)', exact:true}).click(),
    ]);
    assert.match(fs.readFileSync(await comboGml.path(), 'utf8'), /<graphml/);
    await page.getByRole('tab', {name:/Compound screen/}).click();
    await page.getByRole('table', {name:'Curated SIGNOR compound screening table'}).waitFor();
    await page.getByRole('button', {name:'Best orthogonal partners for sirolimus', exact:true}).click();
    await page.getByText(/Orthogonal partner screen for sirolimus/).waitFor();
    await page.getByRole('rowheader', {name:/wortmannin/i}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Cascade page overflows');
    await page.goto(new URL('crosstalk/', base).href);
    await page.getByRole('table', {name:'14 by 14 inter-hallmark crosstalk matrix'}).waitFor();
    await page.getByRole('button', {name:'Signed feedback loops (225)'}).click();
    await page.getByText('225 signed feedback loops.').waitFor();
    await page.getByRole('button', {name:'Causal-vs-senescence paradoxes (784)'}).click();
    await page.getByText('784 causal-senescence paradoxs.').or(page.getByText('784 causal-senescence paradoxes.')).waitFor();
    await page.getByRole('button', {name:'Age-related disease proxies (12)'}).click();
    await page.getByRole('table', {name:'14 aging hallmarks by 12 age-related disease proxies matrix'}).waitFor();
    await page.getByRole('heading', {name:/Pleiotropic multi-disease aging targets \(138 genes/}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Crosstalk page overflows');
    await page.goto(new URL('organs/', base).href);
    await page.getByRole('heading', {name:/Pan-organ single-cell aging drivers \(81 genes/}).waitFor();
    await page.getByRole('button', {name:/Brain/}).click();
    await page.getByText(/SEA-AD 2024/).waitFor();
    await page.getByRole('button', {name:/Heart/}).click();
    await page.getByText(/Read et al\./).waitFor();
    await page.getByRole('button', {name:/Adipose/}).click();
    await page.getByText(/Whytock et al\./).waitFor();
    await page.getByRole('button', {name:/Skin/}).click();
    await page.getByText(/Sole-Boldo et al\./).waitFor();
    await page.getByRole('tab', {name:/Waves, Compartments & Sex/}).click();
    await page.getByRole('heading', {name:/Nonlinear human aging waves/}).waitFor();
    await page.getByRole('heading', {name:/Blood-mRNA vs\. Plasma-Protein Sign Inversions \(23 genes\)/}).waitFor();
    await page.getByRole('heading', {name:/Human plasma Age\*Sex dimorphism/}).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'Organs page overflows');
    await page.goto(new URL('targets/?chip=somatic_driver', base).href);
    await page.getByText(/16 human aging targets/).waitFor();
    await page.getByRole('link', {name:'DNMT3A', exact:true}).waitFor();
    await page.goto(new URL('targets/?plasma=multi_ancestry_clock', base).href);
    await page.getByText(/29 human aging targets/).waitFor();
    await page.getByRole('link', {name:'MAPT', exact:true}).waitFor();
    await page.goto(new URL('targets/?telomere=rare_lof', base).href);
    await page.getByText(/8 human aging targets/).waitFor();
    await page.getByRole('link', {name:'TERF1', exact:true}).waitFor();
    await page.goto(new URL('targets/?muscle_sc=musc', base).href);
    await page.getByText(/119 human aging targets/).waitFor();
    await page.goto(new URL('entity/?id=gene%3Aterf1#risk-check', base).href);
    await page.getByText(/Telomere length genetics & cancer\/CAD pleiotropy/).waitFor();
    await page.goto(new URL('targets/?sasp_secretome=core_sasp', base).href);
    await page.getByText(/44 human aging targets/).waitFor();
    await page.getByRole('link', {name:'GDF15', exact:true}).waitFor();
    await page.goto(new URL('targets/?brain_seaad=dual_depleted', base).href);
    await page.getByText(/43 human aging targets/).waitFor();
    await page.getByRole('link', {name:'GRIK2', exact:true}).waitFor();
    await page.goto(new URL('targets/?view=frontier', base).href);
    await page.getByRole('heading', {name:/Track 1: Ready-to-trial human repurposing/}).waitFor();
    await page.getByRole('heading', {name:/Track 2: Un-drugged novel-drug frontier/}).waitFor();
    await page.getByRole('link', {name:'EGLN1', exact:true}).waitFor();
    await page.getByRole('link', {name:'LGALS3', exact:true}).waitFor();
    await page.getByRole('link', {name:'PAPPA', exact:true}).waitFor();
    await page.goto(new URL('targets/?organ_sc=pan_organ_4plus', base).href);
    await page.getByText(/81 human aging targets/).waitFor();
    await page.getByRole('link', {name:'VEGFA', exact:true}).waitFor();
    await page.goto(new URL('entity/?id=gene%3Algals3#risk-check', base).href);
    await page.getByText(/Multi-organ single-cell aging/).waitFor();
    await page.goto(new URL('dna/', base).href);
    await page.getByRole('heading', {name:/Genome & Editing/}).waitFor();
    await page.getByText(/GRCh38 Gene-Locus Map/).waitFor();
    await page.getByText('ClinVar:14500', { exact: true }).waitFor();
    await page.getByText(/ABE-compatible transition/).waitFor();
    await page.getByText('GGTCCACCCACCTGGGCTCC').waitFor();
    await page.getByText(/0 bystanders \(clean window\)/).waitFor();
    await page.getByText(/ENCODE cCREs:/).waitFor();
    await page.getByText(/Epigenetic guides:/).waitFor();
    await page.getByText(/JASPAR TF motifs:/).waitFor();
    await page.getByText(/3D enhancers:/).waitFor();
    await page.getByRole('button', { name: /^3D loops \(\d+\)$/ }).click();
    await page.getByText(/ENCODE4 rE2G 3D loop:/).waitFor();
    await page.getByText(/3D bystander gene audit:/).waitFor();
    await page.getByRole('button', { name: 'Expand', exact: true }).click();
    await page.getByRole('dialog', { name: /LMNA fullscreen GRCh38 gene-locus map/ }).waitFor();
    await page.getByRole('button', { name: 'Close', exact: true }).click();
    await page.getByRole('searchbox', {name:'Search genome genes'}).fill('LMNA');
    await page.getByRole('cell', {name:/Hutchinson-Gilford/}).first().waitFor();
    await page.getByRole('tab', {name:'Rejuvenation Blueprint', exact:true}).click();
    await page.getByRole('heading', {name:/Constraint-Plasticity Map \(1,060 Aging Genes\)/}).waitFor();
    await page.getByText('Panel Safety Audit', {exact:true}).waitFor();
    await page.getByText(/Delivery & capsid architect:/).waitFor();
    await page.getByText(/Shared aging TF regulators \(JASPAR 2024\):/).waitFor();
    await page.getByText(/3D organ-specific enhancers \(ENCODE4 rE2G\):/).waitFor();
    await page.getByText(/Wet-lab CRISPRi enhancer validation \(ENCODE4\):/).waitFor();
    await page.getByRole('button', {name:'Auto-solve optimal panel', exact:true}).waitFor();
    await page.getByRole('button', {name:'Copy share link', exact:true}).waitFor();
    await page.getByRole('button', {name:'Download IDT Oligos (.tsv)', exact:true}).waitFor();
    await page.getByRole('button', {name:/tRNA-sgRNA Array \(\d+ bp \.fasta\)/}).waitFor();
    await page.getByLabel('Load preset panel', {exact:true}).selectOption('heart_selective_3d');
    await page.getByRole('heading', {name:/Sequence-Verified Heart-Selective 3D Enhancer Guides/}).waitFor();
    await page.getByRole('button', {name:'Auto-solve optimal panel', exact:true}).click();
    await page.getByText('Clear safety profile', {exact:true}).waitFor();
    await page.getByRole('tab', {name:'Somatic & Evolution', exact:true}).click();
    await page.getByRole('link', {name:'ARID1A', exact:true}).waitFor();
    await page.getByRole('link', {name:'PPM1D', exact:true}).waitFor();
    await page.getByText('5/6').first().waitFor();
    await page.getByRole('button', {name:/Nuclear mtDNA control \(65\)/}).click();
    await page.getByRole('link', {name:'SAMHD1', exact:true}).waitFor();
    await page.getByRole('button', {name:/Human cell reset \(27\)/}).click();
    await page.getByText(/27 genes reproduced across both transient human reprogramming cohorts/).waitFor();
    await page.getByRole('button', {name:/Mammal scaling & evolution/}).click();
    await page.getByText(/Naked mole-rat/).waitFor();
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), 'DNA page overflows');
    await page.goto(new URL('targets/?dna_layer=consensus_reprog', base).href);
    await page.getByText(/27 human aging targets/).waitFor();
    await page.goto(new URL('entity/?id=gene%3Almna#risk-check', base).href);
    await page.getByText(/DNA & gene therapy profile/).waitFor();
    await page.getByRole('button', {name:/Quick jump/}).click();
    const qjDialog = page.getByRole('dialog', {name:'Quick jump across HALO'});
    await qjDialog.waitFor();
    await qjDialog.getByRole('searchbox').fill('rapamycin');
    await qjDialog.getByRole('link', {name:/sirolimus/i}).waitFor();
    await qjDialog.getByRole('searchbox').fill('alzheimer');
    await qjDialog.getByRole('link', {name:/Alzheimer/i}).waitFor();
    await qjDialog.getByRole('button', {name:'Close quick jump'}).click();
    await page.getByRole('button', {name:'? Guide', exact:true}).click();
    const guideDialog = page.getByRole('dialog', {name:'HALO research guide and glossary'});
    await guideDialog.waitFor();
    await guideDialog.getByRole('tab', {name:/Metrics glossary/}).click();
    await guideDialog.getByRole('searchbox').fill('LOEUF');
    await guideDialog.getByText(/Loss-of-function intolerance upper bound/).waitFor();
    await guideDialog.getByRole('button', {name:'Close research guide'}).click();
    await page.getByRole('link', {name:'Shiddharta Arya Anggoro Cen', exact:true}).waitFor();
    await page.getByRole('button', {name:/Be Supporter!/}).click();
    const supportDialog = page.getByRole('dialog', {name:'Support HALO'});
    await supportDialog.waitFor();
    await supportDialog.getByRole('button', {name:/DANA/}).click();
    await page.locator('canvas[aria-label="DANA QR Code"][data-qr-ready="true"]').waitFor();
    await page.getByRole('button', {name:'Close support dialog', exact:true}).click();
    await inspectLayouts(page, base);
    assert.ok(requests.every(url => url.startsWith(base.href)), 'Pages made a request outside its project path');
    assert.deepEqual(errors, []);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    console.log(`Passed Pages checks in Chromium ${browser.version()} at ${base.href}`);
  } finally {
    await browser?.close();
    server?.close();
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
