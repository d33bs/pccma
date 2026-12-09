import test from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { existsSync, readFileSync } from 'node:fs';
const require = createRequire(import.meta.url);
const appPath = new URL('../web/app.js', import.meta.url);
const app = existsSync(appPath) ? require(appPath.pathname) : {};
const points = [
  { id: 'a', group: 'Brain', line: 'DAOY', cluster: 0, well: 'C03', x: 0, y: 0 },
  { id: 'b', group: 'Brain', line: 'ONS', cluster: 1, well: 'C04', x: 10, y: 20 },
  { id: 'c', group: 'Lung', line: 'A549', cluster: 0, well: 'D03', x: 1000, y: -500 },
];
test('bounds stay within each independently embedded group and handle empty or constant axes', () => {
  assert.equal(typeof app.groupBounds, 'function');
  assert.deepEqual(app.groupBounds(points, 'Brain'), { minX: 0, maxX: 10, minY: 0, maxY: 20 });
  assert.deepEqual(app.groupBounds(points, 'Lung'), { minX: 999.5, maxX: 1000.5, minY: -500.5, maxY: -499.5 });
  assert.equal(app.groupBounds(points, 'missing'), null);
});
test('projection preserves geometry and inverts zoomed panned coordinates', () => {
  assert.equal(typeof app.createProjection, 'function');
  const bounds = app.groupBounds(points, 'Brain');
  const project = app.createProjection(bounds, 800, 600, { zoom: 2.5, panX: 37, panY: -19 });
  for (const point of points.slice(0, 2)) {
    const screen = project.forward(point);
    const original = project.inverse(screen);
    assert.ok(Math.abs(original.x - point.x) < 1e-10);
    assert.ok(Math.abs(original.y - point.y) < 1e-10);
  }
  const center = app.createProjection(bounds, 800, 600).forward({ x: 5, y: 10 });
  assert.deepEqual(center, { x: 400, y: 300 });
});
test('nearest point uses screen-space radius and returns no hit outside it', () => {
  assert.equal(typeof app.nearestPoint, 'function');
  const projection = app.createProjection(app.groupBounds(points, 'Brain'), 800, 600);
  const target = projection.forward(points[1]);
  assert.equal(app.nearestPoint(points.slice(0, 2), { x: target.x + 3, y: target.y }, projection, 9), points[1]);
  assert.equal(app.nearestPoint(points.slice(0, 2), { x: 0, y: 0 }, projection, 9), null);
  assert.equal(app.nearestPoint([], target, projection, 9), null);
});
test('selection, toggles and keyboard traversal never retain a hidden or other-group cell', () => {
  assert.equal(typeof app.createState, 'function');
  assert.equal(typeof app.reduceState, 'function');
  let state = app.createState(points);
  assert.equal(state.group, 'Brain');
  state = app.reduceState(state, { type: 'pin', id: 'a' }, points);
  assert.equal(state.selectedId, 'a');
  state = app.reduceState(state, { type: 'toggle', value: 'DAOY' }, points);
  assert.equal(state.selectedId, null);
  assert.ok(state.hidden.has('DAOY'));
  state = app.reduceState(state, { type: 'step', direction: 1 }, points);
  assert.equal(state.selectedId, 'b');
  state = app.reduceState(state, { type: 'color', value: 'well' }, points);
  assert.equal(state.hidden.size, 0);
  assert.equal(state.selectedId, 'b');
  state = app.reduceState(state, { type: 'step', direction: 1 }, points);
  assert.equal(state.selectedId, 'a');
  state = app.reduceState(state, { type: 'step', direction: -1 }, points);
  assert.equal(state.selectedId, 'b');
  state = app.reduceState(state, { type: 'group', value: 'Lung' }, points);
  assert.equal(state.selectedId, null);
  state = app.reduceState(state, { type: 'pin', id: 'a' }, points);
  assert.equal(state.selectedId, null);
  state = app.reduceState(state, { type: 'pin', id: 'c' }, points);
  state = app.reduceState(state, { type: 'unpin' }, points);
  assert.equal(state.selectedId, null);
  state = app.reduceState(state, { type: 'toggle', value: 'D03' }, points);
  state = app.reduceState(state, { type: 'step', direction: 1 }, points);
  assert.equal(state.selectedId, null);
  assert.equal(app.createState([]).group, '');
});
test('image slots clear stale pixels immediately and ignore late completions', () => {
  assert.equal(typeof app.createImageSlot, 'function');
  const requested = [];
  const document = { createElement: tag => {
    const element = { tagName: tag, textContent: '', alt: '' };
    Object.defineProperty(element, 'src', { set(value) { requested.push(element); element.url = value; } });
    return element;
  }};
  const container = { children: [], replaceChildren(...children) { this.children = children; } };
  const update = app.createImageSlot(document, container);
  update('assets/crops/a.jpg', 'DNA for a');
  const first = requested[0];
  assert.match(container.children[0].textContent, /Loading/);
  first.onload();
  assert.equal(container.children[0], first);
  update('assets/crops/b.jpg', 'DNA for b');
  assert.notEqual(container.children[0], first);
  first.onload();
  assert.notEqual(container.children[0], first);
  requested[1].onerror();
  assert.match(container.children[0].textContent, /Image could not be loaded/);
  update(null, 'DNA for c');
  assert.equal(requested.length, 2);
  assert.match(container.children[0].textContent, /unavailable/i);
  update('https://example.invalid/bad.jpg', 'external');
  update('assets/crops/../../bad.jpg', 'traversal');
  assert.equal(requested.length, 2);
});
test('channel mix slot mixes grayscale layers, rejects incomplete selections and ignores stale loads', async () => {
  assert.equal(typeof app.createChannelMixSlot, 'function');
  const requested = [];
  function makeElement(tag) {
    const element = { tagName: tag, textContent: '', attrs: {} };
    element.setAttribute = (key, value) => { element.attrs[key] = String(value); };
    element.getAttribute = key => element.attrs[key];
    if (tag === 'img') Object.defineProperty(element, 'src', { set(value) { requested.push(element); element.url = value; } });
    if (tag === 'canvas') element.getContext = () => new Proxy({}, { get: (t, k) => t[k] || (() => {}), set: (t, k, v) => { t[k] = v; return true; } });
    return element;
  }
  const document = { createElement: makeElement };
  const container = { children: [], replaceChildren(...children) { this.children = children; } };
  const update = app.createChannelMixSlot(document, container);
  // No channels selected: a clear placeholder, no network request at all.
  update({ type: 'none' }, 'nothing');
  assert.match(container.children[0].textContent, /select at least one channel/i);
  assert.equal(requested.length, 0);
  // A subset: live-mixed on a canvas once every selected channel has loaded.
  update({ type: 'mix', layers: [
    { path: 'assets/crops/a.DNA.jpg', color: '#4d7cff' },
    { path: 'assets/crops/a.ER.jpg', color: '#3ad6b0' },
  ] }, 'DNA + ER mix');
  assert.equal(requested.length, 2);
  assert.match(container.children[0].textContent, /Loading/);
  requested[0].onload();
  requested[1].onload();
  await Promise.resolve(); await Promise.resolve();
  assert.equal(container.children[0].tagName, 'canvas');
  assert.equal(container.children[0].getAttribute('role'), 'img');
  assert.equal(container.children[0].getAttribute('aria-label'), 'DNA + ER mix');
  // A failed selected channel is explicit, never silently omitted from the mix.
  update({ type: 'mix', layers: [
    { path: 'assets/crops/a.DNA.jpg', color: '#4d7cff' },
    { path: 'assets/crops/a.ER.jpg', color: '#3ad6b0' },
  ] }, 'partial mix');
  requested[2].onload();
  requested[3].onerror();
  await Promise.resolve(); await Promise.resolve();
  assert.match(container.children[0].textContent, /every selected channel/);
  // Every selected channel fails: a clear error, not a blank canvas.
  update({ type: 'mix', layers: [{ path: 'assets/crops/a.DNA.jpg', color: '#4d7cff' }] }, 'all missing');
  requested[4].onerror();
  await Promise.resolve(); await Promise.resolve();
  assert.match(container.children[0].textContent, /could not be loaded/i);
  // Unsafe paths never reach the network, even inside a mix.
  update({ type: 'mix', layers: [{ path: 'https://example.invalid/x.jpg', color: '#fff' }] }, 'unsafe');
  assert.equal(requested.length, 5);
  assert.match(container.children[0].textContent, /unavailable/i);
  update({ type: 'mix', layers: [{ path: 'assets/crops/old.DNA.jpg', color: '#4d7cff' }] }, 'old cell');
  update({ type: 'none' }, 'new selection');
  requested[5].onload();
  await Promise.resolve(); await Promise.resolve();
  assert.match(container.children[0].textContent, /Select at least one/);
});
test('a provided nucleus outline is stroked onto the mix canvas in its own pixel space', async () => {
  const requested = [];
  function makeElement(tag) {
    const element = { tagName: tag, textContent: '', attrs: {} };
    element.setAttribute = (key, value) => { element.attrs[key] = String(value); };
    element.getAttribute = key => element.attrs[key];
    if (tag === 'img') Object.defineProperty(element, 'src', { set(value) { requested.push(element); element.url = value; } });
    if (tag === 'canvas') {
      const calls = [];
      element.getContext = () => new Proxy({}, {
        get: (target, key) => {
          if (key === '__calls') return calls;
          if (key in target) return target[key];
          return (...args) => calls.push([key, ...args]);
        },
        set: (target, key, value) => { target[key] = value; calls.push(['set:' + key, value]); return true; },
      });
    }
    return element;
  }
  const document = { createElement: makeElement };
  const container = { children: [], replaceChildren(...children) { this.children = children; } };
  const update = app.createChannelMixSlot(document, container);
  update({ type: 'mix', layers: [{ path: 'assets/crops/a.DNA.jpg', color: '#4d7cff' }],
    outline: { x: [10, 20, 20, 10, 10], y: [10, 10, 20, 20, 10] } }, 'DNA + outline');
  requested[0].onload();
  await Promise.resolve(); await Promise.resolve();
  const canvas = container.children[0];
  assert.equal(canvas.tagName, 'canvas');
  const calls = canvas.getContext().__calls;
  assert.deepEqual(calls.find(call => call[0] === 'moveTo'), ['moveTo', 10, 10]);
  assert.ok(calls.some(call => call[0] === 'lineTo' && call[1] === 20 && call[2] === 20));
  assert.ok(calls.some(call => call[0] === 'stroke'));
  assert.ok(calls.some(call => call[0] === 'set:strokeStyle' && call[1] === '#38e6ff'));
  // No outline on the descriptor: never stroked at all.
  update({ type: 'mix', layers: [{ path: 'assets/crops/b.DNA.jpg', color: '#4d7cff' }] }, 'DNA only');
  requested[1].onload();
  await Promise.resolve(); await Promise.resolve();
  const laterCalls = container.children[0].getContext().__calls;
  assert.ok(!laterCalls.some(call => call[0] === 'stroke'));
});
test('static template inlines exactly one of each build placeholder without external dependencies', () => {
  const templatePath = new URL('../web/template.html', import.meta.url);
  assert.ok(existsSync(templatePath), 'template.html must exist');
  const template = readFileSync(templatePath, 'utf8');
  for (const token of ['__REPORT_CSS__', '__REPORT_DATA__', '__REPORT_JS__']) {
    assert.equal(template.split(token).length - 1, 1, token);
  }
  assert.match(template, /<script type="application\/json" id="report-data">__REPORT_DATA__<\/script>/);
  assert.match(template, /href="https:\/\/github.com\/WayScience\/pccma"/);
  assert.doesNotMatch(template, /<script[^>]+(?:src=|type="module")/);
  assert.doesNotMatch(template, /<link[^>]+stylesheet/);
  assert.ok(existsSync(new URL('../web/style.css', import.meta.url)));
});
// Minimal DOM double: no HTML parsing or browser packages in the unit suite.
function fixture(report) {
  const imageRequests = [];
  class Element {
    constructor(tag = 'div') { this.tagName = tag.toUpperCase(); this.children = []; this.textContent = ''; this.hidden = false; this.style = {}; this.dataset = {}; this.attrs = {}; this.handlers = {}; this.value = ''; }
    set innerHTML(_) { throw new Error('Unsafe innerHTML assignment'); }
    set src(value) { this.url = value; imageRequests.push(this); }
    setAttribute(name, value) { this.attrs[name] = String(value); }
    getAttribute(name) { return this.attrs[name]; }
    append(...children) { this.children.push(...children); }
    replaceChildren(...children) { this.children = children; }
    addEventListener(type, handler) { (this.handlers[type] ||= []).push(handler); }
    emit(type, event = {}) { for (const handler of this.handlers[type] || []) handler({ target: this, preventDefault() {}, ...event }); }
    getBoundingClientRect() { return { width: 800, height: 600, left: 0, top: 0 }; }
    getContext(type, options) { this.contextType = type; this.contextOptions = options; return new Proxy({}, { get: (target, key) => target[key] || (() => {}), set: (target, key, value) => { target[key] = value; return true; } }); }
    setPointerCapture() {}
    releasePointerCapture() {}
    focus() {}
  }
  const html = readFileSync(new URL('../web/template.html', import.meta.url), 'utf8');
  const elements = new Map([...html.matchAll(/id="([^"]+)"/g)].map(([, id]) => [id, new Element(id === 'plot' ? 'canvas' : 'div')]));
  elements.get('report-data').textContent = typeof report === 'string' ? report : JSON.stringify(report);
  for (const channel of ['DNA', 'ER', 'RNA', 'AGP', 'Mito']) elements.get('channel-toggle-' + channel).checked = true;
  elements.get('segmentation-toggle').checked = true;
  elements.get('image-warning').hidden = true;
  elements.get('error-banner').hidden = true;
  const document = {
    getElementById: id => elements.get(id), createElement: tag => new Element(tag),
    createElementNS: (namespace, tag) => { const node = new Element(tag); node.namespaceURI = namespace; return node; },
  };
  const window = { devicePixelRatio: 2, addEventListener() {} };
  return { elements, document, window, imageRequests };
}
// Sets the final checked state of every channel checkbox, firing one 'change'
// event — mirrors a user settling on a selection after a few clicks.
function setChannels(f, names) {
  let last = null;
  for (const channel of ['DNA', 'ER', 'RNA', 'AGP', 'Mito']) {
    const box = f.elements.get('channel-toggle-' + channel);
    box.checked = names.includes(channel);
    last = box;
  }
  last.emit('change');
}
const reportFixture = {
  schema_version: 1, plate: 'BR00150695', run_id: 'test-run',
  summary: { warehouse_cells: 3, umap_cells: 3, excluded_umap_rows: 0, cell_lines: 3, cancer_groups: 2, crop_size: 224, timepoints: [24] },
  sources: { umap: { name: 'umap.parquet', sha256: '123' }, crop_index: { name: 'crops_index.parquet', sha256: '456' }, qc: 'Inherited QC.' },
  images: { status: 'unavailable', message: 'Warehouse unavailable.', channels: ['composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito'] },
  points: points.map(point => ({ ...point, tissue: 'test tissue', site: 1, cell: 2, nucleus: 3, time: 24, cx: 1.25, cy: 2.5, images: {} })),
};
test('mounted dashboard initializes the first group, genuine pointer hover/pin and unavailable-image state', () => {
  assert.equal(typeof app.mountDashboard, 'function');
  const f = fixture(reportFixture);
  const api = app.mountDashboard(f.document, f.window);
  assert.deepEqual(api.visiblePoints.map(point => point.id), ['a', 'b']);
  assert.equal(f.elements.get('image-warning').hidden, false);
  assert.match(f.elements.get('image-warning').textContent, /unavailable/i);
  assert.match(f.elements.get('plot-count').textContent, /2/);
  const target = api.projection.forward(points[0]);
  const canvas = f.elements.get('plot');
  canvas.emit('pointermove', { clientX: target.x, clientY: target.y, pointerType: 'mouse' });
  assert.equal(api.hoveredPoint.id, 'a');
  assert.equal(f.elements.get('cell-id').textContent, 'a');
  canvas.emit('pointerdown', { clientX: target.x, clientY: target.y, pointerId: 1, button: 0 });
  canvas.emit('pointerup', { clientX: target.x, clientY: target.y, pointerId: 1 });
  assert.equal(api.selectedPoint.id, 'a');
  f.elements.get('legend').children[0].emit('click');
  assert.equal(api.selectedPoint, null);
  assert.deepEqual(api.visiblePoints.map(point => point.id), ['b']);
  assert.equal(f.elements.get('legend').children[0].getAttribute('aria-pressed'), 'false');
  f.elements.get('legend').children[1].emit('click');
  assert.equal(api.visiblePoints.length, 0);
  assert.equal(f.elements.get('empty-state').hidden, false);
  f.elements.get('group-select').value = 'Lung';
  f.elements.get('group-select').emit('change');
  assert.deepEqual(api.visiblePoints.map(point => point.id), ['c']);
  f.elements.get('next-cell').emit('click');
  assert.equal(api.selectedPoint.id, 'c');
  assert.equal(f.imageRequests.length, 0, 'unavailable reports must never request images');
  f.elements.get('unpin-cell').emit('click');
  assert.equal(api.selectedPoint, null);
});
test('plate header and provenance mention the plate timepoint', () => {
  const f = fixture(reportFixture);
  app.mountDashboard(f.document, f.window);
  assert.match(f.elements.get('plate-label').textContent, /Timepoint 24 h/);
  const provenance = f.elements.get('provenance-metadata');
  const labels = provenance.children.filter((_, i) => i % 2 === 0).map(node => node.textContent);
  const values = provenance.children.filter((_, i) => i % 2 === 1).map(node => node.textContent);
  assert.equal(values[labels.indexOf('Timepoint(s)')], '24 h');
  const multi = fixture({ ...reportFixture, summary: { ...reportFixture.summary, timepoints: [24, 48] } });
  app.mountDashboard(multi.document, multi.window);
  assert.match(multi.elements.get('plate-label').textContent, /Timepoints 24, 48 h/);
});
test('the channel checkboxes drive both hover and pinned mixes', () => {
  const bundled = structuredClone(reportFixture);
  bundled.images.status = 'bundled';
  bundled.points[0].images = Object.fromEntries(['composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito'].map(channel => [channel, 'assets/crops/a.' + channel + '.jpg']));
  const f = fixture(bundled);
  const api = app.mountDashboard(f.document, f.window);
  const target = api.projection.forward(points[0]);
  const canvas = f.elements.get('plot');
  canvas.emit('pointermove', { clientX: target.x, clientY: target.y, pointerType: 'mouse' });
  assert.equal(api.hoveredPoint.id, 'a');
  assert.equal(f.elements.get('hover-preview').hidden, false);
  assert.equal(f.imageRequests.at(-1).url, 'assets/crops/a.Mito.jpg');
  setChannels(f, ['DNA']);
  assert.equal(f.imageRequests.at(-1).url, 'assets/crops/a.DNA.jpg');
  assert.match(f.elements.get('hover-preview-title').textContent, /DNA/);
  assert.equal(f.elements.get('crop-area').children.length, 2, 'the pinned/hover crop grid follows the same channel choice');
});
test('the segmentation toggle adds and removes the nucleus outline from the pinned mix', async () => {
  const bundled = structuredClone(reportFixture);
  bundled.images.status = 'bundled';
  bundled.points[0].images = Object.fromEntries(['composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito'].map(channel => [channel, 'assets/crops/a.' + channel + '.jpg']));
  bundled.points[0].nucleus_outline = { x: [10, 20, 20, 10, 10], y: [10, 10, 20, 20, 10] };
  const f = fixture(bundled);
  // Record every canvas context created for crop mixes, in creation order.
  const canvasCalls = [];
  const originalCreate = f.document.createElement;
  f.document.createElement = tag => {
    const node = originalCreate(tag);
    if (tag === 'canvas') {
      const calls = [];
      canvasCalls.push(calls);
      node.getContext = () => new Proxy({}, {
        get: (target, key) => key in target ? target[key] : (...args) => { calls.push([key, ...args]); },
        set: (target, key, value) => { target[key] = value; calls.push(['set:' + key, value]); return true; },
      });
    }
    return node;
  };
  const api = app.mountDashboard(f.document, f.window);
  const toggle = f.elements.get('segmentation-toggle');
  assert.ok(toggle.checked, 'the outline is visible by default, matching the previous behavior');
  // Only the finished mix canvas strokes the outline color; per-channel layer
  // canvases never do, so outline strokes are an unambiguous render marker.
  const outlineStrokes = () => canvasCalls.reduce((sum, calls) =>
    sum + calls.filter(call => call[0] === 'set:strokeStyle' && call[1] === '#38e6ff').length, 0);
  const settle = () => { for (const image of f.imageRequests) image.onload(); };
  const flush = async () => { for (let i = 0; i < 10; i++) await Promise.resolve(); };
  api.selectPoint('a');
  settle();
  await flush();
  const enabledStrokes = outlineStrokes();
  assert.ok(enabledStrokes >= 1, 'enabled: the pinned mix strokes the nucleus outline');
  toggle.checked = false;
  toggle.emit('change');
  await flush();
  assert.ok(outlineStrokes() === enabledStrokes, 'disabled: the re-rendered mix never strokes the outline');
  toggle.checked = true;
  toggle.emit('change');
  await flush();
  assert.ok(outlineStrokes() > enabledStrokes, 're-enabled: the outline is stroked again');
  // A report without any outline data disables the toggle instead of faking imagery.
  const without = fixture(reportFixture);
  app.mountDashboard(without.document, without.window);
  assert.equal(without.elements.get('segmentation-toggle').disabled, true, 'no outlined cells: the toggle is disabled');
});
test('hovering a different cell still floats a comparison preview while one is pinned', () => {
  const bundled = structuredClone(reportFixture);
  bundled.images.status = 'bundled';
  for (const [id, point] of [['a', bundled.points[0]], ['b', bundled.points[1]]]) {
    point.images = Object.fromEntries(['composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito'].map(channel => [channel, `assets/crops/${id}.${channel}.jpg`]));
  }
  const f = fixture(bundled);
  const api = app.mountDashboard(f.document, f.window);
  const canvas = f.elements.get('plot');
  const atA = api.projection.forward(points[0]);
  canvas.emit('pointerdown', { clientX: atA.x, clientY: atA.y, pointerId: 1, button: 0 });
  canvas.emit('pointerup', { clientX: atA.x, clientY: atA.y, pointerId: 1 });
  assert.equal(api.selectedPoint.id, 'a');
  // Hovering the pinned cell itself adds nothing new; the floating preview stays hidden.
  canvas.emit('pointermove', { clientX: atA.x, clientY: atA.y, pointerType: 'mouse' });
  assert.equal(f.elements.get('hover-preview').hidden, true);
  // Hovering a different cell while pinned still floats its crop for comparison.
  const atB = api.projection.forward(points[1]);
  canvas.emit('pointermove', { clientX: atB.x, clientY: atB.y, pointerType: 'mouse' });
  assert.equal(f.elements.get('hover-preview').hidden, false);
  assert.equal(f.imageRequests.at(-1).url, 'assets/crops/b.Mito.jpg');
  // The pinned inspector below still shows the pinned cell, not the hovered one.
  assert.equal(f.elements.get('cell-id').textContent, 'a');
});
test('any subset including all five mixes live; empty selection has a clear placeholder', () => {
  const bundled = structuredClone(reportFixture);
  bundled.images.status = 'bundled';
  bundled.points[0].images = Object.fromEntries(['composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito'].map(channel => [channel, 'assets/crops/a.' + channel + '.jpg']));
  const f = fixture(bundled);
  const api = app.mountDashboard(f.document, f.window);
  api.hoverPoint('a');
  assert.equal(f.elements.get('crop-area').children[0].children[0].textContent, 'Live mix · DNA + ER + RNA + AGP + Mito');
  assert.equal(f.elements.get('crop-area').children.length, 6, 'main mix figure + all 5 channel thumbnails');
  setChannels(f, ['DNA', 'Mito']);
  assert.equal(f.elements.get('crop-area').children[0].children[0].textContent, 'Live mix · DNA + Mito');
  assert.equal(f.elements.get('crop-area').children.length, 3, 'main mix figure + only the 2 picked channel thumbnails');
  assert.deepEqual(f.elements.get('crop-area').children.slice(1).map(fig => fig.children[0].textContent), ['DNA', 'Mito']);
  setChannels(f, []);
  assert.equal(f.elements.get('crop-area').children[0].children[0].textContent, 'No channels selected');
  assert.equal(f.elements.get('crop-area').children.length, 1, 'only the main placeholder figure, no channel thumbnails');
});
test('mounted dashboard has readable malformed and empty payload states', () => {
  assert.equal(typeof app.mountDashboard, 'function');
  const bad = fixture('{broken');
  app.mountDashboard(bad.document, bad.window);
  assert.equal(bad.elements.get('error-banner').hidden, false);
  assert.match(bad.elements.get('error-banner').textContent, /could not|invalid/i);
  const empty = fixture({ ...reportFixture, points: [] });
  const api = app.mountDashboard(empty.document, empty.window);
  assert.equal(api.visiblePoints.length, 0);
  assert.equal(empty.elements.get('empty-state').hidden, false);
  assert.match(empty.elements.get('empty-state').textContent, /No cells/i);
});
test('bundled report requests only real per-cell paths, renders composite plus all or selected channels, and treats payload text literally', () => {
  const malicious = '<img src=x onerror=alert(1)>';
  const bundled = structuredClone(reportFixture);
  bundled.images.status = 'bundled';
  bundled.points[0].line = malicious;
  bundled.points[0].images = Object.fromEntries(['composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito'].map(channel => [channel, 'assets/crops/a.' + channel + '.jpg']));
  const f = fixture(bundled);
  const api = app.mountDashboard(f.document, f.window);
  assert.equal(f.imageRequests.length, 0, 'do not preload unselected cells');
  api.hoverPoint('a');
  assert.equal(f.elements.get('inspector-title').textContent, malicious);
  assert.equal(f.elements.get('crop-area').children.length, 6);
  assert.equal(f.imageRequests.length, 10);
  assert.ok(f.imageRequests.every(image => image.url.startsWith('assets/crops/a.') && !image.url.endsWith('composite.jpg')));
  setChannels(f, ['DNA']);
  assert.equal(f.elements.get('crop-area').children.length, 2);
  assert.equal(f.imageRequests.length, 11, 'decoded mix layers are shared across selections');
  assert.equal(f.imageRequests[10].url, 'assets/crops/a.DNA.jpg');
  api.hoverPoint('b');
  assert.equal(f.imageRequests.length, 11, 'missing channel paths must not create requests');
  assert.match(f.elements.get('crop-area').children[0].children[1].children[0].textContent, /unavailable/i);
});
test('wheel zoom anchors the cursor, drag pans without pinning, reset restores geometry, and keyboard selects', () => {
  const f = fixture(reportFixture);
  const api = app.mountDashboard(f.document, f.window);
  const canvas = f.elements.get('plot');
  const original = api.projection.forward(points[0]);
  canvas.emit('wheel', { clientX: original.x, clientY: original.y, deltaY: -100 });
  const anchored = api.projection.forward(points[0]);
  assert.ok(Math.abs(anchored.x - original.x) < 1e-9 && Math.abs(anchored.y - original.y) < 1e-9);
  assert.notEqual(f.elements.get('zoom-label').textContent, '100%');
  canvas.emit('pointerdown', { clientX: 200, clientY: 200, pointerId: 1, button: 0 });
  canvas.emit('pointermove', { clientX: 230, clientY: 250, pointerId: 1 });
  canvas.emit('pointerup', { clientX: 230, clientY: 250, pointerId: 1 });
  const panned = api.projection.forward(points[0]);
  assert.ok(Math.abs(panned.x - anchored.x - 30) < 1e-9);
  assert.ok(Math.abs(panned.y - anchored.y - 50) < 1e-9);
  assert.equal(api.selectedPoint, null);
  f.elements.get('reset-view').emit('click');
  assert.deepEqual(api.projection.forward(points[0]), original);
  canvas.emit('keydown', { key: 'ArrowRight' });
  assert.equal(api.selectedPoint.id, 'a');
  canvas.emit('keydown', { key: 'ArrowRight' });
  assert.equal(api.selectedPoint.id, 'b');
  canvas.emit('keydown', { key: 'Escape' });
  assert.equal(api.selectedPoint, null);
});
test('pointerdown does not scroll the canvas away from the pointer before pinning', () => {
  const f = fixture(reportFixture);
  const api = app.mountDashboard(f.document, f.window);
  const canvas = f.elements.get('plot');
  let focusedWith;
  canvas.focus = options => { focusedWith = options; };
  const target = api.projection.forward(points[0]);
  canvas.emit('pointerdown', { clientX: target.x, clientY: target.y, pointerId: 1, button: 0 });
  assert.deepEqual(focusedWith, { preventScroll: true });
  canvas.emit('pointerup', { clientX: target.x, clientY: target.y, pointerId: 1 });
  assert.equal(api.selectedPoint.id, 'a');
});
test('projection uses the canvas content box, not its bordered wrapper, for exact browser hit positions', () => {
  const f = fixture(reportFixture);
  f.elements.get('plot-wrap').getBoundingClientRect = () => ({ width: 804, height: 604, left: 0, top: 0 });
  const api = app.mountDashboard(f.document, f.window);
  const expected = app.createProjection(app.groupBounds(points, 'Brain'), 800, 600);
  assert.deepEqual(api.projection.forward(points[1]), expected.forward(points[1]));
});
test('CPU-backed canvas avoids the observed Chromium blank-compositor regression after resize', () => {
  const f = fixture(reportFixture);
  app.mountDashboard(f.document, f.window);
  assert.equal(f.elements.get('plot').contextType, '2d');
  assert.deepEqual(f.elements.get('plot').contextOptions, { willReadFrequently: true });
});
test('filtering selects exactly one group and excludes hidden category values', () => {
  assert.equal(typeof app.filterPoints, 'function');
  assert.deepEqual(app.filterPoints(points, 'Brain', 'line', new Set()), points.slice(0, 2));
  assert.deepEqual(app.filterPoints(points, 'Brain', 'line', new Set(['DAOY'])), [points[1]]);
  assert.deepEqual(app.filterPoints(points, 'Brain', 'cluster', new Set(['0'])), [points[1]]);
  assert.deepEqual(app.filterPoints(points, 'missing', 'line', new Set()), []);
});
