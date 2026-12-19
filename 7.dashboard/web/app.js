/* PCCMA static dashboard. No network or library dependencies. */
(function () {
  'use strict';
  const CHANNELS = ['DNA', 'ER', 'RNA', 'AGP', 'Mito'];
  // Fixed pseudo-colors for exploration, not quantitative intensity measurements.
  const CHANNEL_TINT = { DNA: '#4d7cff', ER: '#3ad6b0', RNA: '#ffd166', AGP: '#ff5fa2', Mito: '#ff6b4d' };
  function category(point, colorBy) {
    return String(point[colorBy] ?? 'Unknown');
  }
  function filterPoints(points, group, colorBy, hidden = new Set()) {
    return points.filter(point => point.group === group && !hidden.has(category(point, colorBy)));
  }
  function groupBounds(points, group) {
    const selected = points.filter(point => point.group === group && Number.isFinite(point.x) && Number.isFinite(point.y));
    if (!selected.length) return null;
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (const point of selected) {
      minX = Math.min(minX, point.x); maxX = Math.max(maxX, point.x);
      minY = Math.min(minY, point.y); maxY = Math.max(maxY, point.y);
    }
    if (minX === maxX) { minX -= 0.5; maxX += 0.5; }
    if (minY === maxY) { minY -= 0.5; maxY += 0.5; }
    return { minX, maxX, minY, maxY };
  }
  function createProjection(bounds, width, height, view = {}) {
    const box = bounds || { minX: -1, maxX: 1, minY: -1, maxY: 1 };
    const scale = Math.max(1, Math.min(width - 100, height - 100)) / Math.max(box.maxX - box.minX, box.maxY - box.minY) * (view.zoom ?? 1);
    const midX = (box.minX + box.maxX) / 2, midY = (box.minY + box.maxY) / 2;
    const originX = width / 2 + (view.panX ?? 0), originY = height / 2 + (view.panY ?? 0);
    return {
      forward: point => ({ x: (point.x - midX) * scale + originX, y: originY - (point.y - midY) * scale }),
      inverse: point => ({ x: (point.x - originX) / scale + midX, y: (originY - point.y) / scale + midY }),
    };
  }
  function nearestPoint(points, position, projection, radius = 10) {
    let best = null, distance = radius * radius;
    for (const point of points) {
      const screen = projection.forward(point);
      const squared = (screen.x - position.x) ** 2 + (screen.y - position.y) ** 2;
      if (squared <= distance) { best = point; distance = squared; }
    }
    return best;
  }
  // Even/odd ray crossing matches the fill of the drawn lasso, including concave loops.
  function insideLasso({ x, y }, polygon) {
    let inside = false;
    for (let i = 0, j = polygon.length - 1; i < polygon.length; j = i++) {
      const a = polygon[i], b = polygon[j];
      if ((a.y > y) !== (b.y > y) && x < a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y)) inside = !inside;
    }
    return inside;
  }
  function createState(points) {
    return { group: points[0]?.group ?? '', colorBy: 'line', hidden: new Set(), selectedId: null, hoveredId: null };
  }
  function reduceState(state, action, points) {
    const next = { ...state, hidden: new Set(state.hidden) };
    if (action.type === 'group') {
      next.group = action.value; next.hidden.clear(); next.selectedId = null; next.hoveredId = null;
    }
    if (action.type === 'color') { next.colorBy = action.value; next.hidden.clear(); }
    if (action.type === 'toggle') {
      const value = String(action.value);
      if (next.hidden.has(value)) next.hidden.delete(value); else next.hidden.add(value);
    }
    const visible = filterPoints(points, next.group, next.colorBy, next.hidden);
    const contains = id => visible.some(point => point.id === id);
    if (!contains(next.selectedId)) next.selectedId = null;
    if (!contains(next.hoveredId)) next.hoveredId = null;
    if (action.type === 'pin' && contains(action.id)) next.selectedId = action.id;
    if (action.type === 'hover') next.hoveredId = contains(action.id) ? action.id : null;
    if (action.type === 'unpin') { next.selectedId = null; next.hoveredId = null; }
    if (action.type === 'step' && visible.length) {
      const current = visible.findIndex(point => point.id === (next.selectedId ?? next.hoveredId));
      const index = current < 0 ? (action.direction < 0 ? visible.length - 1 : 0) : (current + action.direction + visible.length) % visible.length;
      next.selectedId = visible[index].id;
    }
    return next;
  }
  function createImageSlot(document, container) {
    let revision = 0;
    return function update(path, description) {
      const current = ++revision;
      const status = document.createElement('p');
      status.className = 'image-status';
      const safe = typeof path === 'string' && /^assets\/crops\/[A-Za-z0-9_./-]+\.jpg$/.test(path) && !path.split('/').includes('..');
      status.textContent = safe ? 'Loading image…' : 'Image unavailable for this cell.';
      container.replaceChildren(status);
      if (!safe) return;
      const image = document.createElement('img');
      image.alt = description;
      image.decoding = 'async';
      image.onload = () => { if (revision === current) container.replaceChildren(image); };
      image.onerror = () => {
        if (revision === current) {
          status.textContent = 'Image could not be loaded. ' + description;
          status.className = 'image-status image-error';
          container.replaceChildren(status);
        }
      };
      image.src = path;
    };
  }
  function isSafeCropPath(path) {
    return typeof path === 'string' && /^assets\/crops\/[A-Za-z0-9_./-]+\.jpg$/.test(path) && !path.split('/').includes('..');
  }
  function loadImageElement(document, path) {
    return new Promise(resolve => {
      const image = document.createElement('img');
      image.decoding = 'async';
      image.onload = () => resolve(image);
      image.onerror = () => resolve(null);
      image.src = path;
    });
  }
  // The packed JPEG uses blue for nucleus pixels and red for cell pixels.
  // SVG filters isolate the two masks without reading local image pixels in JS.
  function createSegmentationOverlay(document, size, outlines, path, center) {
    const svg = (tag, attrs) => {
      const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
      for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
      return node;
    };
    const overlay = svg('svg', { class: 'segmentation-overlay', viewBox: `0 0 ${size} ${size}`, 'aria-hidden': 'true' });
    for (const layer of outlines) {
      overlay.append(svg('image', { href: path, width: size, height: size, filter: `url(#mask-${layer})` }));
    }
    if (center) overlay.append(svg('circle', { cx: center.x, cy: center.y, r: 3 }));
    return overlay;
  }
  // Tint and add grayscale JPEGs without pixel readback, so downloaded reports
  // also work via file://. All selections use the same display-only colors.
  function createChannelMixSlot(document, container, loadImage = path => loadImageElement(document, path)) {
    let revision = 0;
    return function update(descriptor, description) {
      const current = ++revision;
      const status = document.createElement('p');
      status.className = 'image-status';
      if (!descriptor || descriptor.type === 'none') {
        status.textContent = 'Select at least one channel to preview.';
        container.replaceChildren(status);
        return;
      }
      const layers = descriptor.layers ?? [];
      if (!layers.length || layers.some(layer => !isSafeCropPath(layer.path))) {
        status.textContent = 'Image unavailable for this cell.';
        status.className = 'image-status image-error';
        container.replaceChildren(status);
        return;
      }
      status.textContent = 'Loading image…';
      container.replaceChildren(status);
      const mask = descriptor.mask;
      const requests = layers.map(layer => loadImage(layer.path));
      if (mask) requests.push(isSafeCropPath(mask.path) ? loadImage(mask.path) : null);
      Promise.all(requests).then(images => {
        if (revision !== current) return;
        const maskImage = mask ? images.pop() : null;
        const loaded = images.map((image, index) => image && { image, color: layers[index].color }).filter(Boolean);
        if (loaded.length !== layers.length) {
          status.textContent = 'Image could not be loaded for every selected channel. ' + description;
          status.className = 'image-status image-error';
          container.replaceChildren(status);
          return;
        }
        const size = loaded[0].image.naturalWidth || 224;
        const mix = document.createElement('canvas');
        mix.width = size; mix.height = size;
        const ctx = mix.getContext('2d');
        if (!ctx) {
          status.textContent = 'Channel mixing is unavailable in this browser.';
          status.className = 'image-status image-error';
          container.replaceChildren(status);
          return;
        }
        {
          ctx.fillStyle = '#000'; ctx.fillRect(0, 0, size, size);
          for (const { image, color } of loaded) {
            // Multiply tints the grayscale pixels without losing intensity,
            // then "lighter" (additive) stacks each tinted channel together.
            const layer = document.createElement('canvas');
            layer.width = size; layer.height = size;
            const layerCtx = layer.getContext('2d');
            if (!layerCtx) {
              status.textContent = 'Channel mixing is unavailable in this browser.';
              status.className = 'image-status image-error';
              container.replaceChildren(status);
              return;
            }
            layerCtx.drawImage(image, 0, 0, size, size);
            layerCtx.globalCompositeOperation = 'multiply';
            layerCtx.fillStyle = color;
            layerCtx.fillRect(0, 0, size, size);
            ctx.globalCompositeOperation = 'lighter';
            ctx.drawImage(layer, 0, 0);
          }
        }
        const maskDrawn = maskImage && maskImage.naturalWidth === size && maskImage.naturalHeight === size;
        const outlines = maskDrawn ? mask.outlines : [];
        const center = descriptor.center;
        const visible = [...outlines.map(layer => ({ nuclei: 'nuclei outlines', cells: 'cell outlines' }[layer])),
          ...(center ? ['nucleus center'] : [])];
        const notes = [...visible, ...(mask && !maskDrawn ? ['segmentation image unavailable'] : [])];
        mix.setAttribute('role', 'img');
        mix.setAttribute('aria-label', [description, ...notes].join(' · '));
        if (visible.length) {
          const frame = document.createElement('div');
          frame.className = 'channel-mix';
          frame.append(mix, createSegmentationOverlay(document, size, outlines, mask?.path, center));
          container.replaceChildren(frame);
        } else {
          container.replaceChildren(mix);
        }
      });
    };
  }
  function mountDashboard(document, window) {
    const $ = id => document.getElementById(id);
    const element = (tag, text, className) => {
      const node = document.createElement(tag);
      if (text !== undefined) node.textContent = String(text);
      if (className) node.className = className;
      return node;
    };
    const fail = error => {
      $('error-banner').textContent = 'The dashboard could not load: ' + error.message;
      $('error-banner').hidden = false;
      $('empty-state').textContent = 'Invalid report data. Rebuild this report from the validated source files.';
      $('empty-state').hidden = false;
      return null;
    };
    let data;
    try {
      data = JSON.parse($('report-data').textContent);
      if (!data || data.schema_version !== 1 || !Array.isArray(data.points)) throw new Error('Invalid report schema (expected version 1).');
      const ids = new Set();
      for (const point of data.points) {
        if (typeof point.id !== 'string' || typeof point.group !== 'string' || !Number.isFinite(point.x) || !Number.isFinite(point.y) || ids.has(point.id)) throw new Error('Invalid or duplicate cell coordinates.');
        ids.add(point.id);
      }
    } catch (error) { return fail(error); }
    const points = data.points;
    const byId = new Map(points.map(point => [point.id, point]));
    const groups = [...new Set(points.map(point => point.group))];
    const number = value => Number.isFinite(value) ? value.toLocaleString('en-US') : 'Not recorded';
    const channels = CHANNELS;
    const segmentationLayers = ['nuclei', 'cells', 'center'];
    function availableSegmentation(point) {
      const available = [];
      if (isSafeCropPath(point.images?.segmentation)) {
        if (point.mask_status !== 'cells_only') available.push('nuclei');
        if (point.mask_status !== 'nuclei_only') available.push('cells');
      }
      if (Number.isFinite(point.crop_center_x) && Number.isFinite(point.crop_center_y)) available.push('center');
      return available;
    }
    const availableLayers = new Set(points.flatMap(availableSegmentation));
    const bundled = data.images?.status === 'bundled';
    $('catalog-download').hidden = data.catalog?.path !== 'data/pilot.duckdb';
    const example = data.example_warehouse;
    const exampleBundled = example?.status === 'bundled' && example.path === 'data/pccma-example-warehouse.zip'
      && Number.isFinite(example.bytes) && Number.isFinite(example.cells) && Number.isFinite(example.images);
    $('example-warehouse').hidden = !exampleBundled;
    if (exampleBundled) {
      $('example-warehouse-link').setAttribute('href', example.path);
      $('example-warehouse-note').textContent = `ZIP, ${(example.bytes / 1e6).toFixed(1)} MB · ${number(example.cells)} cells · ${example.profiles === true ? 'images, outlines, profiles' : 'images, outlines'}`;
    }
    const palette = ['#73b9d7', '#eba16d', '#9dc88c', '#c6a0d8', '#e3859d', '#6ec8ba', '#d5c575', '#95a1e1', '#d7ad91', '#88b7a2', '#c2b6e8', '#d7a8bf', '#8cc8d1', '#b6c079'];
    let state = createState(points), visible = [], projection;
    let view = { zoom: 1, panX: 0, panY: 0 };
    let width = 800, height = 600, colors = new Map(), drag = null, lastInspectorKey = null;
    const canvas = $('plot');
    const moveToggle = $('move-plot'), gallery = $('selection-gallery');
    const galleryPageSize = 24;
    let movePlot = false, selectedRegion = null, selectedIds = new Set(), galleryPage = 0;
    const lassoHelp = $('plot-help').textContent;
    const plotContains = ({ x, y }) => x >= 36 && x <= width - 19 && y >= 20 && y <= height - 40;
    // Software-backed canvas also avoids a verified Chromium compositor blank
    // after viewport changes; the small point clouds do not need GPU backing.
    const ctx = canvas.getContext('2d', { willReadFrequently: true });
    if (!ctx) return fail(new Error('Canvas rendering is not supported by this browser.'));
    const timepoints = Array.isArray(data.summary?.timepoints) ? data.summary.timepoints : [];
    const timepointLabel = timepoints.length === 1 ? `Timepoint ${timepoints[0]} h`
      : timepoints.length > 1 ? `Timepoints ${timepoints.join(', ')} h` : null;
    $('plate-label').textContent = 'Plate ' + (data.plate ?? 'not recorded') + ' · exact crop-key joins · published post-QC cells'
      + (timepointLabel ? ' · ' + timepointLabel : '');
    // One plain sentence on what the page holds; every figure comes from the report data.
    const lineCount = new Set(points.map(point => point.line)).size;
    const maskCount = Number(data.summary?.mask_cells) || 0;
    $('page-summary').textContent = `${number(points.length)} post-QC single cells from ${number(lineCount)} cell lines `
      + `(${number(groups.length)} cancer groups), shown on UMAP embeddings with their Cell Painting image crops`
      + (maskCount ? ' and saved CellProfiler segmentation outlines.' : '.');
    const summaries = [[points.length, 'plotted cells'], [new Set(points.map(point => point.line)).size, 'cell lines'], [groups.length, 'cancer groups'], [data.summary?.warehouse_cells, 'warehouse cells']];
    for (const [count, label] of summaries) {
      const item = element('div', undefined, 'summary-item');
      item.append(element('span', number(count), 'summary-value'), element('span', label, 'summary-label'));
      $('summary').append(item);
    }
    if (!bundled) {
      $('image-warning').hidden = false;
      $('image-warning').textContent = 'CROP IMAGES UNAVAILABLE — diagnostic coordinates-only preview. No real cell crops are bundled or loaded. ' + (data.images?.message ?? 'The extracted-cell image warehouse was not supplied.');
    }
    const groupSelect = $('group-select');
    for (const group of groups) {
      const count = points.filter(point => point.group === group).length;
      const option = element('option', group + ' · ' + number(count) + ' cells');
      option.value = group; groupSelect.append(option);
    }
    groupSelect.value = state.group;
    groupSelect.disabled = groups.length === 0;
    const metadataEntry = (container, key, value) => container.append(element('dt', key), element('dd', value ?? 'Not recorded'));
    const provenance = $('provenance-metadata');
    for (const [key, value] of [
      ['Plate', data.plate], ['Extraction run', data.run_id], ['Warehouse cells', number(data.summary?.warehouse_cells)],
      ['Displayed cells', number(points.length)], ['Excluded UMAP rows', number(data.summary?.excluded_umap_rows)],
      ['Timepoint(s)', timepoints.length ? timepoints.join(', ') + ' h' : null],
      ['UMAP source', data.sources?.umap?.name], ['UMAP SHA-256', data.sources?.umap?.sha256],
      ['Crop index', data.sources?.crop_index?.name], ['Crop-index SHA-256', data.sources?.crop_index?.sha256],
      ['QC membership', data.sources?.qc], ['Images', data.images?.status], ['Image details', data.images?.message],
    ]) metadataEntry(provenance, key, value);
    if (data.sources?.segmentation_index) {
      metadataEntry(provenance, 'Segmentation index', data.sources.segmentation_index.name);
      metadataEntry(provenance, 'Segmentation index SHA-256', data.sources.segmentation_index.sha256);
      metadataEntry(provenance, 'Cells with saved outline crops', `${number(data.summary?.mask_cells)} of ${number(points.length)}`);
    }

    function renderLegend() {
      const allCategories = [...new Set(points.map(point => category(point, state.colorBy)))].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
      colors = new Map(allCategories.map((value, index) => [value, palette[index % palette.length]]));
      const counts = new Map();
      for (const point of points) if (point.group === state.group) {
        const value = category(point, state.colorBy); counts.set(value, (counts.get(value) ?? 0) + 1);
      }
      $('legend').replaceChildren();
      $('legend-title').textContent = { line: 'Cell lines', cluster: 'Clusters', well: 'Wells' }[state.colorBy];
      for (const value of allCategories.filter(value => counts.has(value))) {
        const button = element('button');
        button.type = 'button';
        button.setAttribute('aria-pressed', String(!state.hidden.has(value)));
        button.setAttribute('aria-label', value + ', ' + number(counts.get(value)) + ' cells; toggle visibility');
        const swatch = element('span', undefined, 'swatch'); swatch.style.backgroundColor = colors.get(value); swatch.setAttribute('aria-hidden', 'true');
        button.append(swatch, element('span', value), element('span', number(counts.get(value)), 'legend-count'));
        button.addEventListener('click', () => dispatch({ type: 'toggle', value }));
        $('legend').append(button);
      }
    }
    function draw() {
      projection = createProjection(groupBounds(points, state.group), width, height, view);
      ctx.clearRect(0, 0, width, height);
      ctx.strokeStyle = '#24303b'; ctx.lineWidth = 0.7; ctx.fillStyle = '#748498'; ctx.font = '10px system-ui';
      for (let x = 50; x < width - 20; x += 100) {
        ctx.beginPath(); ctx.moveTo(x, 25); ctx.lineTo(x, height - 38); ctx.stroke();
        ctx.fillText(projection.inverse({ x, y: height / 2 }).x.toFixed(1), x - 10, height - 27);
      }
      for (let y = 50; y < height - 45; y += 100) {
        ctx.beginPath(); ctx.moveTo(37, y); ctx.lineTo(width - 20, y); ctx.stroke();
        ctx.fillText(projection.inverse({ x: width / 2, y }).y.toFixed(1), 7, y - 4);
      }
      ctx.save(); ctx.beginPath(); ctx.rect(36, 20, Math.max(1, width - 55), Math.max(1, height - 60)); ctx.clip();
      const loop = drag?.moved && drag.path ? drag.path : selectedRegion?.map(projection.forward);
      if (loop?.length > 1) {
        ctx.beginPath(); ctx.moveTo(loop[0].x, loop[0].y);
        for (const { x, y } of loop.slice(1)) ctx.lineTo(x, y);
        ctx.closePath();
        ctx.fillStyle = '#78c6bc25'; ctx.fill('evenodd');
        ctx.strokeStyle = '#86dbce'; ctx.lineWidth = 1.5; ctx.stroke();
      }
      ctx.globalAlpha = 0.83;
      for (const point of visible) {
        const screen = projection.forward(point);
        if (screen.x < 30 || screen.x > width || screen.y < 15 || screen.y > height - 35) continue;
        ctx.fillStyle = colors.get(category(point, state.colorBy)) || palette[0];
        ctx.beginPath(); ctx.arc(screen.x, screen.y, 2.6, 0, Math.PI * 2); ctx.fill();
        if (selectedIds.has(point.id)) {
          ctx.strokeStyle = '#86dbce'; ctx.lineWidth = 1.2;
          ctx.beginPath(); ctx.arc(screen.x, screen.y, 4.5, 0, Math.PI * 2); ctx.stroke();
        }
      }
      ctx.globalAlpha = 1;
      for (const [id, color, radius] of [[state.hoveredId, '#86dbce', 6], [state.selectedId, '#ffffff', 8]]) {
        const point = byId.get(id);
        if (!point) continue;
        const screen = projection.forward(point);
        ctx.strokeStyle = color; ctx.lineWidth = 1.8;
        ctx.beginPath(); ctx.arc(screen.x, screen.y, radius, 0, Math.PI * 2); ctx.stroke();
      }
      ctx.restore();
      $('zoom-label').textContent = Math.round(view.zoom * 100) + '%';
      $('zoom-in').disabled = view.zoom >= 20;
      $('zoom-out').disabled = view.zoom <= 0.5;
    }
    const hoverPreview = $('hover-preview');
    const channelCheckbox = name => $('channel-toggle-' + name);
    function selectedChannels() { return channels.filter(name => channelCheckbox(name).checked); }
    const segmentationToggle = $('segmentation-toggle');
    const segmentationCheckbox = layer => $('segmentation-' + layer);
    const selectedSegmentation = () => segmentationToggle.checked
      ? segmentationLayers.filter(layer => availableLayers.has(layer) && segmentationCheckbox(layer).checked) : [];
    // Bound decoded-image memory while reusing layers between hover and pin.
    const imageCache = new Map();
    function loadChannelImage(path) {
      if (imageCache.has(path)) return imageCache.get(path);
      const pending = loadImageElement(document, path).then(image => {
        if (!image && imageCache.get(path) === pending) imageCache.delete(path);
        return image;
      });
      imageCache.set(path, pending);
      if (imageCache.size > 50) imageCache.delete(imageCache.keys().next().value);
      return pending;
    }
    function mixDescriptor(point, chosen, segmentation) {
      if (!chosen.length) return { type: 'none' };
      const visible = availableSegmentation(point).filter(layer => segmentation.includes(layer));
      const outlines = visible.filter(layer => layer !== 'center');
      const mask = outlines.length ? { path: point.images.segmentation, outlines } : null;
      const center = visible.includes('center') ? { x: point.crop_center_x, y: point.crop_center_y } : null;
      return { type: 'mix', layers: chosen.map(name => ({ path: point.images?.[name], color: CHANNEL_TINT[name] })), mask, center };
    }
    function channelLabel(chosen) {
      return chosen.length ? chosen.join(' + ') : 'No channel selected';
    }
    const updateHoverImage = createChannelMixSlot(document, $('hover-preview-image'), loadChannelImage);
    let hoverPreviewKey = null;
    function hideHoverPreview() {
      hoverPreview.hidden = true;
      hoverPreviewKey = null;
    }
    function updateHoverContent(point) {
      const chosen = selectedChannels();
      const segmentation = selectedSegmentation();
      const key = point.id + ':' + chosen.join(',') + ':' + segmentation.join(',');
      if (key === hoverPreviewKey) return;
      hoverPreviewKey = key;
      const label = channelLabel(chosen);
      $('hover-preview-title').textContent = point.line + ' · ' + point.well + ' / ' + point.site + ' · ' + label;
      updateHoverImage(mixDescriptor(point, chosen, segmentation), label + ' crop · ' + point.id);
    }
    function showHoverPreview(point, event) {
      if (!point || !bundled || point.id === state.selectedId) { hideHoverPreview(); return; }
      updateHoverContent(point);
      hoverPreview.hidden = false;
      const rect = hoverPreview.getBoundingClientRect();
      const margin = 8, gap = 14;
      const left = event.clientX + gap + rect.width <= window.innerWidth - margin
        ? event.clientX + gap : event.clientX - rect.width - gap;
      const top = event.clientY + gap + rect.height <= window.innerHeight - margin
        ? event.clientY + gap : event.clientY - rect.height - gap;
      hoverPreview.style.left = Math.max(margin, Math.min(left, window.innerWidth - rect.width - margin)) + 'px';
      hoverPreview.style.top = Math.max(margin, Math.min(top, window.innerHeight - rect.height - margin)) + 'px';
    }
    function renderInspector(force = false) {
      if (!state.hoveredId || state.hoveredId === state.selectedId) hideHoverPreview();
      const point = byId.get(state.selectedId ?? state.hoveredId);
      const chosen = selectedChannels();
      const segmentation = selectedSegmentation();
      const key = (point?.id ?? '') + ':' + chosen.join(',') + ':' + Boolean(state.selectedId) + ':' + segmentation.join(',');
      if (!force && key === lastInspectorKey) return;
      lastInspectorKey = key;
      $('pin-status').textContent = state.selectedId ? 'Pinned' : 'Unpinned';
      $('pin-status').className = state.selectedId ? 'badge pinned' : 'badge';
      $('unpin-cell').disabled = !state.selectedId;
      $('previous-cell').disabled = !visible.length; $('next-cell').disabled = !visible.length;
      for (const name of channels) channelCheckbox(name).disabled = !bundled;
      segmentationToggle.disabled = !bundled || availableLayers.size === 0;
      for (const layer of segmentationLayers) {
        segmentationCheckbox(layer).disabled = !bundled || !segmentationToggle.checked || !availableLayers.has(layer);
      }
      $('inspector-title').textContent = point ? point.line ?? 'Cell preview' : 'Point preview';
      $('inspector-hint').textContent = state.selectedId ? 'Pinned cell. Hover another point to compare it in the floating preview; use Previous / Next to browse visible cells.' : 'Hover a point to inspect its extracted cell crop. Click or tap to keep it here.';
      $('cell-id').textContent = point?.id ?? 'No cell selected';
      $('cell-metadata').replaceChildren();
      $('crop-area').replaceChildren();
      if (!point) {
        $('crop-area').append(element('p', visible.length ? 'Hover a point or use Next to inspect a cell.' : 'No cells are visible. Show a legend category or choose another group.', 'crop-placeholder'));
        return;
      }
      for (const [label, value] of [
        ['Cancer group', point.group], ['Cell line', point.line], ['Tissue', point.tissue], ['Well / site', point.well + ' / ' + point.site],
        ['Cell / nucleus', point.cell + ' / ' + point.nucleus], ['Timepoint', point.time == null ? null : point.time + ' h'],
        ['Cluster', point.cluster], ['UMAP (1, 2)', point.x.toFixed(3) + ', ' + point.y.toFixed(3)],
        ['Nucleus center (x, y)', point.cx == null || point.cy == null ? null : String(point.cx) + ', ' + String(point.cy)],
      ]) metadataEntry($('cell-metadata'), label, value);
      if (point.mask_status) {
        const maskLabels = { both: 'Nucleus and cell outlines', nuclei_only: 'Nucleus outlines only',
          cells_only: 'Cell outlines only', missing_source: 'No saved outlines for this field' };
        metadataEntry($('cell-metadata'), 'Segmentation data', maskLabels[point.mask_status]);
      }
      if (!bundled) {
        $('crop-area').append(element('p', 'Crops unavailable. This diagnostic report contains cell coordinates and metadata only; no real images have been loaded.', 'crop-placeholder'));
        return;
      }
      const label = channelLabel(chosen);
      const mainFigure = element('figure', undefined, 'crop-figure composite');
      const mainCaption = element('figcaption', chosen.length ? 'Live mix · ' + label : 'No channels selected');
      const mainFrame = element('div', undefined, 'image-frame');
      mainFigure.append(mainCaption, mainFrame); $('crop-area').append(mainFigure);
      createChannelMixSlot(document, mainFrame, loadChannelImage)(mixDescriptor(point, chosen, segmentation), label + ' crop · ' + point.id);
      for (const channel of chosen) {
        const figure = element('figure', undefined, 'crop-figure');
        const caption = element('figcaption', channel);
        const frame = element('div', undefined, 'image-frame');
        figure.append(caption, frame); $('crop-area').append(figure);
        createImageSlot(document, frame)(point.images?.[channel], channel + ' crop · ' + point.id);
      }
    }
    function renderGallery() {
      gallery.hidden = selectedRegion === null;
      const images = $('selection-images');
      images.replaceChildren();
      if (gallery.hidden) return;
      const total = selectedIds.size;
      const start = galleryPage * galleryPageSize;
      const end = Math.min(start + galleryPageSize, total);
      $('selection-count').textContent = `${number(total)} ${total === 1 ? 'cell' : 'cells'} selected`
        + (total > galleryPageSize ? ` · showing ${number(start + 1)}–${number(end)}` : '');
      $('selection-pages').hidden = !bundled || total <= galleryPageSize;
      $('selection-prev').disabled = start === 0;
      $('selection-next').disabled = end >= total;
      if (!total || !bundled) {
        images.append(element('p', total ? 'Crop images are unavailable in this report.' : 'No visible cells in this area. Draw another loop.', 'crop-placeholder'));
        return;
      }
      const chosen = selectedChannels(), segmentation = selectedSegmentation();
      const label = channelLabel(chosen);
      for (const id of [...selectedIds].slice(start, end)) {
        const point = byId.get(id);
        const figure = element('figure', undefined, 'crop-figure');
        const caption = element('figcaption', `${point.line} · ${point.well} / ${point.site}`);
        caption.title = id;
        const frame = element('div', undefined, 'image-frame');
        figure.append(caption, frame); images.append(figure);
        createChannelMixSlot(document, frame, loadChannelImage)(mixDescriptor(point, chosen, segmentation), `${label} crop · ${id}`);
      }
    }
    function clearSelection() {
      selectedRegion = null; selectedIds.clear(); galleryPage = 0;
      renderGallery();
    }
    function refreshFilters() {
      visible = filterPoints(points, state.group, state.colorBy, state.hidden);
      $('group-title').textContent = state.group || 'UMAP';
      const total = points.filter(point => point.group === state.group).length;
      $('plot-count').textContent = number(visible.length) + ' / ' + number(total) + ' group cells · ' + number(points.length) + ' on plate';
      $('empty-state').hidden = visible.length > 0;
      $('empty-state').textContent = !points.length ? 'No cells are present in this report.' : 'No visible cells in this group. Click a legend category to show cells, or choose another group.';
      moveToggle.disabled = !visible.length;
      if (!visible.length && movePlot) setMovePlot(false);
      if (selectedRegion !== null) {
        const remaining = new Set(visible.filter(point => selectedIds.has(point.id)).map(point => point.id));
        if (remaining.size !== selectedIds.size) {
          selectedIds = remaining; galleryPage = 0; renderGallery();
        }
      }
      renderLegend(); renderInspector(true); draw();
    }
    function dispatch(action) {
      state = reduceState(state, action, points);
      if (['group', 'color', 'toggle'].includes(action.type)) refreshFilters();
      else { renderInspector(); draw(); }
    }
    function stopDrag() {
      const id = drag?.id;
      drag = null;
      canvas.style.cursor = movePlot ? 'grab' : 'crosshair';
      if (id != null && canvas.hasPointerCapture?.(id)) canvas.releasePointerCapture(id);
    }
    function setMovePlot(enabled) {
      movePlot = enabled;
      stopDrag();
      moveToggle.setAttribute('aria-pressed', String(enabled));
      $('plot-help').textContent = enabled ? 'Drag to move the plot · click/tap to pin · turn off Move plot to select cells' : lassoHelp;
      dispatch({ type: 'hover', id: null });
    }
    function resize() {
      if (drag?.path) stopDrag();
      const rect = canvas.getBoundingClientRect();
      width = Math.max(100, rect.width); height = Math.max(100, rect.height);
      const ratio = window.devicePixelRatio || 1;
      canvas.width = Math.round(width * ratio); canvas.height = Math.round(height * ratio);
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0); draw();
    }
    function position(event) {
      const rect = canvas.getBoundingClientRect();
      return { x: (event.clientX - rect.left) * width / rect.width, y: (event.clientY - rect.top) * height / rect.height };
    }
    function zoom(factor, anchor = { x: width / 2, y: height / 2 }) {
      if (drag?.path) return;
      const nextZoom = Math.max(0.5, Math.min(20, view.zoom * factor));
      const ratio = nextZoom / view.zoom;
      view.panX = anchor.x - width / 2 - (anchor.x - width / 2 - view.panX) * ratio;
      view.panY = anchor.y - height / 2 - (anchor.y - height / 2 - view.panY) * ratio;
      view.zoom = nextZoom; draw();
    }
    function reset() { stopDrag(); view = { zoom: 1, panX: 0, panY: 0 }; draw(); }
    groupSelect.addEventListener('change', () => { clearSelection(); reset(); dispatch({ type: 'group', value: groupSelect.value }); });
    moveToggle.addEventListener('click', () => setMovePlot(!movePlot));
    $('clear-selection').addEventListener('click', () => { clearSelection(); draw(); moveToggle.focus(); });
    $('selection-prev').addEventListener('click', () => { galleryPage--; renderGallery(); });
    $('selection-next').addEventListener('click', () => { galleryPage++; renderGallery(); });
    $('color-select').addEventListener('change', () => dispatch({ type: 'color', value: $('color-select').value }));
    const onImageControlsChange = () => {
      renderInspector(true);
      if (!gallery.hidden) renderGallery();
      if (hoverPreviewKey !== null) updateHoverContent(byId.get(state.hoveredId));
    };
    for (const name of channels) {
      channelCheckbox(name).addEventListener('change', onImageControlsChange);
    }
    segmentationToggle.addEventListener('change', onImageControlsChange);
    for (const layer of segmentationLayers) segmentationCheckbox(layer).addEventListener('change', onImageControlsChange);
    $('previous-cell').addEventListener('click', () => dispatch({ type: 'step', direction: -1 }));
    $('next-cell').addEventListener('click', () => dispatch({ type: 'step', direction: 1 }));
    $('unpin-cell').addEventListener('click', () => dispatch({ type: 'unpin' }));
    $('zoom-in').addEventListener('click', () => zoom(1.3));
    $('zoom-out').addEventListener('click', () => zoom(1 / 1.3));
    $('reset-view').addEventListener('click', reset);
    canvas.addEventListener('wheel', event => { event.preventDefault(); zoom(Math.exp(-Math.max(-100, Math.min(100, event.deltaY)) * 0.002), position(event)); }, { passive: false });
    canvas.addEventListener('pointerdown', event => {
      if (drag || !visible.length || (event.button !== undefined && event.button !== 0)) return;
      const at = position(event);
      drag = { id: event.pointerId, start: at, moved: false,
        ...(movePlot ? { panX: view.panX, panY: view.panY } : { path: [at] }) };
      canvas.setPointerCapture(event.pointerId); canvas.focus({ preventScroll: true });
    });
    canvas.addEventListener('pointermove', event => {
      const at = position(event);
      if (drag) {
        if (drag.id !== event.pointerId) return;
        if (!drag.moved && Math.hypot(at.x - drag.start.x, at.y - drag.start.y) > 4) {
          drag.moved = true;
          hideHoverPreview();
        }
        if (drag.path) {
          const last = drag.path[drag.path.length - 1];
          if (Math.hypot(at.x - last.x, at.y - last.y) >= 3) {
            drag.path.push(at);
            if (drag.moved) draw();
          }
          return;
        }
        if (drag.moved) { view.panX = drag.panX + at.x - drag.start.x; view.panY = drag.panY + at.y - drag.start.y; canvas.style.cursor = 'grabbing'; draw(); }
      } else if (event.pointerType !== 'touch') {
        const point = nearestPoint(visible, at, projection, 10);
        if ((point?.id ?? null) !== state.hoveredId) dispatch({ type: 'hover', id: point?.id });
        canvas.style.cursor = point ? 'pointer' : movePlot ? 'grab' : 'crosshair';
        showHoverPreview(point, event);
      }
    });
    canvas.addEventListener('pointerup', event => {
      if (!drag || drag.id !== event.pointerId) return;
      const at = position(event);
      const { path, moved, start } = drag;
      stopDrag();
      if (!moved && Math.hypot(at.x - start.x, at.y - start.y) <= 4) {
        const point = nearestPoint(visible, at, projection, event.pointerType === 'touch' ? 18 : 10);
        if (point) dispatch({ type: 'pin', id: point.id });
      } else if (path) {
        if (path.length >= 3) {
          path.push(at);
          selectedRegion = path.map(projection.inverse);
          selectedIds = new Set(visible.filter(point => plotContains(projection.forward(point))
            && insideLasso(point, selectedRegion)).map(point => point.id));
          galleryPage = 0;
          renderGallery();
        }
        draw();
      }
    });
    function cancelPointer(event) {
      if (!drag || drag.id !== event.pointerId) return;
      stopDrag(); draw();
    }
    canvas.addEventListener('pointercancel', cancelPointer);
    canvas.addEventListener('lostpointercapture', cancelPointer);
    canvas.addEventListener('pointerleave', () => { if (!drag) dispatch({ type: 'hover', id: null }); });
    canvas.addEventListener('keydown', event => {
      if (['ArrowRight', 'ArrowDown', 'ArrowLeft', 'ArrowUp'].includes(event.key)) { event.preventDefault(); dispatch({ type: 'step', direction: ['ArrowLeft', 'ArrowUp'].includes(event.key) ? -1 : 1 }); }
      if (event.key === 'Escape') {
        event.preventDefault();
        if (drag?.path) { stopDrag(); draw(); }
        else if (selectedRegion !== null) { clearSelection(); draw(); }
        else dispatch({ type: 'unpin' });
      }
      if (event.key === '+' || event.key === '=') { event.preventDefault(); zoom(1.3); }
      if (event.key === '-') { event.preventDefault(); zoom(1 / 1.3); }
      if (event.key === '0') reset();
    });
    window.addEventListener('resize', resize);
    if (window.ResizeObserver) new window.ResizeObserver(resize).observe($('plot-wrap'));
    const api = {
      get visiblePoints() { return visible.slice(); },
      get projection() { return projection; },
      get selectedPoint() { return byId.get(state.selectedId) ?? null; },
      get hoveredPoint() { return byId.get(state.hoveredId) ?? null; },
      selectPoint(point) { dispatch({ type: 'pin', id: typeof point === 'string' ? point : point?.id }); },
      hoverPoint(point) { dispatch({ type: 'hover', id: typeof point === 'string' ? point : point?.id }); },
    };
    window.dashboard = api;
    refreshFilters(); resize();
    return api;
  }
  const helpers = { category, filterPoints, groupBounds, createProjection, nearestPoint, createState, reduceState, createImageSlot, createChannelMixSlot, mountDashboard, CHANNELS, CHANNEL_TINT };
  if (typeof module !== 'undefined' && module.exports) module.exports = helpers;
  if (typeof document !== 'undefined' && typeof window !== 'undefined') mountDashboard(document, window);
})();
