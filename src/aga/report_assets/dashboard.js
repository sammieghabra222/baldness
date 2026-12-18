/* AGA target discovery dashboard. Hand-written, no libraries, no network.
   Data arrives as JSON embedded in this file (see aga/report.py). All text that
   comes from data is inserted with textContent, never as HTML. */
(function () {
'use strict';

// ---------------------------------------------------------------- data
const D = JSON.parse(document.getElementById('aga-data').textContent);
const chemblNode = document.getElementById('aga-chembl');
const CH = chemblNode ? JSON.parse(chemblNode.textContent) : null;

function unpack(t) {
  if (!t) return null;
  const cols = t.cols;
  return t.rows.map(function (r) {
    const o = {};
    for (let i = 0; i < cols.length; i++) o[cols[i]] = r[i];
    return o;
  });
}
function groupBy(rows, key) {
  const m = new Map();
  if (!rows) return m;
  for (const r of rows) {
    const k = r[key];
    if (!m.has(k)) m.set(k, []);
    m.get(k).push(r);
  }
  return m;
}
function indexBy(rows, key) {
  const m = new Map();
  if (rows) for (const r of rows) m.set(r[key], r);
  return m;
}

const GENES = unpack(D.genes);
const SIGNALS = unpack(D.signals);
const LOCI = unpack(D.loci);
const REGIONS = unpack(D.regions);
const STUDIES = unpack(D.studies);
const GENE_LOCUS = unpack(D.gene_locus);
const CAND = unpack(D.candidates);
const TRACT = unpack(D.tractability);
const EVID = unpack(D.evidence);
const MOUSE = unpack(D.mouse);
const L2G = unpack(D.l2g);
const VARS = unpack(D.variants);
const REP = D.reports || {};
const PHARM = CH ? unpack(CH.pharmacology) : null;
const DRUGS = CH ? unpack(CH.gene_drug) : null;

const geneById = indexBy(GENES, 'gene_id');
const candById = indexBy(CAND, 'gene_id');
const tractById = indexBy(TRACT, 'gene_id');
const studyById = indexBy(STUDIES, 'study_id');
const regionById = indexBy(REGIONS, 'region_id');
const locusById = indexBy(LOCI, 'locus_id');
const pharmById = indexBy(PHARM, 'gene_id');
const drugsByGene = groupBy(DRUGS, 'gene_id');
const evidByGene = groupBy(EVID, 'gene_id');
const mouseByGene = groupBy(MOUSE, 'gene_id');
const glByGene = groupBy(GENE_LOCUS, 'gene_id');
const glByRegion = groupBy(GENE_LOCUS, 'region_id');
const signalsByLocus = groupBy(SIGNALS, 'locus_id');
const l2gBySignal = groupBy(L2G, 'si');
const varsBySignal = groupBy(VARS, 'si');
if (SIGNALS) SIGNALS.forEach(function (s, i) { s.si = i; });

const regionOfLocus = new Map();
if (REGIONS) for (const r of REGIONS) for (const id of r.locus_ids) regionOfLocus.set(id, r.region_id);

const genesByChrom = groupBy(GENES, 'chrom');

function locusClass(l) {
  if (l.raw_only) return l.shoulder_of ? 'shoulder' : 'raw';
  if (l.best_confidence === 3) return 'susie';
  if (l.best_confidence === 2) return 'pics_ss';
  return 'pics_top';
}
function signalClass(s) {
  if (s.source === 'yap_raw_clump') return 'raw';
  if (s.confidence === 3) return 'susie';
  if (s.confidence === 2) return 'pics_ss';
  return 'pics_top';
}
const CLASSES = [
  ['susie', 'SuSiE fine-mapped (confidence 3)'],
  ['pics_ss', 'PICS from summary statistics (confidence 2)'],
  ['pics_top', 'PICS from a published top hit (confidence 1)'],
  ['raw', 'Raw-scan clump only, isolated'],
  ['shoulder', 'Raw-scan clump only, flagged shoulder'],
];
const CLASS_LABEL = {};
CLASSES.forEach(function (c) { CLASS_LABEL[c[0]] = c[1]; });

// Locus display values: p for the y axis, and where that p came from.
if (LOCI) for (const l of LOCI) {
  l.cls = locusClass(l);
  l.region_id = regionOfLocus.get(l.locus_id) || null;
  l.mid = (l.lead_min + l.lead_max) / 2;
  l.p = l.max_neglog10_p; l.p_from = l.p != null ? 'raw scan (Yap 2018)' : null;
  if (l.p == null) {
    let best = null;
    for (const s of signalsByLocus.get(l.locus_id) || []) {
      if (s.neglog10_p != null && (best == null || s.neglog10_p > best.neglog10_p)) best = s;
    }
    if (best) { l.p = best.neglog10_p; l.p_from = 'lead variant of a credible set in ' + best.study_id; }
  }
}

// ---------------------------------------------------------------- dom helpers
const NS = 'http://www.w3.org/2000/svg';
function setA(n, a) {
  if (!a) return;
  for (const k in a) {
    const v = a[k];
    if (v == null || v === false) continue;
    if (k === 'text') n.textContent = v;
    else if (k.slice(0, 2) === 'on') n.addEventListener(k.slice(2), v);
    else if (k === 'style' && typeof v === 'object') { for (const s in v) n.style.setProperty(s, v[s]); }
    else n.setAttribute(k, v === true ? '' : String(v));
  }
}
function add(n, kids) {
  for (const k of kids) {
    if (k == null || k === false) continue;
    if (Array.isArray(k)) add(n, k);
    else if (typeof k === 'object') n.appendChild(k);
    else n.appendChild(document.createTextNode(String(k)));
  }
  return n;
}
function el(tag, attrs) {
  const n = document.createElement(tag);
  setA(n, attrs);
  return add(n, Array.prototype.slice.call(arguments, 2));
}
function sv(tag, attrs) {
  const n = document.createElementNS(NS, tag);
  setA(n, attrs);
  return add(n, Array.prototype.slice.call(arguments, 2));
}
function clear(n) { n.replaceChildren(); return n; }

function fmtInt(v) { return v == null ? '–' : Number(v).toLocaleString('en-US'); }
function fmtNum(v, d) { return v == null ? '–' : Number(v).toFixed(d == null ? 2 : d); }
function fmtPos(v) { return v == null ? '–' : (v / 1e6).toFixed(2) + ' Mb'; }
function fmtP(v) { return v == null ? 'none on file' : fmtNum(v, 1) + ' (p ≈ 1e-' + Math.round(v) + ')'; }
function fmtBytes(b) {
  if (b == null) return '–';
  if (b >= 1e9) return (b / 1e9).toFixed(2) + ' GB';
  if (b >= 1e6) return (b / 1e6).toFixed(1) + ' MB';
  return (b / 1e3).toFixed(0) + ' kB';
}
function human(s) { return s == null ? '–' : String(s).replace(/_/g, ' '); }
function yesno(v) { return v == null ? '–' : v ? 'yes' : 'no'; }

// Minimal markdown for glossary text: **bold**, *italic*, `code`.
function md(text) {
  const out = [];
  const re = /\*\*(.+?)\*\*|\*(.+?)\*|`(.+?)`/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(text.slice(last, m.index));
    if (m[1] != null) out.push(el('b', { text: m[1] }));
    else if (m[2] != null) out.push(el('em', { text: m[2] }));
    else out.push(el('code', { text: m[3] }));
    last = re.lastIndex;
  }
  if (last < text.length) out.push(text.slice(last));
  return out;
}

// ---------------------------------------------------------------- tooltip
const tip = el('div', { id: 'tip', role: 'tooltip' });
function showTip(evt, content) {
  clear(tip);
  add(tip, [content]);
  tip.style.display = 'block';
  let x, y;
  if (evt && evt.clientX != null && (evt.clientX || evt.clientY)) { x = evt.clientX; y = evt.clientY; }
  else if (evt && evt.target && evt.target.getBoundingClientRect) {
    const r = evt.target.getBoundingClientRect(); x = r.left; y = r.bottom;
  } else { x = 20; y = 20; }
  const w = window.innerWidth || 1200, h = window.innerHeight || 800;
  const tw = Math.min(380, tip.offsetWidth || 300), th = tip.offsetHeight || 120;
  let left = x + 14, top = y + 14;
  if (left + tw > w - 8) left = Math.max(8, x - tw - 14);
  if (top + th > h - 8) top = Math.max(8, y - th - 14);
  tip.style.left = left + 'px';
  tip.style.top = top + 'px';
}
function hideTip() { tip.style.display = 'none'; }
function tipBox(title, rows, foot) {
  return el('div', null,
    el('div', { class: 'tt', text: title }),
    rows.filter(Boolean).map(function (r) {
      return el('div', { class: 'row' }, el('span', { text: r[0] }), el('span', { text: r[1] == null ? '–' : String(r[1]) }));
    }),
    foot ? el('div', { class: 'sub', text: foot }) : null);
}
function hover(node, builder) {
  node.addEventListener('pointermove', function (e) { showTip(e, builder()); });
  node.addEventListener('pointerleave', hideTip);
  node.addEventListener('focus', function (e) { showTip(e, builder()); });
  node.addEventListener('blur', hideTip);
  return node;
}

// ---------------------------------------------------------------- glossary terms
const GLOSS = new Map();
for (const g of D.glossary || []) for (const k of g.keys) if (!GLOSS.has(k)) GLOSS.set(k, g);
/** A term with its definition on hover or focus; click opens the glossary. */
function T(key, label) {
  const g = GLOSS.get(key);
  const n = el('span', { class: g ? 'term' : null, tabindex: g ? 0 : null, text: label || (g ? g.term : key) });
  if (!g) return n;
  hover(n, function () { return el('div', null, el('div', { class: 'tt', text: g.term }), el('div', null, md(g.text))); });
  n.addEventListener('click', function (e) { e.stopPropagation(); location.hash = '#/glossary/' + encodeURIComponent(key); });
  return n;
}

// ---------------------------------------------------------------- small components
function note(shows, misleads) {
  return el('div', { class: 'note' },
    el('p', null, el('b', { text: 'What this shows. ' }), shows),
    el('p', null, el('b', { text: 'How it can mislead. ' }), misleads));
}
function missingBox(what, how) {
  return el('div', { class: 'missing' }, el('b', { text: 'Not built yet: ' }), what,
    how ? el('div', { class: 'small', text: how }) : null);
}
function chip(text, title) {
  const c = el('span', { class: 'chip', text: text });
  if (title) hover(c, function () { return el('div', { text: title }); });
  return c;
}
function tierBadge(t) { return t ? el('span', { class: 'tier', text: t }) : el('span', { class: 'sub', text: '–' }); }
function geneLink(id, symbol) {
  const c = candById.get(id);
  const label = symbol || (c && c.symbol) || (geneById.get(id) || {}).symbol || id;
  if (!c) return el('span', { text: label });
  return el('a', { href: '#/gene/' + id, text: label, onclick: function (e) { e.stopPropagation(); } });
}
function regionLink(id, label) {
  return el('a', { href: '#/region/' + encodeURIComponent(id), text: label || id, onclick: function (e) { e.stopPropagation(); } });
}
function select(options, value, onchange, label) {
  const s = el('select', { 'aria-label': label || null });
  for (const o of options) {
    const v = Array.isArray(o) ? o[0] : o, l = Array.isArray(o) ? o[1] : o;
    const op = el('option', { value: v, text: l });
    if (String(v) === String(value)) op.selected = true;
    s.appendChild(op);
  }
  s.value = value;
  s.addEventListener('change', function () { onchange(s.value); });
  return s;
}
function labeled(text, control) { return el('label', null, text, control); }
function checkbox(text, checked, onchange) {
  const c = el('input', { type: 'checkbox' });
  c.checked = !!checked;
  c.addEventListener('change', function () { onchange(c.checked); });
  return el('label', { class: 'chk' }, c, text);
}
const VERIF = {
  confirmed: ['good', '✓', 'confirmed'], corrected: ['warning', '✎', 'corrected by checker'],
  unsupported: ['critical', '✕', 'unsupported: not counted'], not_checkable: ['serious', '?', 'not checkable: not counted'],
  unverified: ['serious', '?', 'unverified: not counted'], not_applicable: ['neutral', 'db', 'database row (not checked)'],
};
function verifBadge(v) {
  const s = VERIF[v] || ['neutral', '?', human(v)];
  return el('span', { class: 'badge' }, el('i', { class: s[0], text: s[1] }), s[2]);
}
const TRACT_RANK = { clinical_precedent: 3, direct_evidence: 2, indirect_or_predicted: 1, none: 0, not_assessed: -1 };
const TRACT_SHORT = { clinical_precedent: 'clinical', direct_evidence: 'direct', indirect_or_predicted: 'indirect', none: 'none', not_assessed: 'n/a' };
function tractCell(tier, category) {
  const r = TRACT_RANK[tier];
  if (r == null || r < 0) return el('span', { class: 'sub', text: 'n/a' });
  const pips = el('span', { class: 'pips' });
  for (let i = 1; i <= 3; i++) pips.appendChild(el('span', { class: i <= r ? 'on' : null }));
  const n = el('span', { class: 'nw' }, pips, TRACT_SHORT[tier]);
  hover(n, function () { return tipBox(human(tier), [['Strongest true bucket', human(category)]], 'For any disease and any direction of effect.'); });
  return n;
}

/** Sortable, paged table. cols: {key,label,num,render,val,group,tip,nosort}. */
function dataTable(opts) {
  const st = { sort: opts.sort || null, dir: opts.dir || 1, page: 0 };
  const size = opts.pageSize || 50;
  const wrap = el('div');
  function val(c, r) { return c.val ? c.val(r) : r[c.key]; }
  function sorted() {
    const rows = opts.rows.slice();
    const c = opts.cols.find(function (x) { return x.key === st.sort; });
    if (!c) return rows;
    rows.sort(function (a, b) {
      const x = val(c, a), y = val(c, b);
      if (x == null && y == null) return 0;
      if (x == null) return 1;
      if (y == null) return -1;
      if (typeof x === 'number' && typeof y === 'number') return (x - y) * st.dir;
      return String(x).localeCompare(String(y)) * st.dir;
    });
    return rows;
  }
  function render() {
    clear(wrap);
    const rows = sorted();
    const pages = Math.max(1, Math.ceil(rows.length / size));
    if (st.page >= pages) st.page = pages - 1;
    const thead = el('thead');
    if (opts.cols.some(function (c) { return c.group; })) {
      const tr = el('tr');
      let i = 0;
      while (i < opts.cols.length) {
        const g = opts.cols[i].group || '';
        let j = i;
        while (j < opts.cols.length && (opts.cols[j].group || '') === g) j++;
        tr.appendChild(el('th', { class: 'grp' + (i ? ' gs' : ''), colspan: j - i, text: g }));
        i = j;
      }
      thead.appendChild(tr);
    }
    const hr = el('tr', { class: thead.firstChild ? 'h2' : null });
    opts.cols.forEach(function (c, i) {
      const first = i > 0 && (c.group || '') !== (opts.cols[i - 1].group || '');
      const th = el('th', { class: (c.num ? 'num ' : '') + (c.nosort ? '' : 'sortable ') + (first ? 'gs' : ''), scope: 'col' },
        c.tip ? T(c.tip, c.label) : c.label, st.sort === c.key ? (st.dir > 0 ? ' ▲' : ' ▼') : '');
      if (!c.nosort) th.addEventListener('click', function () {
        if (st.sort === c.key) st.dir = -st.dir; else { st.sort = c.key; st.dir = c.num ? -1 : 1; }
        st.page = 0; render();
      });
      hr.appendChild(th);
    });
    thead.appendChild(hr);
    const tbody = el('tbody');
    rows.slice(st.page * size, (st.page + 1) * size).forEach(function (r) {
      const tr = el('tr', { class: opts.onRow ? 'click' : null });
      if (opts.onRow) tr.addEventListener('click', function () { opts.onRow(r); });
      opts.cols.forEach(function (c, i) {
        const first = i > 0 && (c.group || '') !== (opts.cols[i - 1].group || '');
        let v = c.render ? c.render(r) : r[c.key];
        if (v == null) v = '–';
        else if (typeof v === 'number') v = c.digits != null ? fmtNum(v, c.digits) : fmtInt(v);
        else if (typeof v === 'boolean') v = yesno(v);
        tr.appendChild(el('td', { class: (c.num ? 'num ' : '') + (first ? 'gs' : '') }, v));
      });
      tbody.appendChild(tr);
    });
    if (!rows.length) tbody.appendChild(el('tr', null, el('td', { colspan: opts.cols.length, class: 'sub', text: 'No rows match.' })));
    wrap.appendChild(el('div', { class: 'scroll' }, el('table', { class: 'dt' }, thead, tbody)));
    if (rows.length > size) {
      wrap.appendChild(el('div', { class: 'pager' },
        el('button', { text: '‹ Prev', onclick: function () { if (st.page > 0) { st.page--; render(); } } }),
        'Page ' + (st.page + 1) + ' of ' + pages + ' · ' + fmtInt(rows.length) + ' rows',
        el('button', { text: 'Next ›', onclick: function () { if (st.page < pages - 1) { st.page++; render(); } } })));
    } else wrap.appendChild(el('div', { class: 'pager small', text: fmtInt(rows.length) + ' rows' }));
  }
  render();
  return wrap;
}

/** A chart card with title, subtitle, optional legend and a table-view toggle. */
function chartCard(title, sub, body, legend, tableFn) {
  const tableHolder = el('div');
  let open = false;
  const btn = tableFn ? el('button', { text: 'Show as table', onclick: function () {
    open = !open; clear(tableHolder);
    if (open) tableHolder.appendChild(tableFn());
    btn.textContent = open ? 'Hide table' : 'Show as table';
  } }) : null;
  return el('div', { class: 'card' },
    el('div', { class: 'head' }, el('div', null, el('h2', { text: title }), sub ? el('div', { class: 'sub', text: sub }) : null), btn),
    legend, body, tableHolder);
}

// ---------------------------------------------------------------- marks
function mark(cls, x, y, r) {
  r = r || 4.5;
  const ring = { stroke: 'var(--surface)', 'stroke-width': 1.5 };
  if (cls === 'susie') return sv('circle', Object.assign({ cx: x, cy: y, r: r, fill: 'var(--s1)' }, ring));
  if (cls === 'pics_ss') return sv('rect', Object.assign({ x: x - r, y: y - r, width: 2 * r, height: 2 * r, fill: 'var(--s3)' }, ring));
  if (cls === 'pics_top') {
    const h = r * 1.25;
    return sv('path', Object.assign({ d: 'M' + x + ' ' + (y - h) + 'L' + (x + h) + ' ' + (y + h * 0.8) + 'L' + (x - h) + ' ' + (y + h * 0.8) + 'Z', fill: 'var(--s2)' }, ring));
  }
  if (cls === 'raw') return sv('circle', { cx: x, cy: y, r: r - 0.5, fill: 'var(--surface)', stroke: 'var(--ink2)', 'stroke-width': 1.5 });
  const d = r - 1;
  return sv('path', { d: 'M' + (x - d) + ' ' + (y - d) + 'L' + (x + d) + ' ' + (y + d) + 'M' + (x - d) + ' ' + (y + d) + 'L' + (x + d) + ' ' + (y - d), stroke: 'var(--ink2)', 'stroke-width': 1.5, fill: 'none' });
}
function classLegend(hidden, onToggle) {
  const lg = el('div', { class: 'legend' });
  CLASSES.forEach(function (c) {
    const s = sv('svg', { width: 14, height: 14, 'aria-hidden': 'true' }, mark(c[0], 7, 7, 4.5));
    const b = el('button', { class: 'item' + (hidden && hidden.has(c[0]) ? ' off' : ''), type: 'button' }, s, c[1]);
    if (onToggle) b.addEventListener('click', function () { onToggle(c[0]); });
    lg.appendChild(b);
  });
  return lg;
}
const Y_TICKS = [10, 20, 50, 100, 200, 500, 1000, 2000];
const GWS = 7.30103;
function logY(v, top, bottom, lo, hi) {
  const t = (Math.log10(Math.max(v, lo)) - Math.log10(lo)) / (Math.log10(hi) - Math.log10(lo));
  return bottom - Math.min(1, t) * (bottom - top);
}
function yAxis(g, x0, x1, top, bottom, lo, hi) {
  for (const t of Y_TICKS) {
    if (t > hi) continue;
    const y = logY(t, top, bottom, lo, hi);
    g.appendChild(sv('line', { class: 'grid', x1: x0, x2: x1, y1: y, y2: y }));
    g.appendChild(sv('text', { x: x0 - 6, y: y + 4, 'text-anchor': 'end', text: String(t) }));
  }
  const yr = logY(GWS, top, bottom, lo, hi);
  g.appendChild(sv('line', { class: 'ref', x1: x0, x2: x1, y1: yr, y2: yr }));
  g.appendChild(sv('text', { x: x1 - 4, y: yr - 4, 'text-anchor': 'end', text: 'genome-wide significance, p = 5e-8 (7.3)' }));
  g.appendChild(sv('line', { class: 'axis', x1: x0, x2: x1, y1: bottom, y2: bottom }));
  g.appendChild(sv('text', { x: 12, y: (top + bottom) / 2, transform: 'rotate(-90 12 ' + ((top + bottom) / 2) + ')', 'text-anchor': 'middle', text: 'Strength of association: −log10(p), log scale' }));
}
function topGeneOfRegion(rid) {
  const rows = (glByRegion.get(rid) || []).filter(function (g) { return g.is_top_gene; });
  return rows.length ? rows.map(function (g) { return g.symbol; }).join('/') : null;
}
function locusTip(l) {
  const r = l.region_id ? regionById.get(l.region_id) : null;
  return tipBox('Locus ' + l.locus_id, [
    ['−log10(p)', fmtP(l.p)],
    l.p_from ? ['p-value from', l.p_from] : null,
    ['Fine-mapping', CLASS_LABEL[l.cls]],
    ['Signals / study IDs', l.n_signals + ' / ' + l.n_studies],
    l.shoulder_of ? ['Probable shoulder of', l.shoulder_of] : null,
    r ? ['Region', r.region_id + (r.n_loci > 1 ? ' (' + r.n_loci + ' loci)' : '')] : null,
    r ? ['Top L2G gene in region', topGeneOfRegion(r.region_id) || 'none scored'] : null,
  ], 'Click to open the region. Study IDs are not replication.');
}

// ---------------------------------------------------------------- view: overview
function countBy(rows, f) {
  const m = {};
  for (const r of rows) { const k = typeof f === 'function' ? f(r) : r[f]; m[k] = (m[k] || 0) + 1; }
  return m;
}
function barList(pairs) {
  const max = Math.max.apply(null, pairs.map(function (p) { return p[1]; }).concat([1]));
  const g = el('div', { class: 'bars' });
  pairs.forEach(function (p) {
    g.appendChild(el('div', null, p[2] || p[0]));
    g.appendChild(el('div', null, el('div', { class: 'bar', style: { width: (p[1] / max * 100) + '%' } })));
    g.appendChild(el('div', { class: 'v', text: fmtInt(p[1]) }));
  });
  return g;
}
function viewOverview(root) {
  root.appendChild(el('h1', { text: 'Androgenetic alopecia target discovery' }));
  root.appendChild(el('div', { class: 'sub', text: 'Milestone 1: candidate druggable genes from public human genetics. Open Targets ' + D.meta.open_targets_release + ', ' + D.meta.build + ', Ensembl ' + D.meta.ensembl_release + '.' }));
  const miss = D.meta.missing || [];
  if (miss.length) root.appendChild(el('div', { class: 'note warn' }, el('b', { text: 'Some inputs were not found when this file was built: ' }),
    miss.map(function (m) { return m.path + ' (affects ' + m.views + ')'; }).join('; ') + '.'));
  if ((D.meta.axes_not_built || []).length) root.appendChild(el('div', { class: 'note warn', text: 'Axes not built in the candidate table: ' + D.meta.axes_not_built.join(', ') }));

  root.appendChild(el('div', { class: 'note warn' },
    el('p', null, el('b', { text: 'No replication cohort. ' }), 'Every large dataset here is the same UK Biobank men. When several studies agree, that is a check that the files were parsed consistently. It is never ', T('replication', 'replication'), '.'),
    el('p', null, el('b', { text: 'Locus counts are a convention. ' }), 'The number of loci depends on the merging distance chosen (see ', el('a', { href: '#/data', text: 'window sensitivity' }), '). Do not quote any count below as "the number of baldness loci".'),
    el('p', null, el('b', { text: 'Two axes, never one score. ' }), 'Genetic evidence (who goes bald) and regrowth evidence (does changing the gene change hair) are shown side by side and never combined.')));

  const stages = [];
  function stage(n, label, detail, href) { stages.push({ n: n, label: label, detail: detail, href: href }); }
  if (D.sources) stage(fmtInt(D.sources.length), 'Sources', fmtInt(D.sources.reduce(function (a, s) { return a + s.n_files; }, 0)) + ' files, ' + fmtBytes(D.sources.reduce(function (a, s) { return a + s.bytes; }, 0)) + ', checksummed', '#/data');
  else stage('?', 'Sources', 'manifest not found', '#/data');
  const norm = D.normalization || {};
  const yap = norm.yap2018;
  stage(yap ? (yap.rows_written / 1e6).toFixed(1) + 'M' : '?', 'Normalized variants', yap ? 'Yap 2018 rows on GRCh38; ' + Object.keys(norm).length + ' normalized datasets' : 'Yap 2018 not normalized yet', '#/data');
  if (SIGNALS) { const c = countBy(SIGNALS, 'source'); stage(fmtInt(SIGNALS.length), 'Signals', fmtInt(c.opentargets_credible_set || 0) + ' credible sets + ' + fmtInt(c.yap_raw_clump || 0) + ' raw clumps', '#/map'); }
  else stage('?', 'Signals', 'not built', '#/map');
  if (LOCI) stage(fmtInt(LOCI.length), 'Loci', fmtInt(LOCI.filter(function (l) { return l.raw_only; }).length) + ' raw-only, of which ' + fmtInt(LOCI.filter(function (l) { return l.shoulder_of; }).length) + ' flagged shoulders', '#/map');
  else stage('?', 'Loci', 'not built', '#/map');
  if (REGIONS) stage(fmtInt(REGIONS.length), 'Regions', fmtInt(REGIONS.filter(function (r) { return r.is_wide; }).length) + ' wide, ' + fmtInt(REGIONS.filter(function (r) { return r.is_chrom_x; }).length) + ' on chrX, ' + fmtInt(REGIONS.filter(function (r) { return r.raw_only; }).length) + ' raw-only', '#/region');
  else stage('?', 'Regions', 'not built', '#/region');
  if (CAND) {
    const g = CAND.filter(function (c) { return c.has_genetic_evidence; }).length;
    const r = CAND.filter(function (c) { return c.has_regrowth_evidence; }).length;
    stage(fmtInt(g) + ' | ' + fmtInt(r), 'Gene evidence', 'genes with genetic evidence | genes with counted regrowth evidence (separate axes)', '#/candidates');
    stage(fmtInt(CAND.length), 'Candidates', 'genes with evidence on either axis', '#/candidates');
  } else { stage('?', 'Gene evidence', 'not built', '#/candidates'); stage('?', 'Candidates', 'not built', '#/candidates'); }
  const flow = el('div', { class: 'flow' });
  stages.forEach(function (s, i) {
    if (i) flow.appendChild(el('div', { class: 'arrow', 'aria-hidden': 'true', text: '→' }));
    flow.appendChild(el('a', { class: 'stage', href: s.href }, el('div', { class: 'n', text: s.n }), el('div', { class: 'l', text: s.label }), el('div', { class: 'sub small', text: s.detail })));
  });
  root.appendChild(el('div', { class: 'card' }, el('h2', { text: 'The pipeline, with the counts in this build' }), el('div', { class: 'sub', text: 'Each box is a step; click one to open its view.' }), el('div', { style: { height: '8px' } }), flow));
  root.appendChild(note(
    ['Raw files are normalized to one genome build, turned into ', T('signal', 'signals'), ', merged by distance into ', T('locus', 'loci'), ', grouped into ', T('region', 'regions'), ', and then genes are attached with a ', T('genetic tier', 'genetic tier'), ' and, separately, ', T('regrowth axis', 'regrowth evidence'), '.'],
    'The numbers shrink from left to right because of merging rules, not because evidence was tested and rejected. A gene in the last box is a candidate for a closer look, not a validated target.'));

  if (CAND) {
    const cols = el('div', { class: 'cols' });
    const gt = countBy(CAND.filter(function (c) { return c.genetic_tier; }), 'genetic_tier');
    cols.appendChild(el('div', { class: 'card axis-g' }, el('h2', null, 'Genetic axis: genes by ', T('genetic tier', 'tier')), el('div', { class: 'sub', text: 'G1 strongest gene assignment, G4 proximity only' }),
      barList(['G1', 'G2', 'G3', 'G4'].map(function (k) { return [k, gt[k] || 0]; }))));
    const rt = countBy(CAND.filter(function (c) { return c.regrowth_best_tier; }), 'regrowth_best_tier');
    const lt = countBy(CAND.filter(function (c) { return c.regrowth_best_literature_tier; }), 'regrowth_best_literature_tier');
    cols.appendChild(el('div', { class: 'card axis-r' }, el('h2', null, 'Regrowth axis: genes by best ', T('regrowth tier', 'tier')), el('div', { class: 'sub', text: 'All counted evidence, then curated literature only' }),
      barList(['R1', 'R2', 'R3', 'R4'].map(function (k) { return [k, rt[k] || 0, k + ' (all)']; })),
      el('div', { style: { height: '8px' } }),
      barList(['R1', 'R2', 'R3', 'R4'].map(function (k) { return [k, lt[k] || 0, k + ' (literature)']; }))));
    const q = countBy(CAND, 'evidence_quadrant'), qs = countBy(CAND, 'evidence_quadrant_strict');
    cols.appendChild(el('div', { class: 'card' }, el('h2', null, 'Candidates by ', T('evidence quadrant', 'quadrant')), el('div', { class: 'sub', text: 'Inclusive rule, then strict rule' }),
      barList(Object.keys(q).sort().map(function (k) { return [k, q[k]]; })),
      el('div', { style: { height: '8px' } }),
      barList(Object.keys(qs).sort().map(function (k) { return [k, qs[k], k + ' (strict)']; }))));
    root.appendChild(cols);
    root.appendChild(note('How many candidate genes fall in each tier of each axis, and in each quadrant.',
      'Tiers describe the kind of evidence, not its strength for drug discovery. Most G1 genes have no regrowth evidence at all, and the R3 bar is mostly mouse database terms (compare the literature-only bars).'));
  }
}

// ---------------------------------------------------------------- view: genome map
const MAP = { chrom: 'all', hidden: new Set() };
function viewMap(root) {
  root.appendChild(el('h1', { text: 'Genome map' }));
  if (!LOCI) { root.appendChild(missingBox('the locus table (data/loci/loci.parquet).', 'Run the loci stage, then rebuild the dashboard.')); return; }
  const chroms = D.meta.map_chroms.filter(function (c) { return D.chrom_len && D.chrom_len[c]; });
  const holder = el('div');
  const legendHolder = el('div');
  function redraw() {
    clear(legendHolder).appendChild(classLegend(MAP.hidden, function (c) { if (MAP.hidden.has(c)) MAP.hidden.delete(c); else MAP.hidden.add(c); redraw(); }));
    drawMap(holder, chroms);
  }
  root.appendChild(el('div', { class: 'filters' },
    labeled('Chromosome ', select([['all', 'Whole genome']].concat(chroms.map(function (c) { return [c, 'chr' + c]; })), MAP.chrom, function (v) { MAP.chrom = v; redraw(); }, 'Chromosome'))));
  root.appendChild(chartCard('Associated loci along the genome',
    'One mark per locus (' + fmtInt(LOCI.length) + '). Grey skyline: strongest Yap 2018 association per 500 kb. Click a mark to open its region; click a legend entry to hide that class.',
    holder, legendHolder, function () { return regionTable(); }));
  root.appendChild(note(
    ['Where in the genome baldness-associated ', T('locus', 'loci'), ' sit and how strong each is, as ', T('-log10(p)', '−log10(p)'), ' on a log scale (the axis runs from 5 to about 2,000, so equal distances are equal ratios). Shape and colour give the best ', T('fine-mapping confidence', 'fine-mapping'), ' available; hollow marks are ', T('raw-only', 'raw-only'), ' and a cross is a flagged ', T('shoulder', 'shoulder'), '.'],
    ['Height is statistical strength in one cohort, not effect size and not target quality. Loci without a raw-scan p-value are placed using a credible-set p-value that may come from a different study with a different trait coding (the tooltip says which); loci with no p-value at all sit in the strip under the axis. Neighbouring marks may be one association counted several times, above all on chrX. The count of marks depends on the merging window.']));
  const xz = el('div');
  root.appendChild(chartCard('Zoom: the chrX androgen receptor block (61–71 Mb)',
    'Grey bars: strongest Yap 2018 association per 20 kb. Marks: loci. Shaded: the 62–70 Mb block reported as one region.',
    xz, classLegend(null, null), function () { return arLociTable(); }));
  root.appendChild(note(
    ['Why 18 loci around the androgen receptor are treated as one ', T('chrx ar block', 'region'), '. Association stays far above the significance line across megabases, and the loci that distance-based merging produces are a chain of pieces of that one plateau.'],
    ['It does not show that there is only one causal variant or one causal gene here: there may be several, but this data cannot separate them. Genes labelled along the bottom are those with an ', T('l2g', 'L2G'), ' score in the block; none of AR\'s neighbours should be read as an independent finding. chrX effect sizes are on a different scale from the autosomes and are lower confidence.']));
  redraw();
  drawXZoom(xz);
  onResize = function () { drawMap(holder, chroms); drawXZoom(xz); };
}
function regionTable() {
  if (!REGIONS) return missingBox('the region table.');
  return dataTable({
    rows: REGIONS, sort: 'max_neglog10_p', dir: -1, pageSize: 25,
    onRow: function (r) { location.hash = '#/region/' + encodeURIComponent(r.region_id); },
    cols: [
      { key: 'region_id', label: 'Region', render: function (r) { return regionLink(r.region_id); } },
      { key: 'chrom', label: 'Chr', val: function (r) { return r.chrom === 'X' ? 23 : Number(r.chrom); }, render: function (r) { return r.chrom; } },
      { key: 'start', label: 'Start', num: true, render: function (r) { return fmtPos(r.start); } },
      { key: 'max_neglog10_p', label: '−log10(p)', num: true, digits: 1, tip: '-log10(p)' },
      { key: 'top', label: 'Top L2G gene', val: function (r) { return topGeneOfRegion(r.region_id); }, render: function (r) { return topGeneOfRegion(r.region_id); } },
      { key: 'n_loci', label: 'Loci', num: true }, { key: 'n_signals', label: 'Signals', num: true },
      { key: 'n_studies', label: 'Study IDs', num: true },
      { key: 'best_confidence', label: 'Best fine-mapping', num: true, tip: 'fine-mapping confidence' },
      { key: 'raw_only', label: 'Raw-only', tip: 'raw-only' }, { key: 'is_wide', label: 'Wide', tip: 'wide region' },
    ],
  });
}
function arLociTable() {
  const z = D.xzoom || { start: 61e6, end: 71e6 };
  const rows = LOCI.filter(function (l) { return l.chrom === 'X' && l.lead_max >= z.start && l.lead_min <= z.end; });
  return dataTable({ rows: rows, sort: 'lead_min', dir: 1, pageSize: 40, cols: [
    { key: 'locus_id', label: 'Locus' }, { key: 'lead_min', label: 'Lead from', num: true, render: function (l) { return fmtPos(l.lead_min); } },
    { key: 'lead_max', label: 'Lead to', num: true, render: function (l) { return fmtPos(l.lead_max); } },
    { key: 'p', label: '−log10(p)', num: true, digits: 1 }, { key: 'cls', label: 'Class', render: function (l) { return CLASS_LABEL[l.cls]; } },
    { key: 'n_signals', label: 'Signals', num: true }, { key: 'shoulder_of', label: 'Shoulder of' },
    { key: 'region_id', label: 'Region', render: function (l) { return l.region_id ? regionLink(l.region_id) : null; } },
  ] });
}
function nearest(pts, x, y, maxd) {
  let best = null, bd = maxd * maxd;
  for (const p of pts) { const d = (p.x - x) * (p.x - x) + (p.y - y) * (p.y - y); if (d <= bd) { bd = d; best = p; } }
  return best;
}
function attachNearest(svg, pts, ring) {
  function at(e) {
    const r = svg.getBoundingClientRect();
    return nearest(pts, e.clientX - r.left, e.clientY - r.top, 18);
  }
  svg.addEventListener('pointermove', function (e) {
    const p = at(e);
    if (!p) { hideTip(); ring.setAttribute('visibility', 'hidden'); svg.style.cursor = 'default'; return; }
    ring.setAttribute('cx', p.x); ring.setAttribute('cy', p.y); ring.setAttribute('visibility', 'visible');
    svg.style.cursor = 'pointer';
    showTip(e, locusTip(p.l));
  });
  svg.addEventListener('pointerleave', function () { hideTip(); ring.setAttribute('visibility', 'hidden'); });
  svg.addEventListener('click', function (e) { const p = at(e); if (p && p.l.region_id) location.hash = '#/region/' + encodeURIComponent(p.l.region_id); });
}
function placeLabels(g, items, x0, x1, top) {
  const boxes = [];
  for (const it of items) {
    const w = it.text.length * 6.4 + 4;
    let x = it.x + 7, y = it.y - 7;
    if (x + w > x1) x = it.x - 7 - w;
    if (y < top + 10) y = it.y + 14;
    const b = [x, y - 10, x + w, y + 2];
    if (x < x0 || boxes.some(function (o) { return !(b[2] < o[0] || b[0] > o[2] || b[3] < o[1] || b[1] > o[3]); })) continue;
    boxes.push(b);
    g.appendChild(sv('text', { class: 'lab', x: x, y: y, text: it.text }));
  }
}
function drawMap(holder, chroms) {
  clear(holder);
  const W = Math.max(720, holder.clientWidth || 1100), H = 400;
  const L = 58, R = 12, TOP = 14, BOT = H - 58, STRIP = BOT + 16, LO = 5, HI = 2500;
  const shown = MAP.chrom === 'all' ? chroms : [MAP.chrom];
  const gap = MAP.chrom === 'all' ? 12e6 : 0;
  const off = {}; let total = 0;
  for (const c of shown) { off[c] = total; total += D.chrom_len[c] + gap; }
  total -= gap;
  function X(c, pos) { return L + (off[c] + pos) / total * (W - L - R); }
  const svg = sv('svg', { width: W, height: H, role: 'img', 'aria-label': 'Manhattan-style plot of associated loci. Use the table view for the values.' });
  shown.forEach(function (c, i) {
    const xa = X(c, 0), xb = X(c, D.chrom_len[c]);
    if (i % 2 === 1) svg.appendChild(sv('rect', { x: xa, y: TOP, width: xb - xa, height: STRIP + 8 - TOP, fill: 'var(--wash)' }));
    const t = sv('text', { x: (xa + xb) / 2, y: H - 22, 'text-anchor': 'middle', text: (MAP.chrom === 'all' ? '' : 'chr') + c, style: { cursor: 'pointer' } });
    t.addEventListener('click', function (e) { e.stopPropagation(); MAP.chrom = MAP.chrom === 'all' ? c : 'all'; route(); });
    svg.appendChild(t);
  });
  svg.appendChild(sv('text', { x: (L + W - R) / 2, y: H - 6, 'text-anchor': 'middle', text: MAP.chrom === 'all' ? 'Chromosome (position along each, GRCh38). Click a number to zoom.' : 'Position on chr' + MAP.chrom + ' (GRCh38), 0 to ' + fmtPos(D.chrom_len[MAP.chrom]) + '. Click the label to zoom out.' }));
  yAxis(svg, L, W - R, TOP, BOT, LO, HI);
  svg.appendChild(sv('text', { x: L - 6, y: STRIP + 4, 'text-anchor': 'end', text: 'no p' }));
  if (D.skyline) {
    let d = '';
    for (const c of shown) for (const b of D.skyline.bins[c] || []) {
      if (b[1] < LO) continue;
      const x = X(c, (b[0] + 0.5) * D.skyline.bin_bp);
      d += 'M' + x.toFixed(1) + ' ' + BOT + 'V' + logY(b[1], TOP, BOT, LO, HI).toFixed(1);
    }
    svg.appendChild(sv('path', { class: 'sky', d: d, fill: 'none' }));
  } else svg.appendChild(sv('text', { x: L + 6, y: TOP + 12, text: 'Skyline not available: normalized Yap 2018 table not found at build time.' }));
  const pts = [];
  const order = { shoulder: 0, raw: 1, pics_top: 2, pics_ss: 3, susie: 4 };
  const draw = LOCI.filter(function (l) { return off[l.chrom] != null && !MAP.hidden.has(l.cls); })
    .sort(function (a, b) { return order[a.cls] - order[b.cls]; });
  for (const l of draw) {
    const x = X(l.chrom, l.mid), y = l.p == null ? STRIP : logY(l.p, TOP, BOT, LO, HI);
    svg.appendChild(mark(l.cls, x, y, 4.5));
    pts.push({ x: x, y: y, l: l });
  }
  const seen = new Set(), labels = [];
  pts.slice().sort(function (a, b) { return (b.l.p || 0) - (a.l.p || 0); }).forEach(function (p) {
    if (labels.length >= 16 || p.l.p == null || !p.l.region_id || seen.has(p.l.region_id)) return;
    seen.add(p.l.region_id);
    labels.push({ x: p.x, y: p.y, text: topGeneOfRegion(p.l.region_id) || p.l.locus_id });
  });
  placeLabels(svg, labels, L, W - R, TOP);
  const ring = sv('circle', { r: 9, fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1.5, visibility: 'hidden' });
  svg.appendChild(ring);
  attachNearest(svg, pts, ring);
  holder.appendChild(svg);
  holder.appendChild(el('div', { class: 'sub small', text: 'Labels name the top L2G gene of the ' + labels.length + ' strongest regions in view (a model prediction, not a proven causal gene). ' + fmtInt(draw.filter(function (l) { return l.p == null; }).length) + ' loci in view have no p-value on file and sit in the "no p" strip.' }));
}
function drawXZoom(holder) {
  clear(holder);
  const z = D.xzoom || { chrom: 'X', start: 61e6, end: 71e6, bins: null, bin_bp: 20000 };
  const W = Math.max(720, holder.clientWidth || 1100), H = 360;
  const L = 58, R = 12, TOP = 14, BOT = H - 92, LO = 5, HI = 2500;
  function X(pos) { return L + (pos - z.start) / (z.end - z.start) * (W - L - R); }
  const svg = sv('svg', { width: W, height: H, role: 'img', 'aria-label': 'Zoom on chrX 61 to 71 megabases around the androgen receptor. Use the table view for the loci.' });
  const blockRegion = REGIONS ? REGIONS.find(function (r) { return r.manual_block; }) : null;
  const bs = 62e6, be = 70e6;
  svg.appendChild(sv('rect', { x: X(bs), y: TOP, width: X(be) - X(bs), height: BOT - TOP, fill: 'var(--wash)' }));
  svg.appendChild(sv('text', { class: 'lab', x: X(bs) + 6, y: TOP + 12, text: blockRegion ? 'AR block: ' + blockRegion.n_loci + ' loci, ' + blockRegion.n_signals + ' signals, reported as one region' : 'AR block 62–70 Mb' }));
  yAxis(svg, L, W - R, TOP, BOT, LO, HI);
  for (let mb = 61; mb <= 71; mb++) {
    svg.appendChild(sv('text', { x: X(mb * 1e6), y: BOT + 14, 'text-anchor': 'middle', text: String(mb) }));
  }
  svg.appendChild(sv('text', { x: (L + W - R) / 2, y: H - 6, 'text-anchor': 'middle', text: 'Position on chrX, Mb (GRCh38)' }));
  if (z.bins) {
    let d = '';
    for (const b of z.bins) {
      if (b[1] < LO) continue;
      d += 'M' + X((b[0] + 0.5) * z.bin_bp).toFixed(1) + ' ' + BOT + 'V' + logY(b[1], TOP, BOT, LO, HI).toFixed(1);
    }
    svg.appendChild(sv('path', { class: 'sky', d: d, fill: 'none', style: { 'stroke-width': '1.5' } }));
  } else svg.appendChild(sv('text', { x: L + 6, y: TOP + 28, text: 'Backdrop not available: normalized Yap 2018 table not found at build time.' }));
  const pts = [];
  for (const l of LOCI) {
    if (l.chrom !== z.chrom || l.lead_max < z.start || l.lead_min > z.end || l.p == null) continue;
    const y = logY(l.p, TOP, BOT, LO, HI);
    if (l.lead_max > l.lead_min) svg.appendChild(sv('line', { x1: X(l.lead_min), x2: X(l.lead_max), y1: y, y2: y, stroke: 'var(--ink2)', 'stroke-width': 2 }));
    const x = X(l.mid);
    svg.appendChild(mark(l.cls, x, y, 4.5));
    pts.push({ x: x, y: y, l: l });
  }
  // Gene track: genes with an L2G score in regions overlapping the window.
  const scored = new Map();
  if (REGIONS) for (const r of REGIONS) {
    if (r.chrom !== z.chrom || r.end < z.start || r.start > z.end) continue;
    for (const g of glByRegion.get(r.region_id) || []) {
      if (g.best_l2g == null) continue;
      if (!scored.has(g.gene_id) || scored.get(g.gene_id).best_l2g < g.best_l2g) scored.set(g.gene_id, g);
    }
  }
  const gy = BOT + 34;
  svg.appendChild(sv('text', { x: L - 6, y: gy + 4, 'text-anchor': 'end', text: 'genes' }));
  const labs = [];
  Array.from(scored.values()).sort(function (a, b) { return b.best_l2g - a.best_l2g; }).forEach(function (g) {
    const ge = geneById.get(g.gene_id);
    if (!ge || ge.tss < z.start || ge.tss > z.end) return;
    const x = X(ge.tss);
    const t = sv('line', { x1: x, x2: x, y1: gy - 6, y2: gy + 6, stroke: 'var(--ink)', 'stroke-width': 2 });
    svg.appendChild(t);
    labs.push({ x: x, y: gy + 26, text: g.symbol + ' ' + fmtNum(g.best_l2g, 2) });
  });
  const boxes = [];
  for (const it of labs) {
    const w = it.text.length * 6.2 + 4;
    let row = 0;
    while (row < 2 && boxes.some(function (o) { return o[2] === row && !(it.x + w / 2 < o[0] || it.x - w / 2 > o[1]); })) row++;
    if (row >= 2) continue;
    boxes.push([it.x - w / 2, it.x + w / 2, row]);
    svg.appendChild(sv('text', { class: 'lab', x: it.x, y: gy + 20 + row * 13, 'text-anchor': 'middle', text: it.text }));
  }
  const ring = sv('circle', { r: 9, fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1.5, visibility: 'hidden' });
  svg.appendChild(ring);
  attachNearest(svg, pts, ring);
  holder.appendChild(svg);
  holder.appendChild(el('div', { class: 'sub small' }, 'Gene ticks mark the start site of genes with an L2G score here; the number is the best L2G. Labels that would overlap are left out (see the region page for all). ',
    blockRegion ? regionLink(blockRegion.region_id, 'Open the AR block region') : null));
}

// ---------------------------------------------------------------- view: region detail
function studyLabel(id) {
  const s = studyById.get(id);
  if (!s) return id;
  return id + (s.first_author ? ' · ' + s.first_author + (s.publication_date ? ' ' + String(s.publication_date).slice(0, 4) : '') : '');
}
function viewRegion(root, id) {
  if (!id) {
    root.appendChild(el('h1', { text: 'Regions' }));
    root.appendChild(note(['Every ', T('region', 'region'), ': a locus plus any flagged shoulders, or the hand-defined chrX AR block. Click a row for its signals and genes.'],
      'A region is a reporting unit built from distance rules, not a tested independent association. "Study IDs" counts files, most of which describe the same UK Biobank men.'));
    root.appendChild(el('div', { class: 'card' }, regionTable()));
    return;
  }
  const r = regionById.get(id);
  if (!REGIONS) { root.appendChild(missingBox('the region table (data/evidence/regions.parquet).')); return; }
  if (!r) { root.appendChild(missingBox('no region with id ' + id + ' in this build.')); return; }
  root.appendChild(el('div', { class: 'small' }, el('a', { href: '#/region', text: '← all regions' })));
  root.appendChild(el('h1', { text: 'Region ' + r.region_id }));
  const chips = el('div');
  if (r.manual_block) chips.appendChild(chip('chrX AR block', 'Merged by hand: recombination is nearly absent here, so the data cannot separate AR from its neighbours.'));
  if (r.is_wide) chips.appendChild(chip('wide region', 'Lead variants span more than 800 kb; the top gene and the causal gene of a given signal may differ.'));
  if (r.is_chrom_x) chips.appendChild(chip('chrX', 'Lower confidence: published top hits only, no SuSiE fine-mapping, effect sizes on a different scale.'));
  if (r.raw_only) chips.appendChild(chip('raw-only', 'No credible set, so no L2G score; genes are listed by proximity only.'));
  root.appendChild(chips);
  const sigs = [];
  for (const lid of r.locus_ids) for (const s of signalsByLocus.get(lid) || []) sigs.push(s);
  root.appendChild(el('dl', { class: 'kv card' },
    el('dt', { text: 'Chromosome and lead span' }), el('dd', { text: 'chr' + r.chrom + ' ' + fmtInt(r.start) + '–' + fmtInt(r.end) + ' (' + fmtInt(r.lead_span) + ' bp)' }),
    el('dt', null, 'Strongest association, ', T('-log10(p)', '−log10(p)')), el('dd', { text: fmtP(r.max_neglog10_p) }),
    el('dt', { text: 'Loci / signals / study IDs' }), el('dd', { text: r.n_loci + ' / ' + r.n_signals + ' / ' + r.n_studies + ' (study IDs are not replication)' }),
    el('dt', null, 'Best ', T('fine-mapping confidence', 'fine-mapping confidence')), el('dd', { text: r.best_confidence == null ? 'none (raw-only)' : String(r.best_confidence) }),
    el('dt', { text: 'Member loci' }), el('dd', { text: r.locus_ids.join(', ') })));

  const glRows = (glByRegion.get(id) || []).slice().sort(function (a, b) { return (b.best_l2g == null ? -1 : b.best_l2g) - (a.best_l2g == null ? -1 : a.best_l2g); });
  const track = el('div');
  root.appendChild(chartCard('Signals by study, and genes in the window',
    'Each row is one study ID. A line is the extent of a signal\'s variants, the mark is its lead variant, small ticks are variants with posterior probability ≥ 0.01 (taller = more probable).',
    track, classLegend(null, null), function () { return signalTable(sigs); }));
  drawRegion(track, r, sigs, glRows);
  onResize = function () { drawRegion(track, r, sigs, glRows); };
  root.appendChild(note(
    ['Which studies report a ', T('signal', 'signal'), ' here, how each was fine-mapped (', T('susie', 'SuSiE'), ' or ', T('pics', 'PICS'), ' ', T('credible set', 'credible sets'), ', or a ', T('raw clump', 'raw clump'), '), and which genes lie nearby.'],
    'Rows that line up are the same association seen in overlapping participants, not independent confirmations. A PICS set from a published top hit is built around one reported variant and knows nothing else about the region. A gene being drawn in the window says only that it is nearby.'));

  const l2gRows = glRows.filter(function (g) { return g.best_l2g != null; });
  const bars = el('div');
  root.appendChild(chartCard('Genes by best L2G score in this region',
    l2gRows.length ? 'Longer bar = the model rates the gene as more likely causal for some credible set here. Dashed line: the 0.5 cut used by the tiers.' : 'No gene has an L2G score in this region.',
    bars, null, null));
  drawL2G(bars, l2gRows);
  root.appendChild(note(
    [T('l2g', 'L2G'), ' is Open Targets\' machine-learned 0–1 score that a gene is the causal one for a credible set. A ', T('near-tie', 'near-tie'), ' means another gene is within 0.1.'],
    'L2G was trained on other traits, leans heavily on distance, has no scalp tissue data and never scores non-coding genes. It has no error bars, so small gaps between bars mean nothing, and bars here compare scores from different credible sets.'));
  root.appendChild(el('div', { class: 'card' }, el('h2', { text: 'Genes attached to this region' }), dataTable({
    rows: glRows, pageSize: 40,
    onRow: function (g) { if (candById.has(g.gene_id)) location.hash = '#/gene/' + g.gene_id; },
    cols: [
      { key: 'symbol', label: 'Gene', render: function (g) { return geneLink(g.gene_id, g.symbol); } },
      { key: 'evidence_type', label: 'Evidence', render: function (g) { return human(g.evidence_type); }, tip: 'proximity-only' },
      { key: 'genetic_tier', label: 'Tier here', render: function (g) { return tierBadge(g.genetic_tier); }, tip: 'genetic tier' },
      { key: 'best_l2g', label: 'Best L2G', num: true, digits: 3, tip: 'l2g' },
      { key: 'is_top_gene', label: 'Top gene' },
      { key: 'n_credible_sets', label: 'Cred. sets', num: true, tip: 'credible set' },
      { key: 'n_rank1', label: 'Ranked first in', num: true },
      { key: 'n_publications', label: 'Publications', num: true },
      { key: 'top_competitor_symbol', label: 'Best other gene', render: function (g) { return g.top_competitor_symbol ? g.top_competitor_symbol + ' (' + fmtNum(g.top_competitor_l2g, 2) + ')' : null; } },
      { key: 'l2g_margin', label: 'Margin', num: true, digits: 2 },
      { key: 'is_near_tie', label: 'Near-tie', render: function (g) { return g.is_near_tie ? chip('near-tie') : (g.is_near_tie == null ? null : 'no'); }, tip: 'near-tie' },
      { key: 'tss_distance_bp', label: 'Start site to lead span (bp)', num: true },
    ],
  })));
  root.appendChild(el('div', { class: 'card' }, el('h2', { text: 'Signals and credible sets' }), signalTable(sigs)));
}
function signalTable(sigs) {
  return dataTable({ rows: sigs, sort: 'lead_pos', dir: 1, pageSize: 40, cols: [
    { key: 'study_id', label: 'Study', render: function (s) { return studyLabel(s.study_id); } },
    { key: 'pmid', label: 'PubMed', val: function (s) { return (studyById.get(s.study_id) || {}).pubmed_id; }, render: function (s) {
      const p = (studyById.get(s.study_id) || {}).pubmed_id;
      return p && /^\d+$/.test(p) ? extLink('https://pubmed.ncbi.nlm.nih.gov/' + p + '/', p) : null; } },
    { key: 'lead_variant_id', label: 'Lead variant', render: function (s) { return s.lead_variant_id || (s.chrom + ':' + s.lead_pos); } },
    { key: 'lead_pos', label: 'Position', num: true },
    { key: 'cls', label: 'How found', val: signalClass, render: function (s) { return CLASS_LABEL[signalClass(s)].replace(', isolated', ''); } },
    { key: 'neglog10_p', label: '−log10(p)', num: true, digits: 1, tip: '-log10(p)' },
    { key: 'p_source', label: 'p from', render: function (s) { return human(s.p_source); } },
    { key: 'n_variants', label: 'Variants', num: true },
    { key: 'top', label: 'Top L2G gene', val: function (s) { const t = (l2gBySignal.get(s.si) || [])[0]; return t ? t.l2g_score : null; }, render: function (s) {
      const t = (l2gBySignal.get(s.si) || [])[0];
      if (!t) return s.source === 'yap_raw_clump' ? 'not scored (raw clump)' : 'no L2G rows';
      return el('span', null, geneLink(t.gene_id), ' ' + fmtNum(t.l2g_score, 2));
    } },
    { key: 'qc', label: 'Quality flags', nosort: true, render: function (s) { return s.quality_controls && s.quality_controls.length ? s.quality_controls.join('; ') : null; } },
  ] });
}
function drawRegion(holder, r, sigs, glRows) {
  clear(holder);
  if (!sigs.length) { holder.appendChild(missingBox('no signals found for this region (signal table missing?).')); return; }
  let lo = r.start, hi = r.end;
  for (const s of sigs) { lo = Math.min(lo, s.start, s.lead_pos); hi = Math.max(hi, s.end, s.lead_pos); }
  const scoredIds = new Set(glRows.map(function (g) { return g.gene_id; }));
  for (const gid of scoredIds) { const g = geneById.get(gid); if (g && g.chrom === r.chrom) { lo = Math.min(lo, g.tss); hi = Math.max(hi, g.tss); } }
  const pad = Math.max(50000, (hi - lo) * 0.06);
  lo = Math.max(0, lo - pad); hi += pad;
  const studies = Array.from(new Set(sigs.map(function (s) { return s.study_id; }))).sort();
  const W = Math.max(720, holder.clientWidth || 1100), L = 190, R = 14, LANE = 26, TOP = 22;
  // gene track packing
  const genes = (genesByChrom.get(r.chrom) || []).filter(function (g) { return g.end >= lo && g.start <= hi && (g.biotype === 'protein_coding' || scoredIds.has(g.gene_id)); });
  genes.sort(function (a, b) { return (scoredIds.has(b.gene_id) ? 1 : 0) - (scoredIds.has(a.gene_id) ? 1 : 0) || a.start - b.start; });
  function X(pos) { return L + (pos - lo) / (hi - lo) * (W - L - R); }
  const rowsEnd = [], placed = []; let skipped = 0;
  const MAXROWS = 8;
  for (const g of genes) {
    const x0 = X(Math.max(lo, g.start)), x1 = Math.max(X(Math.min(hi, g.end)), x0 + g.symbol.length * 6.2 + 8);
    let row = -1;
    for (let i = 0; i < MAXROWS; i++) if (!(rowsEnd[i] || []).some(function (o) { return !(x1 + 6 < o[0] || x0 - 6 > o[1]); })) { row = i; break; }
    if (row < 0) { skipped++; continue; }
    (rowsEnd[row] = rowsEnd[row] || []).push([x0, x1]);
    placed.push({ g: g, row: row, x0: x0, x1: X(Math.min(hi, g.end)) });
  }
  const nRows = rowsEnd.length;
  const GT = TOP + studies.length * LANE + 26, H = GT + nRows * 22 + 34;
  const svg = sv('svg', { width: W, height: H, role: 'img', 'aria-label': 'Signals by study and genes in region ' + r.region_id + '. The tables below carry the same values.' });
  // lead span shading
  svg.appendChild(sv('rect', { x: X(r.start), y: TOP - 8, width: Math.max(1, X(r.end) - X(r.start)), height: H - TOP - 22, fill: 'var(--wash)' }));
  svg.appendChild(sv('text', { x: X(r.start), y: 10, text: 'lead span of the region' }));
  studies.forEach(function (sid, i) {
    const y = TOP + i * LANE + LANE / 2;
    svg.appendChild(sv('line', { class: 'grid', x1: L, x2: W - R, y1: y, y2: y }));
    svg.appendChild(sv('text', { class: 'lab', x: L - 8, y: y + 4, 'text-anchor': 'end', text: studyLabel(sid).slice(0, 30) }));
  });
  for (const s of sigs) {
    const y = TOP + studies.indexOf(s.study_id) * LANE + LANE / 2;
    const cls = signalClass(s);
    const col = cls === 'susie' ? 'var(--s1)' : cls === 'pics_ss' ? 'var(--s3)' : cls === 'pics_top' ? 'var(--s2)' : 'var(--ink2)';
    const g = sv('g', { class: 'pt', tabindex: 0 });
    g.appendChild(sv('line', { x1: X(s.start), x2: Math.max(X(s.end), X(s.start) + 1), y1: y, y2: y, stroke: col, 'stroke-width': 2, 'stroke-linecap': 'round' }));
    for (const v of varsBySignal.get(s.si) || []) {
      const x = X(v.pos);
      g.appendChild(sv('line', { x1: x, x2: x, y1: y, y2: y - 2 - v.posterior_probability * 9, stroke: col, 'stroke-width': 1 }));
    }
    g.appendChild(mark(cls, X(s.lead_pos), y, 4.5));
    g.appendChild(sv('rect', { x: X(s.start) - 6, y: y - 12, width: Math.max(12, X(s.end) - X(s.start) + 12), height: 24, fill: 'transparent' }));
    hover(g, function () {
      const t = (l2gBySignal.get(s.si) || []).slice(0, 3);
      return tipBox(studyLabel(s.study_id), [
        ['Lead variant', s.lead_variant_id || (s.chrom + ':' + s.lead_pos)], ['How found', CLASS_LABEL[cls]],
        ['−log10(p)', s.neglog10_p == null ? 'none on file' : fmtNum(s.neglog10_p, 1) + ' (' + human(s.p_source) + ')'],
        ['Variants in set', s.n_variants], ['Extent', fmtInt(s.end - s.start) + ' bp'],
        ['Top L2G genes', t.length ? t.map(function (x) { return ((geneById.get(x.gene_id) || {}).symbol || x.gene_id) + ' ' + fmtNum(x.l2g_score, 2); }).join(', ') : 'none'],
      ]);
    });
    svg.appendChild(g);
  }
  svg.appendChild(sv('text', { x: L - 8, y: GT + 4, 'text-anchor': 'end', text: 'genes (bold = scored here)' }));
  const glBy = indexBy(glRows, 'gene_id');
  for (const p of placed) {
    const y = GT + p.row * 22, sc = glBy.get(p.g.gene_id);
    const g = sv('g', { class: candById.has(p.g.gene_id) ? 'pt' : null });
    g.appendChild(sv('line', { x1: p.x0, x2: Math.max(p.x1, p.x0 + 2), y1: y, y2: y, stroke: sc ? 'var(--ink)' : 'var(--muted)', 'stroke-width': sc ? 4 : 3, 'stroke-linecap': 'round' }));
    const t = sv('text', { class: sc ? 'lab' : null, x: p.x0, y: y + 14, text: p.g.symbol + (p.g.strand === 1 ? ' →' : ' ←') });
    if (sc) t.style.setProperty('font-weight', '600');
    g.appendChild(t);
    hover(g, function () {
      return tipBox(p.g.symbol, [['Gene ID', p.g.gene_id], ['Span', fmtInt(p.g.start) + '–' + fmtInt(p.g.end)],
        ['Best L2G here', sc && sc.best_l2g != null ? fmtNum(sc.best_l2g, 3) : 'not scored'], ['Tier here', sc ? sc.genetic_tier : '–']]);
    });
    if (candById.has(p.g.gene_id)) g.addEventListener('click', function () { location.hash = '#/gene/' + p.g.gene_id; });
    svg.appendChild(g);
  }
  svg.appendChild(sv('line', { class: 'axis', x1: L, x2: W - R, y1: H - 20, y2: H - 20 }));
  for (let i = 0; i <= 5; i++) {
    const pos = lo + (hi - lo) * i / 5;
    svg.appendChild(sv('text', { x: X(pos), y: H - 6, 'text-anchor': i === 0 ? 'start' : i === 5 ? 'end' : 'middle', text: 'chr' + r.chrom + ':' + fmtPos(pos) }));
  }
  holder.appendChild(svg);
  if (skipped) holder.appendChild(el('div', { class: 'sub small', text: skipped + ' more protein-coding genes overlap this window but are not drawn for lack of room (unscored genes are dropped first).' }));
}
function drawL2G(holder, rows) {
  clear(holder);
  if (!rows.length) return;
  const show = rows.slice(0, 25);
  const W = Math.max(520, Math.min(900, holder.clientWidth || 800)), L = 110, R = 150, RH = 22, TOP = 18;
  const H = TOP + show.length * RH + 28;
  function X(v) { return L + v * (W - L - R); }
  const svg = sv('svg', { width: W, height: H, role: 'img', 'aria-label': 'Bar chart of best L2G score per gene. The table below carries the same values.' });
  for (const t of [0, 0.25, 0.5, 0.75, 1]) {
    svg.appendChild(sv('line', { class: 'grid', x1: X(t), x2: X(t), y1: TOP, y2: H - 24 }));
    svg.appendChild(sv('text', { x: X(t), y: H - 10, 'text-anchor': 'middle', text: String(t) }));
  }
  show.forEach(function (g, i) {
    const y = TOP + i * RH + 4, h = 14, x1 = X(g.best_l2g), r = Math.min(4, Math.max(0, x1 - L));
    const bar = sv('path', { class: 'pt', tabindex: 0, fill: 'var(--s1)', d: 'M' + L + ' ' + y + 'H' + (x1 - r) + 'Q' + x1 + ' ' + y + ' ' + x1 + ' ' + (y + r) + 'V' + (y + h - r) + 'Q' + x1 + ' ' + (y + h) + ' ' + (x1 - r) + ' ' + (y + h) + 'H' + L + 'Z' });
    hover(bar, function () { return tipBox(g.symbol, [['Best L2G', fmtNum(g.best_l2g, 3)], ['Tier here', g.genetic_tier], ['Credible sets scoring it', g.n_credible_sets], ['Ranked first in', g.n_rank1], ['Best other gene', g.top_competitor_symbol ? g.top_competitor_symbol + ' ' + fmtNum(g.top_competitor_l2g, 2) : '–']]); });
    if (candById.has(g.gene_id)) bar.addEventListener('click', function () { location.hash = '#/gene/' + g.gene_id; });
    svg.appendChild(bar);
    svg.appendChild(sv('text', { class: 'lab', x: L - 8, y: y + 11, 'text-anchor': 'end', text: g.symbol }));
    svg.appendChild(sv('text', { class: 'lab', x: x1 + 6, y: y + 11, text: fmtNum(g.best_l2g, 2) }));
    const tags = (g.is_top_gene ? 'top gene' : '') + (g.is_near_tie ? (g.is_top_gene ? ', ' : '') + 'near-tie' : '');
    if (tags) svg.appendChild(sv('text', { x: x1 + 38, y: y + 11, text: tags }));
  });
  svg.appendChild(sv('line', { class: 'ref', x1: X(0.5), x2: X(0.5), y1: TOP - 4, y2: H - 24 }));
  svg.appendChild(sv('text', { x: X(0.5) + 4, y: TOP - 6, text: 'tier cut 0.5' }));
  svg.appendChild(sv('line', { class: 'axis', x1: L, x2: L, y1: TOP, y2: H - 24 }));
  holder.appendChild(svg);
  if (rows.length > show.length) holder.appendChild(el('div', { class: 'sub small', text: 'Showing the top 25 of ' + rows.length + ' scored genes; the table below lists all.' }));
}

// ---------------------------------------------------------------- view: candidates
const CF = { q: '', androgen: 'include', chrx: 'include', tiers: new Set(), quadrant: '', strict: '', modality: '', level: '1', flag: '', cell: null };
const G_ROWS = ['G1', 'G2', 'G3', 'G4', 'none'];
const R_COLS = ['R1', 'R2', 'R3', 'R4', 'mouse only', 'none'];
function gKey(c) { return c.genetic_tier || 'none'; }
function rKey(c) { return c.regrowth_best_literature_tier || (c.has_regrowth_evidence ? 'mouse only' : 'none'); }
function candFilter(skipCell) {
  const q = CF.q.trim().toLowerCase();
  return CAND.filter(function (c) {
    if (q && c.symbol.toLowerCase().indexOf(q) < 0 && c.gene_id.toLowerCase() !== q) return false;
    if (CF.androgen === 'exclude' && c.is_androgen_pathway) return false;
    if (CF.androgen === 'only' && !c.is_androgen_pathway) return false;
    if (CF.chrx === 'exclude' && c.on_chrom_x) return false;
    if (CF.chrx === 'only' && !c.on_chrom_x) return false;
    if (CF.tiers.size && !CF.tiers.has(gKey(c))) return false;
    if (CF.quadrant && c.evidence_quadrant !== CF.quadrant) return false;
    if (CF.strict && c.evidence_quadrant_strict !== CF.strict) return false;
    if (CF.modality && (TRACT_RANK[c[CF.modality + '_tier']] == null || TRACT_RANK[c[CF.modality + '_tier']] < Number(CF.level))) return false;
    if (CF.flag && (c.flags || []).indexOf(CF.flag) < 0) return false;
    if (!skipCell && CF.cell && (gKey(c) !== CF.cell[0] || rKey(c) !== CF.cell[1])) return false;
    return true;
  });
}
function viewCandidates(root) {
  root.appendChild(el('h1', { text: 'Candidates' }));
  if (!CAND) { root.appendChild(missingBox('the candidate table (data/evidence/candidates.parquet).', 'Run aga.candidates.run(), then rebuild the dashboard.')); return; }
  const flagExpl = (REP.candidates || {}).flag_explanations || {};
  const allFlags = Array.from(new Set([].concat.apply([], CAND.map(function (c) { return c.flags || []; })))).sort();
  const gridHolder = el('div'), tableHolder = el('div'), countHolder = el('span', { class: 'sub' });
  function refresh() { drawGrid(gridHolder, refresh); drawCandTable(tableHolder, flagExpl); countHolder.textContent = fmtInt(candFilter(false).length) + ' of ' + fmtInt(CAND.length) + ' genes'; }
  const search = el('input', { type: 'search', placeholder: 'Gene symbol…', 'aria-label': 'Search gene symbol' });
  search.value = CF.q;
  search.addEventListener('input', function () { CF.q = search.value; refresh(); });
  const tierBoxes = G_ROWS.map(function (t) { return checkbox(t === 'none' ? 'no genetic' : t, CF.tiers.has(t), function (on) { if (on) CF.tiers.add(t); else CF.tiers.delete(t); refresh(); }); });
  root.appendChild(el('div', { class: 'filters' },
    search,
    labeled(T('androgen-pathway label', 'Androgen pathway'), select([['include', 'include'], ['exclude', 'exclude'], ['only', 'only']], CF.androgen, function (v) { CF.androgen = v; refresh(); }, 'Androgen pathway')),
    labeled('chrX', select([['include', 'include'], ['exclude', 'exclude'], ['only', 'only']], CF.chrx, function (v) { CF.chrx = v; refresh(); }, 'chrX')),
    el('span', { class: 'sub' }, T('genetic tier', 'Genetic tier'), ':'), tierBoxes,
    labeled(T('evidence quadrant', 'Quadrant'), select([['', 'any']].concat(Array.from(new Set(CAND.map(function (c) { return c.evidence_quadrant; }))).sort().map(function (v) { return [v, v]; })), CF.quadrant, function (v) { CF.quadrant = v; refresh(); }, 'Quadrant')),
    labeled(T('strict quadrant', 'Strict quadrant'), select([['', 'any']].concat(Array.from(new Set(CAND.map(function (c) { return c.evidence_quadrant_strict; }))).sort().map(function (v) { return [v, v]; })), CF.strict, function (v) { CF.strict = v; refresh(); }, 'Strict quadrant')),
    labeled(T('modality', 'Modality'), select([['', 'any'], ['sm', 'small molecule'], ['ab', 'antibody'], ['protac', 'PROTAC degrader'], ['other_clinical', 'other clinical']], CF.modality, function (v) { CF.modality = v; refresh(); }, 'Modality')),
    labeled('with at least', select([['1', 'indirect or predicted'], ['2', 'direct evidence'], ['3', 'clinical precedent']], CF.level, function (v) { CF.level = v; refresh(); }, 'Minimum tractability tier')),
    labeled(T('flags', 'Flag'), select([['', 'any']].concat(allFlags.map(function (f) { return [f, human(f)]; })), CF.flag, function (v) { CF.flag = v; refresh(); }, 'Flag')),
    el('button', { text: 'Reset', onclick: function () { CF.q = ''; CF.androgen = 'include'; CF.chrx = 'include'; CF.tiers.clear(); CF.quadrant = ''; CF.strict = ''; CF.modality = ''; CF.level = '1'; CF.flag = ''; CF.cell = null; route(); } }),
    countHolder));
  root.appendChild(el('div', { class: 'card' }, el('h2', { text: 'Two axes: genetic tier against regrowth tier' }),
    el('div', { class: 'sub', text: 'Number of genes in each combination, for the current filters. Stronger contrast with the background = more genes (square-root shading). Click a cell to list its genes; click again to clear.' }),
    gridHolder));
  root.appendChild(note(
    ['Each gene is placed by its ', T('genetic tier', 'genetic tier'), ' (rows) and its ', T('best literature tier', 'best curated regrowth tier'), ' (columns). "Mouse only" means the only counted regrowth item is a mouse phenotype database term.'],
    'This is a cross-tabulation, not a score: there is no diagonal that means "better", and the two axes measure different things. The top-left cells are not "the answer". A tier says what kind of evidence exists, not whether it is positive: regrowth evidence includes failed trials and no-effect results. Most genes have no regrowth evidence because nobody has looked.'));
  root.appendChild(el('div', { class: 'card' }, el('h2', { text: 'Candidate list' }),
    el('div', { class: 'sub', text: 'Default order is rank on the genetic axis only. Click a column to sort, a row to open the gene. Genetic and regrowth columns are separate groups and are never combined.' }),
    tableHolder));
  root.appendChild(note(
    ['One row per candidate gene: the genetic axis, the regrowth axis, and ', T('tractability', 'tractability'), ' for each kind of drug (three bars = ', T('tractability tier', 'clinical precedent'), ', two = direct evidence, one = indirect or predicted).'],
    ['The ', T('rank_genetic', 'genetic rank'), ' orders genes by how confidently a model assigns them to a signal; it ignores effect size, direction, regrowth and druggability. AR ranks low only because chrX has no SuSiE fine-mapping. Genes in the chrX AR block stay in the list when androgen-pathway genes are excluded (use the "ar block" flag). Tractability "clinical" means some drug for some disease in some direction. Known drugs are deliberately not in this table: they live in the separately licensed section of each gene page.']));
  refresh();
}
function drawGrid(holder, refresh) {
  clear(holder);
  const rows = candFilter(true);
  const counts = {}; let max = 1;
  for (const c of rows) { const k = gKey(c) + '|' + rKey(c); counts[k] = (counts[k] || 0) + 1; if (counts[k] > max) max = counts[k]; }
  const tbl = el('table', { class: 'grid2' });
  tbl.appendChild(el('tr', null, el('th'), el('th', { colspan: R_COLS.length, text: 'Regrowth axis: best curated tier →' })));
  tbl.appendChild(el('tr', null, el('th', { text: 'Genetic axis ↓' }), R_COLS.map(function (r) { return el('th', { scope: 'col', text: r === 'none' ? 'no regrowth' : r }); })));
  G_ROWS.forEach(function (g) {
    const tr = el('tr', null, el('th', { scope: 'row', text: g === 'none' ? 'no genetic' : g }));
    R_COLS.forEach(function (r) {
      const n = counts[g + '|' + r] || 0;
      const step = n ? Math.max(1, Math.min(7, Math.ceil(Math.sqrt(n / max) * 7))) : 0;
      const sel = CF.cell && CF.cell[0] === g && CF.cell[1] === r;
      const td = el('td', { class: (n ? 'q q' + step : 'zero') + (sel ? ' sel' : ''), text: n ? fmtInt(n) : '0', tabindex: n ? 0 : null });
      if (n) {
        td.style.setProperty('background', 'var(--seq' + step + ')');
        const go = function () { CF.cell = sel ? null : [g, r]; refresh(); };
        td.addEventListener('click', go);
        td.addEventListener('keydown', function (e) { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); go(); } });
        hover(td, function () { return tipBox(fmtInt(n) + ' genes', [['Genetic tier', g], ['Regrowth (curated)', r]], 'Click to list them.'); });
      }
      tr.appendChild(td);
    });
    tbl.appendChild(tr);
  });
  holder.appendChild(tbl);
  if (CF.cell) holder.appendChild(el('div', { class: 'small sub', text: 'Table below is limited to genetic ' + CF.cell[0] + ' × regrowth ' + CF.cell[1] + '.' }));
}
function drawCandTable(holder, flagExpl) {
  clear(holder);
  function tr(prefix) { return { val: function (c) { return TRACT_RANK[c[prefix + '_tier']]; }, render: function (c) { return tractCell(c[prefix + '_tier'], c[prefix + '_category']); } }; }
  const G = 'GENETIC AXIS', Rg = 'REGROWTH AXIS (separate; never combined)', Tr = 'TRACTABILITY (any disease, any direction)';
  holder.appendChild(dataTable({
    rows: candFilter(false), sort: 'rank_genetic', dir: 1, pageSize: 50,
    onRow: function (c) { location.hash = '#/gene/' + c.gene_id; },
    cols: [
      { key: 'symbol', label: 'Gene', group: 'GENE', render: function (c) { return geneLink(c.gene_id, c.symbol); } },
      { key: 'chrom', label: 'Chr', group: 'GENE', val: function (c) { return c.chrom === 'X' ? 23 : c.chrom === 'Y' ? 24 : Number(c.chrom) || 25; }, render: function (c) { return c.chrom; } },
      { key: 'rank_genetic', label: 'Rank', group: G, num: true, tip: 'rank_genetic' },
      { key: 'genetic_tier', label: 'Tier', group: G, render: function (c) { return tierBadge(c.genetic_tier); }, tip: 'genetic tier' },
      { key: 'best_l2g', label: 'Best L2G', group: G, num: true, digits: 2, tip: 'l2g' },
      { key: 'n_regions', label: 'Regions', group: G, num: true, tip: 'region' },
      { key: 'n_credible_sets', label: 'Cred. sets', group: G, num: true, tip: 'credible set' },
      { key: 'n_publications', label: 'Pubs', group: G, num: true },
      { key: 'top_competitor_l2g', label: 'Best other gene', group: G, render: function (c) { return c.top_competitor_symbol ? el('span', null, c.top_competitor_symbol + ' ' + fmtNum(c.top_competitor_l2g, 2) + ' ', c.has_near_tie ? chip('near-tie') : null) : null; }, tip: 'near-tie' },
      { key: 'regrowth_best_tier', label: 'Best tier', group: Rg, render: function (c) { return tierBadge(c.regrowth_best_tier); }, tip: 'regrowth tier' },
      { key: 'regrowth_best_literature_tier', label: 'Curated', group: Rg, render: function (c) { return tierBadge(c.regrowth_best_literature_tier); }, tip: 'best literature tier' },
      { key: 'regrowth_n_r1', label: 'R1', group: Rg, num: true }, { key: 'regrowth_n_r2', label: 'R2', group: Rg, num: true },
      { key: 'regrowth_n_r3_literature', label: 'R3 lit', group: Rg, num: true }, { key: 'regrowth_n_r3_mouse_terms', label: 'R3 mouse', group: Rg, num: true },
      { key: 'regrowth_n_r4', label: 'R4', group: Rg, num: true },
      { key: 'regrowth_n_activity_helps_hair', label: 'Helps / harms', group: Rg, tip: 'conflicting direction', render: function (c) { return c.regrowth_n_counted ? (c.regrowth_n_activity_helps_hair || 0) + ' / ' + (c.regrowth_n_activity_harms_hair || 0) : null; } },
      Object.assign({ key: 'sm_tier', label: 'Small mol.', group: Tr }, tr('sm')),
      Object.assign({ key: 'ab_tier', label: 'Antibody', group: Tr }, tr('ab')),
      Object.assign({ key: 'protac_tier', label: 'PROTAC', group: Tr }, tr('protac')),
      Object.assign({ key: 'other_clinical_tier', label: 'Other', group: Tr }, tr('other_clinical')),
      { key: 'flags', label: 'Flags', group: 'FLAGS', nosort: true, tip: 'flags', render: function (c) { return (c.flags || []).length ? el('span', null, c.flags.map(function (f) { return chip(human(f), flagExpl[f]); })) : null; } },
    ],
  }));
}

// ---------------------------------------------------------------- evidence cards
function extLink(href, text) { return el('a', { href: href, target: '_blank', rel: 'noopener noreferrer', text: text }); }
function citation(e) {
  let href = null;
  if (e.source_pmid && /^\d+$/.test(e.source_pmid)) href = 'https://pubmed.ncbi.nlm.nih.gov/' + e.source_pmid + '/';
  else if (e.source_doi) href = 'https://doi.org/' + encodeURI(e.source_doi);
  else if (e.source_url && /^https?:\/\//.test(e.source_url)) href = e.source_url;
  const label = (e.source_title || 'source') + (e.source_year ? ' (' + e.source_year + ')' : '');
  const id = e.source_pmid ? ' PMID ' + e.source_pmid : e.source_doi ? ' doi:' + e.source_doi : '';
  return el('div', { class: 'small' }, 'Source: ', href ? extLink(href, label) : label, id, href ? ' (opens the publisher\'s site)' : '');
}
function evCard(e, showGene) {
  const mouse = e.origin !== 'curated_literature';
  return el('div', { class: 'ev' + (e.counted ? '' : ' uncounted') },
    el('div', { class: 'meta' },
      showGene ? el('b', null, geneLink(e.gene_id, e.symbol)) : null,
      tierBadge(e.tier), chip(human(e.evidence_kind)), chip('direction: ' + human(e.direction)), chip('context: ' + human(e.context)),
      verifBadge(e.verification),
      e.counted ? chip('counted') : chip('NOT counted' + (e.not_counted_reason ? ': ' + human(e.not_counted_reason) : '')),
      e.is_androgen_pathway ? chip('curator: androgen', 'The curator\'s per-row flag. It is known to be inconsistent and is not used for the androgen-pathway label.') : null),
    el('div', { text: e.finding }),
    e.model ? el('div', { class: 'small sub', text: 'Model: ' + e.model + (e.intervention ? ' · Intervention: ' + e.intervention : '') }) : null,
    e.supporting_quote ? el('blockquote', { class: 'small', text: e.supporting_quote }) : null,
    mouse ? el('div', { class: 'small sub', text: 'Source: ' + (e.source_title || 'mouse phenotype database') + ' (database row; the example papers it lists were not checked)' }) : citation(e),
    e.curator_note ? el('div', { class: 'small' }, el('b', { text: 'Curator note: ' }), e.curator_note) : null,
    e.verification_note ? el('div', { class: 'small' }, el('b', { text: 'Checker note: ' }), e.verification_note) : null);
}

// ---------------------------------------------------------------- view: gene detail
function viewGene(root, id) {
  if (!CAND) { root.appendChild(missingBox('the candidate table.')); return; }
  const c = candById.get(id);
  if (!c) { root.appendChild(el('h1', { text: 'Gene not in the candidate list' })); root.appendChild(missingBox('no candidate with id ' + id + '. Only genes with genetic or counted regrowth evidence have a page.')); return; }
  const flagExpl = (REP.candidates || {}).flag_explanations || {};
  root.appendChild(el('div', { class: 'small' }, el('a', { href: '#/candidates', text: '← candidates' })));
  root.appendChild(el('h1', { text: c.symbol }));
  root.appendChild(el('div', { class: 'sub', text: c.gene_id + ' · ' + human(c.biotype) + ' · chr' + c.chrom + ' · quadrant: ' + c.evidence_quadrant + ' (strict: ' + c.evidence_quadrant_strict + ')' + (c.is_androgen_pathway ? ' · androgen pathway: ' + human(c.androgen_pathway_role) : '') }));
  if ((c.flags || []).length) root.appendChild(el('div', null, c.flags.map(function (f) { return chip(human(f), flagExpl[f]); })));
  root.appendChild(el('div', { class: 'card' }, el('h2', null, T('plain-language note', 'Plain-language note')),
    String(c.plain_language_note || '').split(/(?=\b(?:Genetics|Regrowth|Druggability|Drug|Main caveat|Caveat):)/).map(function (s) { return el('p', { text: s.trim() }); }),
    el('div', { class: 'small sub', text: 'Written by fixed templates from this gene\'s columns. It restates the tables and names one caveat only.' })));

  // genetic axis
  const gl = (glByGene.get(id) || []).slice().sort(function (a, b) { return (b.best_l2g || 0) - (a.best_l2g || 0); });
  const gcard = el('div', { class: 'card axis-g' }, el('h2', { text: 'Genetic axis' }));
  if (!c.has_genetic_evidence) gcard.appendChild(el('p', { text: 'No genetic evidence: this gene is in the list through regrowth evidence only. That is not evidence against it; a drug can work on a gene whose DNA does not vary between people.' }));
  else {
    gcard.appendChild(el('dl', { class: 'kv' },
      el('dt', null, T('genetic tier', 'Genetic tier')), el('dd', null, tierBadge(c.genetic_tier), ' rank ' + fmtInt(c.rank_genetic) + (c.rank_genetic_non_androgen != null ? ' (' + fmtInt(c.rank_genetic_non_androgen) + ' with androgen-pathway genes removed)' : '')),
      el('dt', null, 'Best ', T('l2g', 'L2G')), el('dd', { text: fmtNum(c.best_l2g, 3) }),
      el('dt', { text: 'Regions / credible sets' }), el('dd', { text: fmtInt(c.n_regions) + ' / ' + fmtInt(c.n_credible_sets) }),
      el('dt', { text: 'Publications / study IDs' }), el('dd', { text: fmtInt(c.n_publications) + ' / ' + fmtInt(c.n_studies) + ' (overlapping participants; not replication)' }),
      el('dt', null, 'Strongest association of its best region'), el('dd', { text: fmtP(c.max_neglog10_p) + ' (describes the region, not the gene)' })));
    gcard.appendChild(el('h3', { text: 'Regions and competing genes' }));
    gcard.appendChild(dataTable({ rows: gl, pageSize: 20, onRow: function (g) { location.hash = '#/region/' + encodeURIComponent(g.region_id); }, cols: [
      { key: 'region_id', label: 'Region', render: function (g) { return regionLink(g.region_id); } },
      { key: 'evidence_type', label: 'Evidence', render: function (g) { return human(g.evidence_type); } },
      { key: 'genetic_tier', label: 'Tier here', render: function (g) { return tierBadge(g.genetic_tier); } },
      { key: 'best_l2g', label: 'Best L2G', num: true, digits: 3 }, { key: 'is_top_gene', label: 'Top gene here' },
      { key: 'n_credible_sets', label: 'Cred. sets', num: true }, { key: 'n_rank1', label: 'Ranked first in', num: true },
      { key: 'top_competitor_l2g', label: 'Best other gene', render: function (g) { return g.top_competitor_gene_id ? el('span', null, geneLink(g.top_competitor_gene_id, g.top_competitor_symbol), ' ' + fmtNum(g.top_competitor_l2g, 2)) : null; } },
      { key: 'is_near_tie', label: 'Near-tie', render: function (g) { return g.is_near_tie ? chip('near-tie') : (g.is_near_tie == null ? null : 'no'); } },
      { key: 'tss_distance_bp', label: 'Start site to lead span (bp)', num: true },
    ] }));
  }
  gcard.appendChild(note(['How confidently the data assign this gene to an association: its ', T('genetic tier', 'tier'), ', its ', T('l2g', 'L2G'), ' score and the other genes competing for the same ', T('region', 'region'), '.'],
    'This says nothing about whether drugging the gene helps, nor in which direction. A second publication is mostly the same UK Biobank men. On chrX no gene can reach G1, because only published top hits are available there.'));
  root.appendChild(gcard);

  // regrowth axis
  const ev = evidByGene.get(id) || [];
  const lit = ev.filter(function (e) { return e.origin === 'curated_literature'; });
  const order = { R1: 1, R2: 2, R3: 3, R4: 4 };
  lit.sort(function (a, b) { return (order[a.tier] || 9) - (order[b.tier] || 9) || (b.counted ? 1 : 0) - (a.counted ? 1 : 0); });
  const rcard = el('div', { class: 'card axis-r' }, el('h2', { text: 'Regrowth axis (separate from genetics)' }));
  if (!EVID) rcard.appendChild(missingBox('the regrowth evidence table.'));
  else {
    rcard.appendChild(el('p', { text: c.regrowth_summary || (c.has_regrowth_evidence ? '' : 'No counted regrowth evidence. Almost always this means the gene has not been studied in hair, not that it was tested and failed.') }));
    rcard.appendChild(el('dl', { class: 'kv' },
      el('dt', null, 'Best ', T('regrowth tier', 'tier'), ' (all / curated)'), el('dd', null, tierBadge(c.regrowth_best_tier), ' / ', tierBadge(c.regrowth_best_literature_tier)),
      el('dt', null, T('counted', 'Counted'), ' items R1 / R2 / R3 curated / R3 mouse / R4'), el('dd', { text: [c.regrowth_n_r1, c.regrowth_n_r2, c.regrowth_n_r3_literature, c.regrowth_n_r3_mouse_terms, c.regrowth_n_r4].map(function (v) { return v == null ? '–' : v; }).join(' / ') }),
      el('dt', null, 'Items implying activity helps / harms hair'), el('dd', { text: (c.regrowth_n_activity_helps_hair || 0) + ' / ' + (c.regrowth_n_activity_harms_hair || 0) + (c.regrowth_has_conflicting_direction ? ' (conflicting; often different tissues or models)' : '') }),
      el('dt', { text: 'Not counted items on file' }), el('dd', { text: fmtInt(c.regrowth_n_not_counted) })));
    rcard.appendChild(el('h3', { text: 'Curated literature items (' + lit.length + ')' }));
    if (lit.length) rcard.appendChild(el('div', null, lit.map(function (e) { return evCard(e, false); })));
    else rcard.appendChild(el('div', { class: 'sub', text: 'None.' }));
    const mm = mouseByGene.get(id) || [];
    rcard.appendChild(el('h3', null, 'Mouse phenotypes (' + mm.length + ' ', T('mammalian phenotype term', 'terms'), ')'));
    if (!MOUSE) rcard.appendChild(missingBox('the mouse phenotype table.'));
    else if (mm.length) rcard.appendChild(dataTable({ rows: mm, sort: 'counted', dir: -1, pageSize: 15, cols: [
      { key: 'mp_label', label: 'Phenotype' }, { key: 'category', label: 'Category', render: function (m) { return human(m.category); } },
      { key: 'counted', label: 'Counted', val: function (m) { return m.counted ? 1 : 0; }, render: function (m) { return m.counted ? 'yes' : 'no (colour or generic)'; }, tip: 'counted' },
      { key: 'is_vibrissa', label: 'Whisker term', tip: 'vibrissae' },
      { key: 'n_models', label: 'Models', num: true }, { key: 'n_models_designed_null', label: 'Designed-null models', num: true, tip: 'designed-null allele' },
      { key: 'direction', label: 'Direction', render: function (m) { return human(m.direction); } },
      { key: 'mouse_gene', label: 'Mouse gene' }, { key: 'example_alleles', label: 'Example alleles', nosort: true },
    ] }));
    else rcard.appendChild(el('div', { class: 'sub', text: 'No hair-related term for this gene in the mouse phenotype table. That means not observed or not tested, not "no effect".' }));
  }
  rcard.appendChild(note(['Every item of evidence that changing this gene changes hair, by ', T('regrowth tier', 'tier'), ', with its source, its ', T('verification status', 'verification status'), ' and the curator\'s note.'],
    'Published results are biased towards positive findings. Mouse coat hair is not androgen-dependent and cycles in waves; a cultured follicle lives about a week. "Confirmed" means the cited text says what the row says, not that the finding is true. Item counts are not independent experiments.'));
  root.appendChild(rcard);

  // tractability
  const tcard = el('div', { class: 'card axis-t' }, el('h2', { text: 'Tractability, per kind of drug' }));
  const tx = tractById.get(id);
  const expl = ((REP.tractability || {}).explanations) || {};
  if (!c.in_tractability_table) tcard.appendChild(el('p', null, 'Not assessed: this gene is not in the Open Targets tractability table. See ', T('no evidence versus not assessed', 'no evidence versus not assessed'), '.'));
  else {
    const mods = [['sm', 'small_molecule', 'Small molecule'], ['ab', 'antibody', 'Antibody'], ['protac', 'protac', 'PROTAC degrader'], ['other_clinical', 'other_clinical', 'Other clinical']];
    const tb = el('tbody');
    mods.forEach(function (m) {
      const cats = (expl.categories || {})[m[1]] || [];
      const cat = c[m[0] + '_category'], ce = cats.find(function (x) { return x.category === cat; });
      const buckets = tx ? tx[m[0] + '_buckets_true'] || [] : [];
      tb.appendChild(el('tr', null,
        el('td', null, el('b', { text: m[2] })),
        el('td', null, tractCell(c[m[0] + '_tier'], cat)),
        el('td', null, el('div', { text: human(cat) }), el('div', { class: 'small sub', text: ce ? ce.explanation : ((expl.tiers || {})[c[m[0] + '_tier']] || '') })),
        el('td', null, buckets.length ? buckets.map(function (b) {
          const be = cats.find(function (x) { return x.open_targets_bucket === b; });
          return chip(b + (be && be.share_alike_origin ? ' *' : ''), be ? be.explanation + (be.share_alike_origin ? ' (computed by Open Targets from ' + be.origin + ', a share-alike source)' : '') : null);
        }) : el('span', { class: 'sub', text: tx ? 'none true' : '–' }))));
    });
    tb.appendChild(el('tr', null, el('td', null, el('b', null, T('rna therapeutic', 'RNA therapeutic'))), el('td', { class: 'sub', text: 'n/a' }),
      el('td', { colspan: 2, class: 'small', text: 'Not assessed by Open Targets for any gene. ' + (expl.rna_therapeutic || '') })));
    tcard.appendChild(el('div', { class: 'scroll' }, el('table', { class: 'dt' }, el('thead', null, el('tr', null, el('th', { text: 'Kind of drug' }), el('th', null, T('tractability tier', 'Tier')), el('th', null, T('tractability category', 'Category'), ' and what it means'), el('th', { text: 'Every true bucket (strongest first)' }))), tb)));
    tcard.appendChild(el('div', { class: 'small sub', text: '* bucket computed by Open Targets from a share-alike source (ChEMBL or Human Protein Atlas). Open Targets marks its platform data CC0; whether that covers these derived yes/no facts is unresolved in this project.' }));
    tcard.appendChild(el('dl', { class: 'kv' },
      el('dt', { text: 'Membrane / secreted flag' }), el('dd', { text: yesno(c.is_membrane) + ' / ' + yesno(c.is_secreted) + ' (narrow rule; misses some known surface receptors)' }),
      el('dt', null, T('genetic constraint', 'Genetic constraint')), el('dd', { text: c.genetic_constraint == null ? '–' : fmtNum(c.genetic_constraint, 2) + ' (-1 least tolerant of loss, +1 most)' }),
      tx && tx.target_classes && tx.target_classes.length ? [el('dt', { text: 'Protein class' }), el('dd', { text: tx.target_classes.join(' › ') })] : null,
      tx && tx.uniprot_locations && tx.uniprot_locations.length ? [el('dt', { text: 'Location (UniProt)' }), el('dd', { text: tx.uniprot_locations.join('; ') })] : null,
      el('dt', null, T('safety event', 'Safety events'), ' recorded'), el('dd', { text: fmtInt(c.safety_event_count) + (tx && tx.safety_events && tx.safety_events.length ? ': ' + tx.safety_events.slice(0, 40).join('; ') + (tx.safety_events.length > 40 ? '; …' : '') : '') })));
  }
  tcard.appendChild(note(expl.what_tractable_means || 'Whether a drug of each kind could plausibly be made against this protein.',
    'Clinical precedent is for any disease, by any route, in any direction, and includes withdrawn drugs. A weak bucket still gives a non-empty category. A long safety list mostly marks a well-studied target; an empty one is not a clean bill of health. None of this is evidence about hair.'));
  root.appendChild(tcard);

  // pharmacology (share-alike)
  root.appendChild(pharmSection(id, c));
}
function pharmSection(id, c) {
  if (!CH) return el('div', { class: 'card' }, el('h2', { text: 'Known pharmacology' }),
    el('p', { class: 'sub', text: 'This build of the dashboard was made without the ChEMBL-derived (CC BY-SA 3.0) layer, so no drug data is included in this file.' }));
  const card = el('div', { class: 'card sa' }, el('div', { class: 'sa-label', text: CH.licence }), el('h2', { text: 'Known pharmacology for ' + c.symbol }),
    el('div', { class: 'small', text: 'This section is share-alike data kept apart from the rest of the dashboard. Redistributing it requires attribution and the same licence.' }));
  if (!PHARM) { card.appendChild(missingBox('the pharmacology tables (data/evidence_chembl).')); return card; }
  const p = pharmById.get(id);
  if (!p) { card.appendChild(el('p', { text: 'No drug and no chemical probe is recorded against this gene. That means nothing recorded, not undruggable.' })); return card; }
  card.appendChild(el('dl', { class: 'kv' },
    el('dt', { text: 'Drugs recorded (forms / parent molecules)' }), el('dd', { text: fmtInt(p.n_drugs) + ' / ' + fmtInt(p.n_parent_drugs) }),
    el('dt', null, 'Of which name this ', T('single-protein target', 'protein alone')), el('dd', { text: fmtInt(p.n_drugs_single_protein) }),
    el('dt', null, 'Most advanced ', T('clinical stage', 'stage'), ' (any disease)'), el('dd', { text: human(p.max_stage) }),
    el('dt', null, T('approved', 'Approved'), ' drugs (any disease)'), el('dd', { text: fmtInt(p.n_approved) }),
    el('dt', { text: 'Drug types / actions' }), el('dd', { text: (p.modalities || []).join(', ') + ' / ' + (p.action_types || []).map(human).join(', ') }),
    el('dt', { text: 'Drugs with an androgenetic alopecia indication' }), el('dd', { text: fmtInt(p.n_aga_drugs) + ((p.aga_drug_names || []).length ? ': ' + p.aga_drug_names.join(', ') : '') }),
    el('dt', { text: 'Drugs with any alopecia indication' }), el('dd', { text: fmtInt(p.n_alopecia_drugs) }),
    el('dt', null, T('chemical probe', 'Chemical probes')), el('dd', { text: fmtInt(p.n_probes) + ' (' + fmtInt(p.n_high_quality_probes) + ' high quality)' + ((p.probe_names || []).length ? ': ' + p.probe_names.slice(0, 12).join(', ') : '') })));
  const rows = drugsByGene.get(id) || [];
  if (rows.length) card.appendChild(dataTable({ rows: rows, sort: 'max_stage_rank', dir: -1, pageSize: 15, cols: [
    { key: 'drug_name', label: 'Drug' }, { key: 'drug_type', label: 'Type' },
    { key: 'action_types', label: 'Action', nosort: true, render: function (d) { return (d.action_types || []).map(human).join(', '); } },
    { key: 'mechanisms_of_action', label: 'Mechanism', nosort: true, tip: 'mechanism of action', render: function (d) { return (d.mechanisms_of_action || []).join('; '); } },
    { key: 'is_single_protein_target', label: 'This protein alone', val: function (d) { return d.is_single_protein_target ? 1 : 0; }, render: function (d) { return d.is_single_protein_target ? 'yes' : 'no (family or complex)'; } },
    { key: 'curation', label: 'Curation', nosort: true, render: function (d) { return (d.curation || []).join(', '); } },
    { key: 'max_stage_rank', label: 'Top stage (any disease)', render: function (d) { return human(d.max_stage) + (d.withdrawal_evidence ? ' (withdrawal on record)' : ''); } },
    { key: 'aga_stage', label: 'AGA stage', render: function (d) { return d.has_aga_indication ? human(d.aga_stage) : null; } },
    { key: 'alopecia_best_stage', label: 'Any alopecia', render: function (d) { return d.has_alopecia_indication ? human(d.alopecia_best_stage) : null; } },
    { key: 'hair_indications', label: 'Hair indications', nosort: true, render: function (d) { return (d.hair_indications || []).map(function (h) { return h.disease_name + ' (' + human(h.stage) + ')'; }).join('; ') || null; } },
  ] }));
  card.appendChild(note('Which molecules are recorded as acting on this protein, how, and how far they got in testing for any disease.',
    'A drug existing is not the drug regrowing hair, and nothing here says which direction hair needs. Most rows link a gene only through a protein family or complex. The recorded mechanism is the textbook one (minoxidil is filed as a potassium-channel opener). "Approved" means for some disease at some time, including withdrawn medicines; an alopecia indication includes failed trials. Drug counts measure industry attention.'));
  return card;
}

// ---------------------------------------------------------------- view: regrowth browser
const RF = { q: '', tier: '', direction: '', context: '', verification: '', origin: 'curated_literature', counted: '', page: 0 };
function viewRegrowth(root) {
  root.appendChild(el('h1', { text: 'Regrowth evidence' }));
  if (!EVID) { root.appendChild(missingBox('the regrowth evidence table (data/evidence/regrowth_evidence.parquet).', 'Run aga.regrowth.run(), then rebuild the dashboard.')); return; }
  const list = el('div'), summary = el('div', { class: 'legend' });
  function opts(col) { return [['', 'any']].concat(Array.from(new Set(EVID.map(function (e) { return e[col]; }))).sort().map(function (v) { return [v, human(v)]; })); }
  function rows() {
    const q = RF.q.trim().toLowerCase();
    return EVID.filter(function (e) {
      if (RF.tier && e.tier !== RF.tier) return false;
      if (RF.direction && e.direction !== RF.direction) return false;
      if (RF.context && e.context !== RF.context) return false;
      if (RF.verification && e.verification !== RF.verification) return false;
      if (RF.origin && e.origin !== RF.origin) return false;
      if (RF.counted === 'yes' && !e.counted) return false;
      if (RF.counted === 'no' && e.counted) return false;
      if (q && (e.symbol + ' ' + e.finding + ' ' + (e.intervention || '') + ' ' + (e.source_title || '')).toLowerCase().indexOf(q) < 0) return false;
      return true;
    });
  }
  const SIZE = 25;
  function refresh() {
    const r = rows();
    const pages = Math.max(1, Math.ceil(r.length / SIZE));
    if (RF.page >= pages) RF.page = 0;
    clear(summary);
    const byV = countBy(r, 'verification');
    summary.appendChild(el('span', { text: fmtInt(r.length) + ' items, ' + fmtInt(r.filter(function (e) { return e.counted; }).length) + ' counted · ' }));
    Object.keys(byV).sort().forEach(function (k) { summary.appendChild(el('span', null, verifBadge(k), ' ' + fmtInt(byV[k]))); });
    clear(list);
    r.slice(RF.page * SIZE, (RF.page + 1) * SIZE).forEach(function (e) { list.appendChild(evCard(e, true)); });
    if (!r.length) list.appendChild(el('div', { class: 'sub', text: 'No items match.' }));
    list.appendChild(el('div', { class: 'pager' },
      el('button', { text: '‹ Prev', onclick: function () { if (RF.page > 0) { RF.page--; refresh(); } } }),
      'Page ' + (RF.page + 1) + ' of ' + pages,
      el('button', { text: 'Next ›', onclick: function () { if (RF.page < pages - 1) { RF.page++; refresh(); } } })));
  }
  function set(k) { return function (v) { RF[k] = v; RF.page = 0; refresh(); }; }
  const search = el('input', { type: 'search', placeholder: 'Gene, drug, finding…', 'aria-label': 'Search evidence' });
  search.value = RF.q;
  search.addEventListener('input', function () { RF.q = search.value; RF.page = 0; refresh(); });
  root.appendChild(el('div', { class: 'filters' }, search,
    labeled('Origin', select([['curated_literature', 'curated literature'], ['open_targets_mouse_phenotype', 'mouse phenotype database'], ['', 'both']], RF.origin, set('origin'), 'Origin')),
    labeled(T('regrowth tier', 'Tier'), select(opts('tier'), RF.tier, set('tier'), 'Tier')),
    labeled('Direction', select(opts('direction'), RF.direction, set('direction'), 'Direction')),
    labeled(T('aga context', 'Context'), select(opts('context'), RF.context, set('context'), 'Context')),
    labeled(T('verification status', 'Verification'), select(opts('verification'), RF.verification, set('verification'), 'Verification')),
    labeled(T('counted', 'Counted'), select([['', 'any'], ['yes', 'counted'], ['no', 'not counted']], RF.counted, set('counted'), 'Counted'))));
  root.appendChild(note(
    ['Every item on the ', T('regrowth axis', 'regrowth axis'), ': curated literature rows that a second pass re-checked against the cited source, and (switch "Origin") mouse phenotype database rows. Items that failed checking are shown and marked as not counted.'],
    'This is what happens to have been studied and published, so it leans positive and towards well-known genes. A tier is the kind of system (people, cultured follicles, animals, expression), not the quality of the study. "Confirmed" means the source says what the row says. One experiment on a multi-target drug appears once per target gene.'));
  root.appendChild(el('div', { class: 'card' }, summary, list));
  refresh();
}

// ---------------------------------------------------------------- view: data and checks
function flatten(obj, prefix, out) {
  out = out || [];
  for (const k of Object.keys(obj || {})) {
    const v = obj[k], key = prefix ? prefix + ' › ' + k : k;
    if (v && typeof v === 'object' && !Array.isArray(v)) {
      const vals = Object.keys(v).map(function (x) { return v[x]; });
      if (vals.length > 8 && vals.every(function (x) { return typeof x === 'number'; })) out.push([key, Object.keys(v).length + ' entries, total ' + fmtInt(vals.reduce(function (a, b) { return a + b; }, 0))]);
      else flatten(v, key, out);
    } else if (Array.isArray(v)) out.push([key, v.length > 12 ? v.length + ' values' : v.map(function (x) { return typeof x === 'object' ? JSON.stringify(x) : x; }).join(', ')]);
    else out.push([key, typeof v === 'number' ? (Number.isInteger(v) ? fmtInt(v) : String(Math.round(v * 1e5) / 1e5)) : String(v)]);
  }
  return out;
}
function kvTable(pairs) {
  return el('div', { class: 'scroll', style: { 'max-height': '320px' } }, el('table', { class: 'dt' }, el('tbody', null, pairs.map(function (p) { return el('tr', null, el('td', { text: human(p[0]) }), el('td', { class: 'num', text: p[1] })); }))));
}
function viewData(root) {
  root.appendChild(el('h1', { text: 'Data and checks' }));
  // sources
  const sc = el('div', { class: 'card' }, el('h2', { text: 'Sources' }), el('div', { class: 'sub', text: 'Every raw file is checksummed against the manifest before the pipeline reads it.' }));
  if (!D.sources) sc.appendChild(missingBox('the manifest lock file.'));
  else sc.appendChild(dataTable({ rows: D.sources, pageSize: 60, cols: [
    { key: 'source_id', label: 'Source' }, { key: 'version', label: 'Version' },
    { key: 'licence', label: 'Licence', render: function (s) { return s.share_alike ? el('span', null, s.licence + ' ', chip('share-alike')) : s.licence; }, tip: 'share-alike' },
    { key: 'access_date', label: 'Accessed' }, { key: 'build', label: 'Build', tip: 'genome build' },
    { key: 'n_files', label: 'Files', num: true }, { key: 'bytes', label: 'Size', num: true, render: function (s) { return fmtBytes(s.bytes); } },
  ] }));
  root.appendChild(sc);
  root.appendChild(note('Where each raw dataset came from, under what licence, which version, when it was fetched and how big it is.',
    'A licence string is this project\'s reading of the publisher\'s terms, not legal advice. Storage locations are deliberately not shown. Share-alike sources feed only the separately labelled pharmacology layer (and, through Open Targets, some tractability buckets whose status is unresolved).'));

  // sensitivity
  const sens = (REP.loci || {}).sensitivity_to_window_kb;
  const sh = el('div');
  root.appendChild(chartCard('How many loci? It depends on the merging window',
    'Number of loci produced when signals closer than the window are merged. Dashed line: the window this build uses.',
    sh, sens ? el('div', { class: 'legend' },
      el('span', { class: 'item' }, sv('svg', { width: 22, height: 12 }, sv('line', { x1: 0, x2: 22, y1: 6, y2: 6, stroke: 'var(--s1)', 'stroke-width': 2 }), sv('circle', { cx: 11, cy: 6, r: 4, fill: 'var(--s1)' })), 'Distance only'),
      el('span', { class: 'item' }, sv('svg', { width: 22, height: 12 }, sv('line', { x1: 0, x2: 22, y1: 6, y2: 6, stroke: 'var(--s2)', 'stroke-width': 2 }), sv('rect', { x: 7, y: 2, width: 8, height: 8, fill: 'var(--s2)' })), 'Distance + shared-variant linking')) : null,
    sens ? function () {
      const ks = Object.keys(sens.distance_only).map(Number).sort(function (a, b) { return a - b; });
      return dataTable({ rows: ks.map(function (k) { return { w: k, a: sens.distance_only[k], b: (sens.distance_and_shared_variants || {})[k] }; }), cols: [
        { key: 'w', label: 'Window (kb)', num: true }, { key: 'a', label: 'Loci, distance only', num: true }, { key: 'b', label: 'Loci, distance + shared variants', num: true }] });
    } : null));
  if (sens) { drawSens(sh, sens, REP.loci.window_kb); onResize = function () { drawSens(sh, sens, REP.loci.window_kb); }; }
  else sh.appendChild(missingBox('the locus report (data/loci/report.json).'));
  root.appendChild(note([T('window sensitivity', 'Window sensitivity'), ': the same signals give very different locus counts as the merging distance changes. Linking signals that share a variant merges a few more at small windows.'],
    'There is no correct window. The count this project uses is a convention chosen for reporting; papers on the same data report different numbers for the same reason. Distance is a stand-in for linkage between variants, which is what really defines an association.'));

  // consistency
  const cc = el('div', { class: 'card' }, el('h2', null, T('parsing consistency check', 'Parsing consistency check')), el('div', { class: 'sub', text: 'Yap 2018 compared with four Pan-UK Biobank files describing the same men. Agreement shows the files were parsed the same way.' }));
  const cons = REP.consistency;
  if (!cons) cc.appendChild(missingBox('not run yet (data/consistency/report.json not found).'));
  else {
    const rows = [];
    Object.keys(cons).sort().forEach(function (ds) {
      const d = cons[ds];
      if (!d || typeof d !== 'object') return;
      Object.keys(d).forEach(function (part) {
        const x = d[part];
        if (!x || typeof x !== 'object' || x.yap_variants_compared == null) return;
        const a = x.allele_check || {};
        rows.push({ ds: ds, part: human(part), n: x.yap_variants_compared, confirmed: a.confirmed, conflict: a.conflict, unchecked: a.unchecked, cf: x.conflict_fraction, freq: x.frequency_agreement, both: x.variants_significant_in_both, sign: x.sign_agreement_among_those, exp: x.expected_sign_relative_to_yap, rho: x.rank_correlation_of_z_all_confirmed });
      });
    });
    function pct(v, d) { return v == null ? null : (v * 100).toFixed(d == null ? 2 : d) + '%'; }
    cc.appendChild(dataTable({ rows: rows, pageSize: 20, cols: [
      { key: 'ds', label: 'Compared file' }, { key: 'part', label: 'Chromosomes' },
      { key: 'n', label: 'Variants compared', num: true }, { key: 'confirmed', label: 'Alleles confirmed', num: true },
      { key: 'conflict', label: 'Allele conflicts', num: true }, { key: 'cf', label: 'Conflict share', num: true, render: function (r) { return pct(r.cf, 3); } },
      { key: 'unchecked', label: 'Unchecked', num: true },
      { key: 'freq', label: 'Frequency agreement', num: true, render: function (r) { return pct(r.freq); } },
      { key: 'both', label: 'Significant in both', num: true },
      { key: 'sign', label: 'Effect sign as expected', num: true, render: function (r) { return pct(r.sign); } },
      { key: 'exp', label: 'Expected sign', num: true }, { key: 'rho', label: 'Rank correlation of z', num: true, digits: 3 },
    ] }));
    cc.appendChild(el('details', null, el('summary', { text: 'All fields of the consistency report' }), kvTable(flatten(cons))));
  }
  root.appendChild(cc);
  root.appendChild(note('Whether two independently parsed files about the same people tell the same story variant by variant: same alleles, same allele frequencies, effects pointing the expected way.',
    ['This is a check on parsing, never ', T('replication', 'replication'), ': the participants are the same, so agreement is expected and proves nothing about biology. Files where no expected sign is listed code the trait as a category that has no single direction. "Unchecked" variants (mostly rare ones absent from the other file) are not confirmed either way.']));

  // normalization
  const nc = el('div', { class: 'card' }, el('h2', { text: 'Normalization reports' }), el('div', { class: 'sub', text: 'Row counts and counted drops for each normalized dataset, as written by the normalization stage.' }));
  const names = Object.keys(D.normalization || {});
  if (!names.length) nc.appendChild(missingBox('no normalization reports found.'));
  names.forEach(function (n) {
    nc.appendChild(el('details', null, el('summary', null, el('b', { text: n }), D.normalization[n] && D.normalization[n].rows_written != null ? ' · ' + fmtInt(D.normalization[n].rows_written) + ' rows written' : ''), kvTable(flatten(D.normalization[n] || {}))));
  });
  root.appendChild(nc);
  root.appendChild(note(['What each parser read and wrote: rows in, rows out, rows that could not be converted between ', T('genome build', 'genome builds'), ' by ', T('liftover', 'liftover'), ', and similar counts.'],
    'These counts show that nothing was dropped silently; they do not show that the source data is right. Open a dataset to see its numbers.'));

  // gene-evidence parameters
  const gp = el('div', { class: 'card' }, el('h2', { text: 'Rules behind the tiers, and how fragile they are' }));
  const gr = REP.genetic;
  if (!gr) gp.appendChild(missingBox('the genetic evidence report.'));
  else {
    gp.appendChild(kvTable(flatten(gr.parameters || {})));
    const tc = (gr.gene_genetic || {}).tier_counts_by_l2g_threshold;
    if (tc) {
      gp.appendChild(el('h3', { text: 'Genes per genetic tier at different L2G cuts' }));
      gp.appendChild(dataTable({ rows: Object.keys(tc).sort().map(function (k) { return Object.assign({ t: k }, tc[k]); }), cols: [
        { key: 't', label: 'L2G cut' }, { key: 'G1', label: 'G1', num: true }, { key: 'G2', label: 'G2', num: true }, { key: 'G3', label: 'G3', num: true }, { key: 'G4', label: 'G4', num: true }] }));
    }
    if (gr.burden) gp.appendChild(el('p', { class: 'small', text: 'Rare-variant burden evidence: ' + fmtInt(gr.burden.rows_kept) + ' of ' + fmtInt(gr.burden.rows_in_source) + ' source rows are for baldness, so that evidence type is empty. Absence is not evidence against any gene.' }));
  }
  root.appendChild(gp);
  root.appendChild(note('The thresholds that turn scores into tiers, and how the tier counts move when the main threshold moves.',
    'The G1 count changes by about a quarter either way across reasonable cuts, so tier membership near the boundary is not stable. The thresholds are conventions, not tests.'));

  // build info
  const bi = el('div', { class: 'card' }, el('h2', { text: 'About this file' }));
  bi.appendChild(el('p', { class: 'small', text: 'Built by aga.report.run() from the tables on disk. It makes no network requests; citations are ordinary links you may choose to open.' }));
  const ne = D.meta.not_embedded || {};
  bi.appendChild(kvTable(flatten({ 'not embedded (to keep the file small)': ne, glossary: D.meta.glossary || {}, 'pharmacology layer included': String(!!CH) })));
  if ((D.meta.missing || []).length) bi.appendChild(el('p', { class: 'small', text: 'Inputs not found at build time: ' + D.meta.missing.map(function (m) { return m.path; }).join(', ') }));
  if (CH && CH.licence_note) bi.appendChild(el('details', { class: 'sa', style: { padding: '8px', 'border-radius': '6px' } }, el('summary', null, el('span', { class: 'sa-label', text: CH.licence }), ' Licence note for the pharmacology layer'), el('pre', { class: 'plain', text: CH.licence_note })));
  root.appendChild(bi);
}
function drawSens(holder, sens, used) {
  clear(holder);
  const ks = Object.keys(sens.distance_only).map(Number).sort(function (a, b) { return a - b; });
  const series = [['Distance only', sens.distance_only, 'var(--s1)', 'c'], ['Distance + shared variants', sens.distance_and_shared_variants || {}, 'var(--s2)', 's']];
  const W = Math.max(520, Math.min(860, holder.clientWidth || 800)), H = 300, L = 56, R = 24, TOP = 20, BOT = H - 46;
  let max = 0;
  for (const s of series) for (const k of ks) if (s[1][k] > max) max = s[1][k];
  const step = max > 600 ? 200 : max > 200 ? 100 : max > 50 ? 20 : 5, top = Math.ceil(max / step) * step || 1;
  function X(i) { return L + (ks.length === 1 ? 0.5 : i / (ks.length - 1)) * (W - L - R); }
  function Y(v) { return BOT - v / top * (BOT - TOP); }
  const svg = sv('svg', { width: W, height: H, role: 'img', 'aria-label': 'Line chart of locus count against merging window. Use the table view for the values.' });
  for (let v = 0; v <= top; v += step) {
    svg.appendChild(sv('line', { class: 'grid', x1: L, x2: W - R, y1: Y(v), y2: Y(v) }));
    svg.appendChild(sv('text', { x: L - 6, y: Y(v) + 4, 'text-anchor': 'end', text: fmtInt(v) }));
  }
  svg.appendChild(sv('line', { class: 'axis', x1: L, x2: W - R, y1: BOT, y2: BOT }));
  ks.forEach(function (k, i) { svg.appendChild(sv('text', { x: X(i), y: BOT + 16, 'text-anchor': 'middle', text: k + ' kb' })); });
  svg.appendChild(sv('text', { x: (L + W - R) / 2, y: H - 6, 'text-anchor': 'middle', text: 'Merging window (signals closer than this are one locus; evenly spaced, not to scale)' }));
  svg.appendChild(sv('text', { x: 12, y: (TOP + BOT) / 2, transform: 'rotate(-90 12 ' + ((TOP + BOT) / 2) + ')', 'text-anchor': 'middle', text: 'Number of loci' }));
  const ui = ks.indexOf(Number(used));
  if (ui >= 0) {
    svg.appendChild(sv('line', { class: 'ref', x1: X(ui), x2: X(ui), y1: TOP, y2: BOT }));
    svg.appendChild(sv('text', { x: X(ui) + 5, y: TOP + 10, text: 'window used: ' + used + ' kb → ' + fmtInt((sens.distance_and_shared_variants || sens.distance_only)[used]) + ' loci' }));
  }
  series.forEach(function (s) {
    const pts = ks.map(function (k, i) { return s[1][k] == null ? null : [X(i), Y(s[1][k])]; }).filter(Boolean);
    if (!pts.length) return;
    svg.appendChild(sv('path', { d: 'M' + pts.map(function (p) { return p[0].toFixed(1) + ' ' + p[1].toFixed(1); }).join('L'), fill: 'none', stroke: s[2], 'stroke-width': 2, 'stroke-linejoin': 'round', 'stroke-linecap': 'round' }));
    pts.forEach(function (p) {
      svg.appendChild(s[3] === 'c' ? sv('circle', { cx: p[0], cy: p[1], r: 4.5, fill: s[2], stroke: 'var(--surface)', 'stroke-width': 2 })
        : sv('rect', { x: p[0] - 4, y: p[1] - 4, width: 8, height: 8, fill: s[2], stroke: 'var(--surface)', 'stroke-width': 2 }));
    });
  });
  if (series[0][1][ks[0]] != null) svg.appendChild(sv('text', { class: 'lab', x: X(0) + 8, y: Y(series[0][1][ks[0]]) - 6, text: fmtInt(series[0][1][ks[0]]) }));
  if (series[1][1][ks[0]] != null && series[1][1][ks[0]] !== series[0][1][ks[0]]) svg.appendChild(sv('text', { class: 'lab', x: X(0) + 8, y: Y(series[1][1][ks[0]]) + 16, text: fmtInt(series[1][1][ks[0]]) }));
  const cross = sv('line', { class: 'axis', y1: TOP, y2: BOT, visibility: 'hidden' });
  svg.appendChild(cross);
  svg.addEventListener('pointermove', function (e) {
    const r = svg.getBoundingClientRect(), x = e.clientX - r.left;
    let bi = 0;
    ks.forEach(function (k, i) { if (Math.abs(X(i) - x) < Math.abs(X(bi) - x)) bi = i; });
    cross.setAttribute('x1', X(bi)); cross.setAttribute('x2', X(bi)); cross.setAttribute('visibility', 'visible');
    showTip(e, tipBox('Window ' + ks[bi] + ' kb', series.map(function (s) { return [s[0], fmtInt(s[1][ks[bi]])]; })));
  });
  svg.addEventListener('pointerleave', function () { hideTip(); cross.setAttribute('visibility', 'hidden'); });
  holder.appendChild(svg);
}

// ---------------------------------------------------------------- view: glossary
function viewGlossary(root, key) {
  root.appendChild(el('h1', { text: 'Glossary' }));
  root.appendChild(el('div', { class: 'sub', text: 'Plain-language definitions from docs/glossary.md, plus terms this dashboard uses that the file does not define yet. Each says how the idea can mislead.' }));
  const body = el('div');
  const search = el('input', { type: 'search', placeholder: 'Filter terms…', 'aria-label': 'Filter glossary' });
  let target = null;
  function draw() {
    clear(body);
    const q = search.value.trim().toLowerCase();
    let section = null, card = null;
    for (const g of D.glossary || []) {
      if (q && (g.term + ' ' + g.text).toLowerCase().indexOf(q) < 0) continue;
      if (g.section !== section) { section = g.section; card = el('div', { class: 'card' }, el('h2', { text: section || 'Terms' })); body.appendChild(card); }
      const hit = key && g.keys.indexOf(key) >= 0;
      const p = el('p', { style: hit ? { background: 'var(--wash)', padding: '6px', 'border-radius': '6px', outline: '2px solid var(--axis)' } : null }, el('b', { text: g.term + '. ' }), md(g.text));
      if (hit) target = p;
      card.appendChild(p);
    }
    if (!body.firstChild) body.appendChild(el('div', { class: 'sub', text: 'No term matches.' }));
  }
  search.addEventListener('input', draw);
  root.appendChild(el('div', { class: 'filters' }, search));
  root.appendChild(body);
  draw();
  if (target && target.scrollIntoView) target.scrollIntoView({ block: 'center' });
}

// ---------------------------------------------------------------- shell and routing
const TABS = [['overview', 'Overview'], ['map', 'Genome map'], ['region', 'Regions'], ['candidates', 'Candidates'], ['regrowth', 'Regrowth evidence'], ['data', 'Data and checks'], ['glossary', 'Glossary']];
const app = document.getElementById('app');
const main = el('main');
const nav = el('nav', { class: 'tabs', 'aria-label': 'Views' });
let onResize = null;

function headerSearch() {
  const hits = el('div', { class: 'hits', style: { display: 'none' } });
  const input = el('input', { type: 'search', placeholder: 'Jump to gene…', 'aria-label': 'Jump to gene' });
  function find() {
    const q = input.value.trim().toLowerCase();
    if (!q || !CAND) return [];
    const a = [], b = [];
    for (const c of CAND) {
      const s = c.symbol.toLowerCase();
      if (s === q || c.gene_id.toLowerCase() === q) a.unshift(c);
      else if (s.indexOf(q) === 0) a.push(c);
      else if (s.indexOf(q) > 0) b.push(c);
    }
    return a.concat(b).slice(0, 12);
  }
  function draw() {
    const r = find();
    clear(hits);
    hits.style.display = r.length ? 'block' : 'none';
    r.forEach(function (c) {
      hits.appendChild(el('a', { href: '#/gene/' + c.gene_id, onclick: function () { input.value = ''; hits.style.display = 'none'; } },
        el('b', { text: c.symbol }), ' ', el('span', { class: 'sub small', text: (c.genetic_tier || 'no genetic') + ' · ' + (c.regrowth_best_tier || 'no regrowth') + ' · chr' + c.chrom })));
    });
  }
  input.addEventListener('input', draw);
  window.addEventListener('hashchange', function () { hits.style.display = 'none'; });
  document.addEventListener('click', function (e) { if (!e.target.closest || !e.target.closest('.search')) hits.style.display = 'none'; });
  input.addEventListener('keydown', function (e) {
    if (e.key === 'Enter') { const r = find(); if (r.length) { location.hash = '#/gene/' + r[0].gene_id; input.value = ''; hits.style.display = 'none'; } }
    if (e.key === 'Escape') { hits.style.display = 'none'; }
  });
  return el('div', { class: 'search' }, input, hits);
}
function themeButton() {
  const modes = ['auto', 'light', 'dark'];
  let i = 0;
  const b = el('button', { type: 'button', text: 'Theme: auto', title: 'Switch between following the system, light and dark' });
  b.addEventListener('click', function () {
    i = (i + 1) % 3;
    if (modes[i] === 'auto') document.documentElement.removeAttribute('data-theme');
    else document.documentElement.setAttribute('data-theme', modes[i]);
    b.textContent = 'Theme: ' + modes[i];
  });
  return b;
}
function route() {
  hideTip();
  onResize = null;
  const parts = (location.hash || '#/overview').replace(/^#\/?/, '').split('/');
  const view = parts[0] || 'overview';
  const arg = parts.length > 1 ? decodeURIComponent(parts.slice(1).join('/')) : null;
  clear(nav);
  TABS.forEach(function (t) {
    const on = t[0] === view || (view === 'gene' && t[0] === 'candidates');
    nav.appendChild(el('a', { href: '#/' + t[0], class: on ? 'on' : null, 'aria-current': on ? 'page' : null, text: t[1] }));
  });
  clear(main);
  try {
    if (view === 'overview') viewOverview(main);
    else if (view === 'map') viewMap(main);
    else if (view === 'region') viewRegion(main, arg);
    else if (view === 'candidates') viewCandidates(main);
    else if (view === 'gene') viewGene(main, arg);
    else if (view === 'regrowth') viewRegrowth(main);
    else if (view === 'data') viewData(main);
    else if (view === 'glossary') viewGlossary(main, arg);
    else main.appendChild(missingBox('no view called "' + view + '".'));
  } catch (err) {
    main.appendChild(el('div', { class: 'missing' }, el('b', { text: 'This view failed to draw. ' }), String(err && err.stack || err)));
    if (window.__AGA_STRICT__) throw err;
  }
  if (window.scrollTo && view !== 'glossary') window.scrollTo(0, 0);
}
clear(app);
app.appendChild(el('header', { class: 'top' }, el('span', { class: 'brand', text: 'AGA targets' }), nav, headerSearch(), themeButton()));
app.appendChild(main);
app.appendChild(tip);
window.addEventListener('hashchange', route);
let resizeTimer = null;
window.addEventListener('resize', function () {
  if (resizeTimer) clearTimeout(resizeTimer);
  resizeTimer = setTimeout(function () { if (onResize) onResize(); }, 150);
});
window.__AGA_ROUTE__ = route;
window.__AGA_IDS__ = {
  genes: CAND ? CAND.map(function (c) { return c.gene_id; }) : [],
  regions: REGIONS ? REGIONS.map(function (r) { return r.region_id; }) : [],
};
route();
})();
