// Synchronized, orthographic C4′ traces. The main WebGL scene keeps its camera and representation.
import { el, fmt, saveBlob, slug } from './util.js';
import { dialog, select, field } from './ui.js';

const note = text => el('div', { class: 'desc', text });
const button = (text, onclick) => el('button', { class: 'btn small', text, onclick });
const row = (...nodes) => el('div', { class: 'row wrap cmp-row' }, ...nodes);
const number = n => Number.isFinite(n) ? fmt(n, 2) : '–';
const pairList = pairs => pairs.map(p => p.join('–')).join(', ') || 'none';

export function parseRegion(text, length) {
  const positions = new Set();
  for (const token of text.trim().split(/[,\s]+/).filter(Boolean)) {
    const match = /^(\d+)(?:-(\d+))?$/.exec(token);
    const first = Number(match?.[1]), last = Number(match?.[2] ?? first);
    if (!(first >= 1 && last >= first && last <= length)) throw Error(`Use positions 1–${length}, for example 2-5,8.`);
    for (let i = first; i <= last; i++) positions.add(i);
  }
  return [...positions].sort((a, b) => a - b);
}

function traces(report, model, mode, slider, highlight) {
  const a = report.reference.trace, b = model.structure_quality.trace, pos = report.positions;
  if (!b) return note('At least three shared C4′ atoms are required to superpose these models.');
  const canvas = el('canvas', { class: 'cmp-traces', width: 1600, height: 480, 'aria-label': 'Aligned C4′ backbone traces' });
  const ctx = canvas.getContext('2d');
  const all = a.concat(b);
  const center = [0, 1, 2].map(d => all.reduce((s, p) => s + p[d], 0) / all.length);
  const radius = Math.max(1, ...all.map(p => Math.hypot(...p.map((v, i) => v - center[i]))));
  let pitch = 0, yaw = 0, zoom = 1, drag = null;
  const blue = '#2467be', orange = '#c25816';
  function draw() {
    ctx.fillStyle = '#f5f8fc';
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    const scale = 204 * zoom / radius;
    function project(p, cx) {
      const [x, y, z] = p.map((v, i) => (v - center[i]) * scale);
      const depth = z * Math.cos(yaw) - x * Math.sin(yaw);
      return [cx + x * Math.cos(yaw) + z * Math.sin(yaw),
        242 - y * Math.cos(pitch) + depth * Math.sin(pitch), depth * Math.cos(pitch) + y * Math.sin(pitch)];
    }
    const lines = [], marks = [];
    function add(points, cx, color) {
      const projected = points.map(p => project(p, cx));
      projected.forEach(([x, y, z], i) => {
        if (i && pos[i] === pos[i - 1] + 1 && Math.hypot(...points[i].map((v, d) => v - points[i - 1][d])) <= 10)
          lines.push({ x, y, z, start: projected[i - 1], color, cx });
        if (highlight.has(pos[i])) marks.push({ x, y, color, cx });
      });
    }
    const split = mode.value === 'split';
    if (mode.value === 'morph') {
      const t = +slider.value / 100;
      add(a.map((p, i) => p.map((v, d) => v + t * (b[i][d] - v))), 800, '#7452ad');
    } else {
      add(a, split ? 400 : 800, blue);
      add(b, split ? 1200 : 800, orange);
    }
    ctx.lineCap = 'round';
    for (const cx of split ? [400, 1200] : [800]) {
      ctx.save();
      ctx.beginPath(); ctx.rect(cx - (split ? 400 : 800), 0, split ? 800 : 1600, 480); ctx.clip();
      for (const line of lines.filter(l => l.cx === cx).sort((u, v) => u.z - v.z)) {
        ctx.beginPath(); ctx.moveTo(...line.start.slice(0, 2)); ctx.lineTo(line.x, line.y);
        ctx.lineWidth = 13; ctx.strokeStyle = '#fff'; ctx.stroke();
        ctx.lineWidth = 9; ctx.strokeStyle = line.color; ctx.stroke();
      }
      for (const m of marks.filter(m => m.cx === cx)) {
        ctx.beginPath(); ctx.arc(m.x, m.y, 10, 0, Math.PI * 2);
        ctx.fillStyle = '#ffdf65'; ctx.fill(); ctx.lineWidth = 3; ctx.strokeStyle = m.color; ctx.stroke();
      }
      ctx.restore();
    }
    ctx.font = 'bold 25px sans-serif';
    if (mode.value === 'morph') {
      ctx.fillStyle = '#7452ad'; ctx.fillText(`Interpolation ${slider.value}%`, 18, 32);
    } else {
      ctx.fillStyle = blue; ctx.fillText(`A · ${report.reference.model}`, 18, 32);
      ctx.fillStyle = orange; ctx.fillText(`B · ${model.model}`, split ? 818 : 1480, 32);
    }
  }
  canvas.onpointerdown = e => { canvas.setPointerCapture(e.pointerId); drag = [e.clientX, e.clientY]; };
  canvas.onlostpointercapture = () => { drag = null; };
  canvas.onpointermove = e => {
    if (!drag) return;
    yaw += (e.clientX - drag[0]) / 90; pitch += (e.clientY - drag[1]) / 90;
    drag = [e.clientX, e.clientY]; draw();
  };
  canvas.onwheel = e => { e.preventDefault(); zoom = Math.max(.4, Math.min(5, zoom * Math.exp(-e.deltaY * .001))); draw(); };
  canvas.ondblclick = () => { pitch = yaw = 0; zoom = 1; draw(); };
  slider.oninput = draw;
  mode.onchange = () => { slider.hidden = mode.value !== 'morph'; draw(); };
  mode.onchange();
  return canvas;
}

// Only numeric columns, with empty fields for unavailable measurements.
export function comparisonCSV(report) {
  const columns = ['reference_model', 'model', 'global_rmsd_A', 'local_rmsd_A', 'centroid_shift_A',
    'tm_score_estimate', 'pair_f1', 'pairs_gained', 'pairs_lost', 'overlaps_per_1000', 'stacks',
    'h_bond_candidates', 'dg2d_kcal_mol', 'mfe_kcal_mol', 'ensemble_kcal_mol', 'confidence',
    'SHAPE_AUC', 'DMS_AUC', 'saxs_chi2', 'fret_chi2', 'map_cc', 'matched_c4', 'matched_c3',
    'stems_gained', 'stems_lost', 'hairpin_loops_gained', 'hairpin_loops_lost'];
  const rows = report.models.map(m => {
    const q = m.structure_quality;
    const values = { ...q, ...report.baseline_2d, ...m.experimental_consistency, reference_model: report.reference.model,
      model: m.model, pairs_gained: q.gained.length, pairs_lost: q.lost.length, h_bond_candidates: q.h_bond_candidates.length,
      stems_gained: q.stems_gained?.length, stems_lost: q.stems_lost?.length,
      hairpin_loops_gained: q.hairpin_loops_gained?.length, hairpin_loops_lost: q.hairpin_loops_lost?.length,
      confidence: m.prediction_confidence?.global };
    return columns.map(key => Number.isFinite(values[key]) ? values[key] : '').join(',');
  });
  return [columns.join(','), ...rows, ''].join('\r\n');
}

function modelTable(report, pick) {
  const labels = ['Model', 'RMSD Å', 'Local Å', 'TM est.', 'Pair F1', 'Overlaps / 1k', 'Stacks', 'H-bonds*', 'ΔG 2D', 'Confidence', 'Data'];
  const rows = report.models.map((model, k) => {
    const q = model.structure_quality;
    const data = Object.entries(model.experimental_consistency).map(([key, v]) => `${key} ${number(v)}`).join(' · ');
    return el('tr', {}, el('td', {}, button(String(model.model), () => pick(k))),
      ...[number(q.global_rmsd_A), number(q.local_rmsd_A), number(q.tm_score_estimate), number(q.pair_f1),
        number(q.overlaps_per_1000), q.stacks ?? '–', q.h_bond_candidates.length, number(q.dg2d_kcal_mol),
        number(model.prediction_confidence?.global), data || '–'].map(text => el('td', { class: 'num', text })));
  });
  return el('div', { class: 'wl-table' }, el('table', { class: 'table' },
    el('thead', {}, el('tr', {}, labels.map(text => el('th', { text })))), el('tbody', {}, rows)));
}

export function comparisonDialog(app, initial = app.ens) {
  const ens = app.ens;
  const available = [...app.ensembles.values()].filter(e => e.nRes === ens.nRes);
  const target = select(available.map(e => ({ value: e.id, label: e.name })), initial.id);
  const choices = e => e.conformations.map((c, k) => ({ value: String(k), label: `${k + 1} · ${c.label}` }));
  const ref = select(choices(ens), String(app.state.conf));
  const region = el('input', { class: 'input', placeholder: 'e.g. 2-5,8', 'aria-label': 'Region',
    value: [...app.state.selection].map(i => i + 1).join(',') });
  const result = el('div');
  const mode = select([{ value: 'split', label: 'Side by side' }, { value: 'overlay', label: 'Superpose' },
    { value: 'morph', label: 'Morph' }], 'split', { 'aria-label': 'Display mode' });
  const slider = el('input', { type: 'range', value: 50, min: 0, max: 100, 'aria-label': 'Interpolation' });
  let report, serial = 0;
  const d = dialog({ title: 'Compare conformations and evaluate quality', width: 990,
    body: b => b.append(note(`A · ${ens.name}  /  Match equal-length RNAs by sequence position. Select at least three positions for a local fit.`),
      row(field('Reference A', ref), field('Ensemble B', target), field('Region (1-based)', region), button('Apply', load)), result),
    actions: [{ label: 'Close', close: true },
      { id: 'csv', label: 'Model table (CSV)', action: () => saveBlob(new Blob([comparisonCSV(report)], { type: 'text/csv' }),
        `${slug(ens.name)}_comparison.csv`) },
      { id: 'export', label: 'Save report (JSON)', primary: true, action: () =>
      saveBlob(new Blob([JSON.stringify(report, null, 2)], { type: 'application/json' }), `${slug(ens.name)}_comparison.json`) }] });
  function render(other) {
    const k0 = other === ens && ens.n > 1 ? (+ref.value + 1) % ens.n : 0;
    const model = select(choices(other), String(k0), { 'aria-label': 'Model B' });
    const body = el('div');
    const markers = new Set([...report.region, ...(report.variants || []).map(v => v.pos)]);
    const focus = positions => {
      d.close(); app.goTo(+ref.value, { animate: false });
      app.select(positions.map(p => p - 1)); app.console.run('zoom sele', { echo: false });
    };
    const draw = () => {
      const m = report.models[+model.value], q = m.structure_quality, a = report.reference;
      const edits = (q.edited_sites || []).map(v => button(
        `${v.from}${v.pos}→${v.to} · shift ${number(v.displacement_A)} Å · local ${number(v.local_rmsd_5nt_A)} Å`, () => focus([v.pos])));
      const stemLabel = s => `${s[0].join('–')} to ${s[s.length - 1].join('–')}`;
      const stemList = stems => stems.map(stemLabel).join(', ') || 'none';
      const moves = (q.largest_moves || []).map(p => button(`${a.sequence[p - 1]}${p} · ${number(q.displacement_A[p - 1])} Å`, () => focus([p])));
      body.replaceChildren(traces(report, m, mode, slider, markers),
        note('Drag to rotate both traces. Scroll to zoom and double-click to reset. Gold marks the region and edited sites. Morph is a geometric interpolation.'),
        row(el('b', { text: `RMSD ${number(q.global_rmsd_A)} Å · Local ${number(q.local_rmsd_A)} Å · Centroid shift ${number(q.centroid_shift_A)} Å` }),
          report.region.length ? button('Zoom to region in A', () => focus(report.region)) : null),
        ...(edits.length ? [row('Edited sites · local fit up to 5 nt', ...edits)] : []),
        el('pre', { class: 'cmp-sequence', text: `A  ${a.sequence}\n   ${a.dbn}\nB  ${report.sequence}\n   ${m.dbn}` }),
        note(`Pairs gained · ${pairList(q.gained)}   /   Lost · ${pairList(q.lost)}`),
        ...(q.pair_type_changes.length ? [note('Changed pairs · ' + q.pair_type_changes.map(c =>
          `${c.positions.join('–')} ${c.from} → ${c.to}`).join(', '))] : []),
        note(`Stems ${a.stems.length} → ${q.stems.length}   /   Hairpins ${pairList(a.hairpin_loops)} → ${pairList(q.hairpin_loops)}`),
        ...(q.stems_gained?.length || q.stems_lost?.length ? [
          note(`Stem runs (outer to inner pair) · Gained ${stemList(q.stems_gained)} / Lost ${stemList(q.stems_lost)}`)] : []),
        ...(q.reference_stems?.length ? [el('details', {}, el('summary', { text: 'Reference stem movements' }),
          ...q.reference_stems.map((s, i) => row(button(stemLabel(a.stems[i]), () => focus(a.stems[i].flat())),
            note(`Centroid shift ${number(s.centroid_shift_A)} Å · local RMSD ${number(s.local_rmsd_A)} Å`))))] : []),
        ...(q.shifted_regions?.length ? [note('Regions moving over 3 Å · ' + pairList(q.shifted_regions))] : []),
        ...(moves.length ? [row('Largest shifts in A', ...moves)] : []));
    };
    model.onchange = draw;
    const energy = report.baseline_2d;
    result.replaceChildren(row('Model B', model, mode, slider), body,
      el('div', { class: 'section-title', text: 'All models in B' }),
      note(energy.unavailable || `Unconstrained at 37 °C · MFE ${number(energy.mfe_kcal_mol)} · Ensemble ${number(energy.ensemble_kcal_mol)} kcal/mol`),
      modelTable(report, k => { model.value = String(k); draw(); body.scrollIntoView({ block: 'nearest' }); }),
      note('* Candidate H-bonds. Dashes indicate unavailable measurements.'),
      el('details', {}, el('summary', { text: 'Methods and limitations' }), ...report.methods.map(note)));
    draw();
  }
  async function load() {
    const id = ++serial;
    d.buttons.csv.disabled = d.buttons.export.disabled = true;
    result.replaceChildren(note('Computing fits and model quality…'));
    try {
      const other = app.ensembles.get(target.value);
      const parts = e => ({ probing: e.probing, expdata: { fit: e.expdata?.fit } });
      const request = { reference: +ref.value, region: parseRegion(region.value, ens.nRes), parts: parts(ens),
        ...(ens.serverId ? { document: ens.serverId } : { doc: ens.doc }) };
      if (other !== ens) Object.assign(request, other.serverId ? { other: other.serverId } : { other_doc: other.doc }, { other_parts: parts(other) });
      const data = await app.api.post('/api/comparison', request);
      if (serial !== id || !d.dlg.open) return;
      report = data;
      render(other);
      d.buttons.csv.disabled = d.buttons.export.disabled = false;
    } catch (err) { if (id === serial) result.replaceChildren(note(err.message)); }
  }
  region.oninput = () => { serial++; d.buttons.csv.disabled = d.buttons.export.disabled = true; result.replaceChildren(note('Apply the region to update the report.')); };
  region.onkeydown = e => { if (e.key === 'Enter') load(); };
  ref.onchange = target.onchange = load;
  load();
}
