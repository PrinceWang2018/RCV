// RNA–protein docking (experimental, 0.7.8): a protein the user supplies against the conformations RCV
// holds for one RNA. Like the compound screening this is a page of its own (Tools ▸ RNA–protein docking…),
// not a part of the main layout: a run is long, has many settings, and the main window stays as it is.
//
// Four cards — RNA, protein, parameters, run — then the result: which conformation the protein binds, the
// ranked poses with the interface numbers a docking paper reports, the footprint over the sequence with
// the mapping score against an expected motif, and what the complex does to the stability and the
// reliability of the RNA.
//
// Every number is a ranking of poses measured on the benchmark in the user guide; nothing here is an
// affinity, and a pose is not a claim that this protein binds this RNA. Server side: rcv/rnpdock.py;
// engine: rnafold3d.rnp.
import { el, fmt, saveBlob, loadPref, savePref } from './util.js';
import { icon } from './icons.js';
import { toast, field, select, askConfirm } from './ui.js';

// What the docking was measured at (docs/RNP_DOCKING.md). One place, so it cannot go stale in three.
export const MEASURED = {
  warning: 'A ranking of poses, not an affinity and not a prediction that this protein binds this RNA.',
  benchmark: 'on 15 splicing factors with their intron elements: with both molecules from the experimental '
    + 'complex the answer is right at rank 1 for 11 of 15; with the RNA predicted from its sequence, for 3 '
    + 'of 15 — there the predicted RNA, not the docking, is usually the limit',
  footprint: 'the footprint holds up where the pose does not: on predicted RNA it lands on the experimental '
    + 'interface with a median F1 of 0.97, so read which nucleotides are covered rather than the pose',
  split: 'stems are held rigid and loops are re-sampled against the bound protein; the interface numbers '
    + 'are reported for the two parts separately',
  conformation: 'choosing among conformations is the weakest step: on predicted RNA the best-scoring one '
    + 'was the nearest to the bound RNA in only 4 of 14 — read the whole table, not just its first row',
};
const EXH = { quick: 'Quick (a first look)', standard: 'Standard', thorough: 'Thorough' };
const POLL = 1500;

export function openRnpDock(app) {
  if (!app.ens) { toast('Open or predict an RNA first.', 'error', 'RNA–protein docking'); return null; }
  if (!app.api.online) { toast('Docking needs the local RCV engine.', 'error', 'RNA–protein docking'); return null; }
  app.rnpdock = app.rnpdock || new RnpDockWindow(app);
  app.rnpdock.show();
  return app.rnpdock;
}

class RnpDockWindow {
  constructor(app) {
    this.app = app;
    this.prefs = loadPref('rnpdock', {});
    this.protein = null;
    this.job = null;
    this.results = null;
    this.root = document.getElementById('rnppage');
    if (!this.root) {
      this.root = el('div', { class: 'welcome scr-page', id: 'rnppage', hidden: true });
      document.body.append(this.root);
    }
    this._build();
    app.on('ensemble', () => { if (this.app.page === 'rnpdock') this._fillConformations(); });
  }

  show() { this._fillConformations(); this.app.showPage('rnpdock'); }

  close() { this.app.showPage('viewer'); }

  // ---------------------------------------------------------------- layout
  _build() {
    const app = this.app;
    const top = el('header', { class: 'wl-top' },
      el('div', { class: 'brand' }, icon('flask'),
        el('span', { class: 'brand-name', text: 'RNA–protein docking' }),
        el('span', { class: 'badge warn', text: 'experimental' })),
      el('span', { class: 'grow' }),
      el('button', { class: 'btn ghost', onclick: () => import('./dialogs.js').then(m => m.userGuideDialog(app)) }, icon('book'), 'User guide'),
      el('button', { class: 'btn', onclick: () => this.close() }, icon('prev'), 'Back to the viewer'));
    this.note = el('div', { class: 'scr-note' },
      el('p', { text: MEASURED.warning }),
      el('ul', {}, el('li', { text: MEASURED.benchmark }), el('li', { text: MEASURED.footprint }),
        el('li', { text: MEASURED.split })));
    this.cards = el('div', { class: 'scr-cards' },
      this._rnaCard(), this._proteinCard(), this._paramCard(), this._runCard());
    this.out = el('section', { class: 'wl-card scr-results', hidden: true });
    const main = el('main', { class: 'wl-main scr-main' },
      el('div', { class: 'wl-hero' },
        el('h1', { text: 'Which conformation of this RNA does the protein bind, and where' }),
        el('p', { text: 'The helices of the RNA are held rigid and its loops and free ends are re-sampled against the protein, because that is the part that moves — and the part a binding protein reads.' })),
      this.note, this.cards, this.out);
    this.root.replaceChildren(top, main);
  }

  _head(n, title, sub) {
    return el('div', { class: 'wl-card-head' }, el('span', { class: 'wl-badge', translate: 'no', text: n }),
      el('div', {}, el('h2', { text: title }), el('p', { text: sub })));
  }

  // ---------------------------------------------------------------- 1 the RNA
  _rnaCard() {
    this.which = select([
      { value: 'all', label: 'every conformation (the answer to "which one binds")' },
      { value: 'shown', label: 'only the conformation shown in the main window' },
      { value: 'top', label: 'the first five of the prediction' },
    ], this.prefs.which || 'all', { 'aria-label': 'Conformations to dock' });
    this.which.addEventListener('change', () => this._estimate());
    this.siteMode = select([
      { value: 'any', label: 'anywhere on the RNA (a blind search)' },
      { value: 'selection', label: 'only poses that touch the selection in the main window' },
    ], 'any', { 'aria-label': 'Where to dock' });
    this.siteMode.addEventListener('change', () => this._rnaInfo());
    this.rnaInfo = el('div', { class: 'desc' });
    return el('section', { class: 'wl-card' },
      this._head(1, 'RNA', 'the open ensemble: its helices stay rigid, its loops do not'),
      el('div', { class: 'grid2' }, field('Conformations', this.which), field('Where', this.siteMode)),
      this.rnaInfo);
  }

  _fillConformations() { this._rnaInfo(); this._estimate(); }

  _rnaInfo() {
    const ens = this.app.ens;
    if (!ens) return;
    const dbn = ens.conformations[this.app.state?.conf ?? 0]?.dbn || '';
    const paired = [...dbn].filter(c => c !== '.' && c !== '-').length;
    const sel = this.app.state?.selection?.size || 0;
    const bits = [`${ens.residues.length} nucleotides`, `${ens.conformations.length} conformations`];
    if (paired) bits.push(`${paired} paired in the conformation shown, ${ens.residues.length - paired} in loops or free ends`);
    if (this.siteMode.value === 'selection') {
      bits.push(sel ? `${sel} nucleotides selected` : 'nothing is selected in the main window yet');
    }
    this.rnaInfo.replaceChildren(el('span', { text: bits.join(' · ') }));
  }

  conformationList() {
    const n = this.app.ens?.conformations.length || 1;
    if (this.which.value === 'shown') return [this.app.state?.conf ?? 0];
    if (this.which.value === 'top') return [...Array(Math.min(5, n)).keys()];
    return [...Array(n).keys()];
  }

  // ---------------------------------------------------------------- 2 the protein
  _proteinCard() {
    this.protBtn = el('button', { class: 'btn', onclick: () => this._chooseProtein() }, icon('open'), 'Choose a protein structure…');
    this.protInfo = el('div', { class: 'desc', text: 'A PDB or mmCIF file: one domain or a few, with its metal ions if it has them (a zinc finger without its zinc is a different molecule). The protein is docked as the file draws it — it stays rigid, so give it in the shape you expect it to bind in. An AlphaFold model of the domain works.' });
    this.protFile = el('input', { type: 'file', accept: '.pdb,.cif,.mmcif,.ent,.gz', hidden: true });
    this.protFile.addEventListener('change', () => this._uploadProtein());
    this.chainRow = el('div', { class: 'desc', hidden: true });
    return el('section', { class: 'wl-card' },
      this._head(2, 'Protein', 'the partner to dock'),
      el('div', { class: 'row' }, this.protBtn), this.protInfo, this.chainRow, this.protFile);
  }

  async _chooseProtein() {
    const app = this.app;
    if (app.native?.available()) {
      const paths = await app.native.chooseFiles('structures').catch(() => null);
      if (!paths || !paths.length) return;
      this.path = paths[0];
      await this._loadProtein(() => app.api.raw('POST', '/api/rnpdock/protein', null,
        { 'X-Path': encodeURIComponent(paths[0]) }));
      return;
    }
    this.path = null;
    this.protFile.click();
  }

  // Read the same file again with only the chains the user ticked (either source).
  _reload(chains) {
    const app = this.app;
    const headers = { 'X-Chains': encodeURIComponent(chains.join(',')) };
    if (this.path) {
      return this._loadProtein(() => app.api.raw('POST', '/api/rnpdock/protein', null,
        { ...headers, 'X-Path': encodeURIComponent(this.path) }));
    }
    if (this.protFile.files[0]) return this._uploadProtein(chains);
    toast('Choose the file again to change the chains.', 'error', 'RNA–protein docking');
    return null;
  }

  _uploadProtein(chains) {
    const f = this.protFile.files[0];
    if (!f) return;
    this._loadProtein(async () => this.app.api.raw('POST', '/api/rnpdock/protein', await f.arrayBuffer(),
      { 'Content-Type': 'application/octet-stream', 'X-Name': encodeURIComponent(f.name),
        ...(chains ? { 'X-Chains': encodeURIComponent(chains.join(',')) } : {}) }));
  }

  async _loadProtein(request) {
    this.protInfo.replaceChildren(el('span', { class: 'muted', text: 'reading the protein…' }));
    try {
      const res = await (await request()).json();
      this.protein = res;
      const bits = [`${res.residues} residues`, `${res.atoms} atoms`,
        `net charge ${res.net_charge > 0 ? '+' : ''}${fmt(res.net_charge, 1)}`,
        `${res.basic_residues} Arg/Lys, ${res.acidic_residues} Asp/Glu`];
      if (res.metals?.length) bits.push(res.metals.join(', '));
      this.protInfo.replaceChildren(
        el('div', {}, el('b', { text: res.name }), ` · chains ${res.chains_used.join(', ')}`),
        el('div', { class: 'muted', text: bits.join(' · ') }),
        el('div', { class: 'muted small', translate: 'no', text: res.sequence_preview }),
        res.net_charge < 0 ? el('div', { class: 'bad', text: 'This domain is negatively charged overall, which is unusual for an RNA-binding protein: check that you gave the right chains.' }) : '');
      this._chains(res);
      this._estimate();
    } catch (err) {
      this.protein = null;
      this.protInfo.replaceChildren(el('span', { class: 'bad', text: err.message }));
    }
  }

  _chains(res) {
    const other = (res.chains_in_file || []).filter(c => c.kind === 'protein');
    if (other.length < 2) { this.chainRow.hidden = true; return; }
    const boxes = other.map(c => {
      const cb = el('input', { type: 'checkbox', checked: res.chains_used.includes(c.chain) ? true : null });
      cb.dataset.chain = c.chain;
      return el('label', { class: 'chip' }, cb, ` ${c.chain} (${c.residues} aa)`);
    });
    const apply = el('button', { class: 'btn ghost', onclick: () => {
      const want = boxes.map(b => b.firstChild).filter(cb => cb.checked).map(cb => cb.dataset.chain);
      if (!want.length) { toast('Choose at least one chain.', 'error', 'RNA–protein docking'); return; }
      this._reload(want);
    } }, 'Use these chains');
    this.chainRow.hidden = false;
    this.chainRow.replaceChildren(el('div', { class: 'muted', text: 'This file holds several protein chains:' }),
      el('div', { class: 'row' }, ...boxes, apply));
  }

  // ---------------------------------------------------------------- 3 parameters
  _paramCard() {
    this.exh = select(Object.entries(EXH).map(([v, l]) => ({ value: v, label: l })), this.prefs.exh || 'standard', { 'aria-label': 'Search depth' });
    this.poses = el('input', { class: 'input', type: 'number', min: 1, max: 30, value: this.prefs.poses || 10, 'aria-label': 'Poses kept' });
    this.cores = el('input', { class: 'input', type: 'number', min: 1, max: 64, value: this.prefs.cores || Math.max(1, Math.floor((navigator.hardwareConcurrency || 4) / 2)), 'aria-label': 'Cores' });
    this.motif = el('input', { class: 'input', type: 'text', placeholder: 'e.g. AUUGCAC or UGCAUG', value: this.prefs.motif || '', 'aria-label': 'Expected motif' });
    this.flex = el('input', { type: 'checkbox', checked: this.prefs.flex === false ? null : true });
    this.soft = el('input', { type: 'checkbox', checked: this.prefs.soft === false ? null : true });
    for (const c of [this.exh, this.poses, this.cores]) c.addEventListener('change', () => this._estimate());
    this.estimate = el('div', { class: 'desc' });
    return el('section', { class: 'wl-card' },
      this._head(3, 'Parameters', 'how hard to search, and how the two parts of the RNA are treated'),
      el('div', { class: 'grid2' },
        field('Search', this.exh, 'quick is a first look; thorough turns the protein in finer steps'),
        field('Poses kept per conformation', this.poses),
        field('Cores', this.cores),
        field('Expected motif (optional)', this.motif, 'IUPAC letters; gives the mapping score of the footprint against that site')),
      el('div', { class: 'row' },
        el('label', { class: 'chip' }, this.flex, ' re-sample the loops the protein touches'),
        el('label', { class: 'chip' }, this.soft, ' let the protein press into a loop during the search')),
      el('div', { class: 'desc', text: 'Both are on by default and are what makes this different from docking a rigid RNA: a helix cannot move out of the way and a loop can. Switch them off to see what they are worth on your own case.' }));
  }

  _estimate() {
    const n = this.conformationList().length;
    const nt = this.app.ens?.residues.length || 0;
    const aa = this.protein?.residues || 0;
    const per = { quick: 25, standard: 70, thorough: 170 }[this.exh.value]
      * Math.max(0.5, (nt / 30) * 0.5 + (aa / 100) * 0.7);
    const cores = Math.max(1, Number(this.cores.value) || 1);
    const secs = n * per / Math.min(cores, 8);
    this.estimate.replaceChildren(el('span', {
      text: this.protein ? `about ${human(secs)} for ${n} conformation${n > 1 ? 's' : ''} on ${cores} core${cores > 1 ? 's' : ''} — a rough guess from the two sizes, not a measurement.`
        : 'Choose a protein structure to see how long a run would take.',
    }));
    if (this.startBtn) this.startBtn.disabled = !this.protein || !this.app.ens;
    return secs;
  }

  // ---------------------------------------------------------------- 4 run
  _runCard() {
    this.startBtn = el('button', { class: 'btn primary', disabled: true, onclick: () => this._start() }, icon('play'), 'Start the docking');
    this.stopBtn = el('button', { class: 'btn', hidden: true, onclick: () => this._stop() }, icon('x'), 'Stop');
    this.bar = el('div', { class: 'scr-bar' }, el('span', { style: { width: '0%' } }));
    this.status = el('div', { class: 'desc' });
    this.stages = el('div', { class: 'scr-stages' });
    return el('section', { class: 'wl-card' },
      this._head(4, 'Run', 'progress, then the result below'),
      this.estimate, el('div', { class: 'row' }, this.startBtn, this.stopBtn), this.bar, this.status, this.stages);
  }

  async _start() {
    const app = this.app;
    if (!this.protein) { toast('Choose a protein structure first.', 'error', 'RNA–protein docking'); return; }
    const site = this.siteMode.value === 'selection' ? [...(app.state?.selection || [])] : [];
    if (this.siteMode.value === 'selection' && !site.length) {
      toast('Select the nucleotides in the main window, or search the whole RNA.', 'error', 'RNA–protein docking');
      return;
    }
    const body = {
      document: app.ens.id, protein: this.protein.handle, conformations: this.conformationList(),
      exhaustiveness: this.exh.value, poses: Number(this.poses.value), cores: Number(this.cores.value),
      site, motif: this.motif.value.trim() || null,
      flexible_loops: this.flex.checked, soft_loops: this.soft.checked,
    };
    this.prefs = { which: this.which.value, exh: this.exh.value, poses: Number(this.poses.value),
      cores: Number(this.cores.value), motif: this.motif.value.trim(), flex: this.flex.checked, soft: this.soft.checked };
    savePref('rnpdock', this.prefs);
    try {
      this.job = await app.api.post('/api/rnpdock', body);
      this.startBtn.hidden = true;
      this.stopBtn.hidden = false;
      this.out.hidden = true;
      this._poll();
    } catch (err) { toast(err.message, 'error', 'RNA–protein docking'); }
  }

  async _stop() {
    if (!this.job) return;
    if (!(await askConfirm('Stop the docking?', 'Nothing of this run is kept.', 'Stop'))) return;
    try { await this.app.api.post(`/api/jobs/${this.job.id}/cancel`); } catch { /* it may have just finished */ }
  }

  async _poll() {
    if (!this.job) return;
    let info = null;
    try { info = await this.app.api.get(`/api/rnpdock/${this.job.id}`); } catch (err) { this.status.textContent = err.message; return; }
    this.job = info;
    const pct = Math.round(100 * (info.progress || 0));
    this.bar.firstChild.style.width = `${pct}%`;
    const bits = [];
    if (info.eta_s) bits.push(`about ${human(info.eta_s)} left`);
    this.status.replaceChildren(el('span', { text: bits.join(' · ') || info.status }),
      ...(info.error ? [el('div', { class: 'bad', text: info.error })] : []));
    this.stages.replaceChildren(...(info.stages || []).map(s => el('span', { class: `scr-stage ${s.state}` },
      el('b', { text: s.label }), s.detail ? ` ${s.detail}` : '')));
    if (['running', 'queued'].includes(info.status)) { setTimeout(() => this._poll(), POLL); return; }
    this.startBtn.hidden = false;
    this.stopBtn.hidden = true;
    if (info.status === 'done') this._loadResults();
  }

  async _loadResults() {
    try {
      this.results = await this.app.api.get(`/api/rnpdock/${this.job.id}/results`);
      this._render();
    } catch (err) { this.status.replaceChildren(el('div', { class: 'bad', text: err.message })); }
  }

  // ---------------------------------------------------------------- results
  _render() {
    const r = this.results;
    if (!r) return;
    const a = r.analysis || {};
    this.out.hidden = false;
    this.out.replaceChildren(
      el('div', { class: 'wl-card-head' }, el('div', {}, el('h2', { text: 'Result' }),
        el('p', { text: MEASURED.warning }))),
      this._conformationTable(a),
      this._verdict(a),
      this._footprint(a),
      this._poseTable(r),
      el('div', { class: 'row' },
        el('button', { class: 'btn ghost', onclick: () => this._csv() }, icon('open'), 'Poses as CSV'),
        el('button', { class: 'btn ghost', onclick: () => this._pdb() }, icon('open'), 'Best complex as PDB')));
  }

  _conformationTable(a) {
    const rows = (a.conformations?.rows) || [];
    if (rows.length < 2) {
      return el('p', { class: 'desc', text: rows.length ? `One conformation was docked (${rows[0].label}).` : '' });
    }
    const best = rows[0];
    return el('div', { class: 'section' },
      el('div', { class: 'section-title' }, 'Which conformation the protein binds'),
      el('p', { class: 'desc', text: `${best.label} fits best — the prediction ranked it ${best.prediction_rank} of ${rows.length}. `
        + (a.conformations.agrees_with_prediction ? 'That is also the model the prediction put first.'
          : 'The prediction did not put that model first, so the protein prefers a shape other than the most likely free one.') }),
      el('p', { class: 'muted small', text: MEASURED.conformation }),
      el('table', { class: 'table' },
        el('thead', {}, el('tr', {}, ...['Conformation', 'Prediction rank', 'Score', 'Poses', 'Single-stranded share'].map(h => el('th', { text: h })))),
        el('tbody', {}, ...rows.map(row => el('tr', { class: row === best ? 'on' : '' },
          el('td', { text: row.label }), el('td', { class: 'num', text: String(row.prediction_rank) }),
          el('td', { class: 'num', text: fmt(row.score, 2) }), el('td', { class: 'num', text: String(row.poses) }),
          el('td', { class: 'num', text: row.single_stranded_share == null ? '—' : fmt(row.single_stranded_share * 100, 0) + '%' }))))));
  }

  _verdict(a) {
    const s = a.stability || {};
    const rel = s.reliability || {};
    const rm = s.rmsf || {};
    const lines = [];
    if (s.opening_cost) lines.push(`Keeping the bound nucleotides unpaired costs the fold ${fmt(s.opening_cost.cost, 1)} kcal/mol (ViennaRNA, 37 °C).`);
    if (rel.stem != null) lines.push(`Reliability of the RNA: ${fmt(rel.stem, 0)} in the helices, ${fmt(rel.flexible, 0)} in the loops and free ends, ${rel.flexible_at_the_interface != null ? fmt(rel.flexible_at_the_interface, 0) : '—'} where the protein binds.`);
    if (rm.pinned_by_the_protein != null) lines.push(`Across the ensemble the nucleotides it pins move ${fmt(rm.pinned_by_the_protein, 1)} Å, against ${fmt(rm.stem, 1)} Å in the helices.`);
    return el('div', { class: 'section' },
      el('div', { class: 'section-title' }, 'Does the protein make this RNA more defined?'),
      el('p', { class: 'desc', text: s.verdict || '' }),
      ...lines.map(t => el('p', { class: 'muted small', text: t })));
  }

  _footprint(a) {
    const fp = a.footprint || [];
    const seq = this.app.ens?.sequence || '';
    const elements = a.elements || [];
    const map = a.mapping || {};
    const cells = fp.map((v, i) => el('span', {
      class: 'fp-cell' + (elements[i] === 'stem' ? ' stem' : ''),
      title: `${i + 1} ${seq[i] || ''} · ${elements[i] || ''} · touched in ${Math.round(v * 100)}% of the kept poses`,
      style: { background: v > 0 ? `rgba(42,120,214,${0.15 + 0.85 * v})` : 'transparent' },
      onclick: () => this.app.select([i], 'set'),
      text: seq[i] || '·',
    }));
    const head = map.available
      ? `Mapping score ${fmt(map.mapping_score, 2)} against ${map.what} (precision ${fmt(map.precision, 2)}, recall ${fmt(map.recall, 2)}).`
      : 'No expected site was given, so there is no mapping score: the colours are how often each nucleotide is touched among the kept poses.';
    const note = 'On the benchmark this footprint is the part that holds up when the RNA is a prediction: '
      + 'it matched the experimental interface with a median F1 of 0.97, where the pose at rank 1 was right '
      + 'for 3 targets of 15.';
    return el('div', { class: 'section' },
      el('div', { class: 'section-title' }, 'Footprint on the sequence'),
      el('p', { class: 'desc', text: head }),
      el('div', { class: 'fp-row', translate: 'no' }, ...cells),
      el('p', { class: 'muted small', text: 'Click a nucleotide to select it in the main window. A letter on a grey underline is in a helix.' }),
      el('p', { class: 'muted small', text: note }));
  }

  _poseTable(r) {
    const rows = r.poses || [];
    return el('div', { class: 'section' },
      el('div', { class: 'section-title' }, 'Poses of that conformation'),
      el('table', { class: 'table' },
        el('thead', {}, el('tr', {}, ...['#', 'Score', 'Found', 'Buried Å²', 'Contacts', 'H-bonds', 'Salt bridges',
          'Single-stranded', 'Stem / loop score', ''].map(h => el('th', { text: h })))),
        el('tbody', {}, ...rows.map(row => el('tr', {},
          el('td', { class: 'num', text: String(row.rank) }),
          el('td', { class: 'num', text: fmt(row.score, 2) }),
          el('td', { class: 'num', title: 'how many starting points of the search ended in this pose', text: String(row.cluster_size) }),
          el('td', { class: 'num', text: fmt(row.buried_area.total, 0) }),
          el('td', { class: 'num', title: `${row.stem_contacts} on helices, ${row.loop_contacts} on loops`, text: String(row.contacts) }),
          el('td', { class: 'num', text: String(row.hydrogen_bonds) }),
          el('td', { class: 'num', text: String(row.salt_bridges) }),
          el('td', { class: 'num', text: fmt(row.single_stranded_share * 100, 0) + '%' }),
          el('td', { class: 'num', text: `${fmt(row.split?.stem, 1)} / ${fmt(row.split?.loop, 1)}` }),
          el('td', {}, el('button', { class: 'btn ghost small', onclick: () => this._show(row) }, 'Show in 3D')))))),
      el('p', { class: 'muted small', text: 'Stem and loop scores are the same score computed against each part of the RNA on its own; they do not add up to the pose score.' }));
  }

  async _show(row) {
    const app = this.app;
    try {
      const pose = await app.api.post(`/api/rnpdock/${this.job.id}/pose`, { index: row.rank - 1 });
      showProteinPose(app, pose);
      this.close();
      toast(`${pose.name}: pose ${pose.rank} is drawn on conformation ${pose.conformation + 1}; the ${pose.residues.length} nucleotides it touches are selected.`, 'ok', 'RNA–protein docking');
    } catch (err) { toast(err.message, 'error', 'RNA–protein docking'); }
  }

  async _csv() {
    const res = await this.app.api.raw('GET', `/api/rnpdock/${this.job.id}/csv`);
    saveBlob(await res.blob(), 'rnp-docking.csv');
  }

  async _pdb() {
    const res = await this.app.api.raw('GET', `/api/rnpdock/${this.job.id}/pdb?pose=0`);
    saveBlob(await res.blob(), 'rnp-complex.pdb');
  }
}

// The docked protein as a viewer overlay: one point per residue, joined along each chain, with the
// nucleotides it touches selected. Clear it with View ▸ Clear, like the other overlays.
export function showProteinPose(app, pose) {
  app.goTo(pose.conformation, { animate: false, force: true });
  if (pose.residues?.length) app.select(pose.residues, 'set');
  app.viewer.addOverlay('rnp-pose', () => {
    const out = [];
    const touched = new Set(pose.interface_residues || []);
    for (const ch of pose.chains || []) {
      for (let i = 0; i < ch.residues.length; i++) {
        const r = ch.residues[i];
        const hot = touched.has(r.residue);
        out.push({ type: 'point', p: r.xyz, color: hot ? '#eb6834' : '#b08d6e', r: hot ? 5 : 3.5 });
        if (i) out.push({ type: 'line', a: ch.residues[i - 1].xyz, b: r.xyz, color: '#b08d6e', width: 3 });
      }
    }
    return out;
  });
  app.viewer.needsRender = true;
}

export function clearProteinPose(app) { app.viewer?.removeOverlay('rnp-pose'); }

function human(s) {
  if (!isFinite(s)) return 'a long time';
  if (s < 90) return `${Math.round(s)} s`;
  if (s < 5400) return `${Math.round(s / 60)} min`;
  if (s < 86400) return `${(s / 3600).toFixed(1)} h`;
  return `${(s / 86400).toFixed(1)} days`;
}
