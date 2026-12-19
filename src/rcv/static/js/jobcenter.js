// Session-wide task list, including predictions left running from the start page.
import { el, saveBlob } from './util.js';
import { dialog, field, select, toast } from './ui.js';
import { watchJob, stageText, fmtDuration } from './jobs.js';
import { comparisonDialog } from './comparison.js';
import { format } from './modseq.js';

const button = (text, onclick) => el('button', { class: 'btn small', text, onclick });
const line = text => el('div', { class: 'desc', text });
const active = job => ['queued', 'running'].includes(job.status);

export function followBackground(app, job) {
  app.backgroundJobs ??= new Set();
  if (app.backgroundJobs.has(job.id)) return;
  app.backgroundJobs.add(job.id);
  const finish = j => {
    app.backgroundJobs.delete(j.id);
    const message = j.error || (j.status === 'done' ? 'Open Jobs to view the results.' : 'Cancelled.');
    toast(message, j.error ? 'error' : 'info', j.title || job.title);
  };
  watchJob(app.api, job.id, { onDone: finish, onFail: finish, interval: 3000 });
}

export function variantDialog(app, sequence = null, secondSequence = '') {
  const ens = app.ens;
  const input = (label, value = '') => {
    const node = el('textarea', { class: 'input mono', rows: 3, 'aria-label': label, spellcheck: 'false' });
    node.value = value;
    return node;
  };
  const wt = input('Wild type', sequence ?? (ens ? format(ens.sequence,
    (ens.doc.modifications || []).filter(m => m.code).map(m => ({ pos: m.index + 1, code: m.code }))) : ''));
  const variant = input('Variant', secondSequence);
  const kind = select([{ value: 'sites', label: 'Substitutions' }, { value: 'variant', label: 'Full or modified sequence' }], secondSequence ? 'variant' : 'sites');
  const models = el('input', { type: 'number', class: 'input', min: 1, max: 50, value: 3 });
  const status = line('');
  const change = () => { variant.placeholder = kind.value === 'sites' ? 'G3C or G3C+A6U' : 'Enter the complete sequence, e.g. GGC[m6A]CUAG'; };
  change(); kind.onchange = change;
  const d = dialog({ title: 'WT and variant prediction', width: 560,
    body: b => b.append(line('Predict both sequences locally with the same sampling settings. Jobs will hold the models and the comparison.'),
      field('Wild-type RNA · 8–400 nt', wt), field('Variant input', kind),
      field('Variant', variant, 'Count positions from 1. Use + for multiple changes in one RNA. Keep both sequences the same length.'),
      field('Models per RNA', models), status),
    actions: [{ label: 'Cancel', close: true }, { label: 'Predict both', primary: true, action: async btn => {
      btn.disabled = true;
      try {
        const j = await app.api.post('/api/variant', { sequence: wt.value.trim(), [kind.value]: variant.value.trim(), models: +models.value });
        followBackground(app, j);
        d.close(); jobCenter(app);
      } catch (err) { status.textContent = err.message; btn.disabled = false; }
    } }] });
}

async function showLog(app, job) {
  try {
    const log = await app.api.get(`/api/jobs/${job.id}/log`);
    const text = [...log.notes.map(n => `${n.t}s  ${n.text}`), '', 'Recent engine output', ...log.lines].join('\n');
    dialog({ title: job.title, width: 780, body: el('pre', { class: 'job-log', text }),
      actions: [{ label: 'Close', close: true }, { label: 'Save log', action: () =>
        saveBlob(new Blob([text], { type: 'text/plain' }), `job-${job.id}.txt`) }] });
  } catch (err) { toast(err.message, 'error'); }
}

export function jobCenter(app) {
  const list = el('div'), status = line('');
  let timer;
  const d = dialog({ title: 'Jobs', width: 760, body: b => b.append(
    line('Jobs in this session. Saved predictions remain available in the project library.'), status, list),
    actions: [{ label: 'Close', close: true }], onClose: () => clearTimeout(timer) });
  async function compare(items) {
    try {
      const ensembles = [];
      for (const it of items) {
        const s = await app.api.post('/api/open', { paths: [it.rcv] });
        ensembles.push(await app.loadServerDocument(s.id, { select: false }));
      }
      app.selectEnsemble(ensembles[0].id, { conf: 0 }); app.showPage('viewer');
      d.close(); comparisonDialog(app, ensembles[1]);
    } catch (err) { status.textContent = err.message; }
  }
  function card(job) {
    const pct = Math.round(job.progress * 100);
    const actions = el('div', { class: 'row wrap cmp-row' }, button('Compute log', () => showLog(app, job)));
    if (active(job)) actions.append(button(job.cancelling ? 'Cancelling…' : 'Cancel', async () => {
      if (job.cancelling) return;
      const { cancelJob } = await import('./jobs.js');
      await cancelJob(app, job);
    }));
    const open = (label, path) => button(label, () => { d.close(); app.openServerPaths([path]); });
    if (job.result.rcv) actions.append(open('Open result', job.result.rcv));
    else if (job.document?.id && job.status === 'done') actions.append(button('Open result', async () => {
      try { await app.loadServerDocument(job.document.id, { session: job.document.session }); d.close(); } catch (err) { status.textContent = err.message; }
    }));
    const items = job.result.items || [];
    if (job.kind === 'variant' && job.status === 'done') actions.append(button('Compare WT and variant', () => compare(items)));
    for (const item of items) if (item.rcv) actions.append(open(item.name, item.rcv));
    const details = active(job) ? `${stageText(job)} · ${pct}% · ${Math.round(job.elapsed_s)} s elapsed${job.eta_s ? ' · about ' + fmtDuration(job.eta_s) + ' left' : ''}`
      : `${Math.round(job.elapsed_s)} s · ${job.result.report || job.result.out || ''}`;
    return el('section', { class: 'job-card' }, el('b', { text: `${job.title} · ${job.status}` }),
      line(details), active(job) ? el('div', { class: 'progress' }, el('i', { style: { width: pct + '%' } })) : null,
      ...items.filter(i => i.error).map(i => line(i.name + ' · ' + i.error)),
      job.error ? el('div', { class: 'warnbox', text: job.error }) : null,
      job.diagnosis ? line(job.diagnosis) : null, actions);
  }
  async function refresh() {
    if (!d.dlg.open) return;
    try {
      const jobs = await app.api.get('/api/jobs');
      const focus = [...list.querySelectorAll('button')].indexOf(document.activeElement);
      list.replaceChildren(...jobs.reverse().map(card));
      if (focus >= 0) list.querySelectorAll('button')[focus]?.focus({ preventScroll: true });
      status.textContent = jobs.length ? '' : 'No jobs yet.';
      if (!jobs.some(active)) return;
    } catch (err) { status.textContent = err.message; }
    if (d.dlg.open) timer = setTimeout(refresh, 2000);
  }
  refresh();
}
