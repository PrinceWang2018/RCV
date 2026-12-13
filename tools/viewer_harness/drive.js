// Test harness for tools/viewer_smoketest.py: loads RCV in an iframe and runs one scenario from steps.js.
const q = new URLSearchParams(location.search);
const logEl = document.getElementById('log');
let chain = Promise.resolve();       // keep log lines in order (DONE must arrive last)
const log = (...a) => {
  logEl.textContent += a.join(' ') + '\n';
  const body = JSON.stringify({ level: 'test', message: `[${q.get('steps')}] ` + a.join(' ') });
  chain = chain.then(() => fetch('/api/client-log', { method: 'POST', headers: { 'X-Viewer-Token': q.get('token'), 'Content-Type': 'application/json' }, body }).catch(() => {}));
};
log('LOADED');                       // this page runs: a browser that never gets here is started once more (viewer_smoketest.py)
const f = document.getElementById('f');
f.src = '/' + (q.get('lang') ? '?lang=' + encodeURIComponent(q.get('lang')) : '') + '#token=' + q.get('token');
const sleep = ms => new Promise(r => setTimeout(r, ms));
// A label must not stand out of its button ("Predict in 3D" did in the mutation card of the Switch tab; 2026-12-13).
// Checked on what the application shows when a scenario ends: every button whose text is kept on one line and is
// not cut off on purpose.
function spilledLabels(w) {
  const out = [];
  for (const b of w.document.querySelectorAll('.btn')) {
    if (!b.offsetParent || !b.clientWidth) continue;                              // not shown
    const cs = w.getComputedStyle(b);
    if (cs.overflowX !== 'visible' || cs.whiteSpace !== 'nowrap') continue;
    if (b.scrollWidth > b.clientWidth + 1) out.push(`"${b.textContent.trim().slice(0, 40)}" needs ${b.scrollWidth} px, has ${b.clientWidth}`);
  }
  return out;
}
(async () => {
  try {
    for (let i = 0; i < 200; i++) { if (f.contentWindow?.rcv && f.contentDocument?.body?.dataset.ready) break; await sleep(100); }
    const app = f.contentWindow.rcv;
    f.contentWindow.__noFilePicker = true;
    const steps = await import('/_dev/steps.js');
    await steps[q.get('steps')](app, f.contentWindow, log, sleep);
    const spilled = spilledLabels(f.contentWindow);
    if (spilled.length) throw new Error('label wider than its button: ' + spilled.join('; '));
    log('DONE');
  } catch (e) { log('ERROR', e.message, e.stack); }
  document.body.dataset.done = '1';
})();
