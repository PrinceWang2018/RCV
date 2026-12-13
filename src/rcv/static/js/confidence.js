// The reliability index (0.7.8; the confidence model of 0.7.6 on the scale the field reads).
//
// One number per nucleotide, 0 to 100: how accurate that nucleotide is expected to be (its lDDT against the
// true structure). A model from AlphaFold 3 carries its own pLDDT and that is what is shown; anything else is
// scored by the RCV confidence model, which predicts the same quantity from the coordinates alone
// (rnafold3d/qa.py). The colours are the four bands of the AlphaFold convention, and the band edges are the
// ones measured for whichever of the two produced the number.
//
// Adds the metric "Reliability (predicted lDDT)" and the colour scheme of the same name. The split between
// helices and loops - the thing a single mean hides - is in the Details tab (panels/insight.js) and in
// rcv/reliability.py. Switch the model off in View ▸ Preferences.
import { registerScheme } from './colors.js';

// the colours of the AlphaFold convention, so that a reader who knows that picture reads this one
export const BAND_COLORS = { 'very high': '#0053d6', high: '#0053d6', confident: '#65cbf3', medium: '#65cbf3',
  low: '#ffdb13', 'very low': '#ff7d45' };
// the band edges of each source: AlphaFold's own for a pLDDT from AlphaFold, and the edges the RCV
// confidence model was checked at (blind, on CASP16: true lDDT 0.42 / 0.59 / 0.69 / 0.71 in band order)
export const BANDS = {
  alphafold3: [{ min: 90, label: 'very high (≥ 90)' }, { min: 70, label: 'confident (70–90)' },
    { min: 50, label: 'low (50–70)' }, { min: -1, label: 'very low (< 50)' }],
  rcv: [{ min: 80, label: 'high (≥ 80)' }, { min: 65, label: 'medium (65–80)' },
    { min: 50, label: 'low (50–65)' }, { min: -1, label: 'very low (< 50)' }],
};
const UNKNOWN = '#c4c2ba';

export function bandsOf(source) { return BANDS[source === 'alphafold3' ? 'alphafold3' : 'rcv']; }
export function bandOf(v, source) {
  const bands = bandsOf(source);
  return bands.find(b => v >= b.min) || bands[bands.length - 1];
}
export function relColor(v, source) {
  if (v === null || v === undefined || !isFinite(v)) return UNKNOWN;
  const band = bandOf(v, source);
  return BAND_COLORS[band.label.split(' (')[0]] || UNKNOWN;
}

export class Confidence {
  constructor(app) {
    this.app = app;
    registerScheme({
      id: 'confidence', label: 'Reliability (predicted lDDT)',
      residueColors: (ens, ctx) => {
        const r = ens._confidence;
        if (!r) return ens.residues.map(() => UNKNOWN);
        const src = r.info?.source;
        return r.conformations[ctx?.conf ?? 0].per_residue.map(v => relColor(v, src));
      },
      legend: ens => {
        const r = ens._confidence;
        const src = r?.info?.source;
        return {
          title: r ? (src === 'alphafold3' ? 'AlphaFold 3 pLDDT (per nucleotide)'
            : 'Reliability: predicted lDDT × 100 (RCV confidence model)') : 'Reliability not computed',
          items: bandsOf(src).map(b => ({ color: BAND_COLORS[b.label.split(' (')[0]] || UNKNOWN, label: b.label })),
        };
      },
    });
    app.on('ensemble', ens => { if (ens) this.ensure(ens); });
  }

  enabled() { return this.app.prefs.confidence !== false; }

  async ensure(ens) {
    const app = this.app;
    if (!this.enabled() || !app.api.online || ens._confidence || ens._confidenceLoading) return;
    ens._confidenceLoading = true;
    try {
      const body = ens.serverId ? { document: ens.serverId } : { doc: ens.doc };
      const r = await app.api.post('/api/confidence', body);
      if (!r.available) return;
      ens._confidence = r;
      for (let k = 0; k < ens.n; k++) ens.conformations[k].values.confidence = r.conformations[k].global;
      const af = r.info?.source === 'alphafold3';
      const m = { key: 'confidence', label: 'Reliability (predicted lDDT)', unit: '', group: 'confidence', lower_is_better: false,
        description: af
          ? 'Mean pLDDT of the nucleotides, as AlphaFold 3 reports it (0–100). Above 70 is usually reliable.'
          : `Mean predicted local accuracy of the nucleotides (lDDT × 100, 0–100) from the RCV confidence model${r.info?.cv ? ` (cross-validated per-nucleotide r = ${r.info.cv.per_nucleotide_r})` : ''}. The same quantity AlphaFold reports as pLDDT; a guide to reliability, not a measurement. Helices and loops differ by about a factor of two — see the Details tab.` };
      if (ens.metricByKey.confidence) Object.assign(ens.metricByKey.confidence, m); else { ens.metrics.push(m); ens.metricByKey.confidence = m; }
      app.refreshSchemes();
      if (app.ens === ens) { app.emit('values'); if (app.state.colorScheme === 'confidence') app.refreshColors(); }
    } catch { /* optional feature: stay silent */ } finally { ens._confidenceLoading = false; }
  }
}
