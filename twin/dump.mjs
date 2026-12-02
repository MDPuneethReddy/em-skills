// Records data from the TEM-view digital twin together with the twin's own ground truth (what it simulated),
// for run_twin.py, which turns them into each skill's input and runs the skill's verify.py unchanged.
//
//   node twin/dump.mjs <path-to-TEM-view> twin.json
//
// Everything is recorded in the twin's real-detector mode (clarity 'real': shot noise, detector response),
// with Math.random seeded so a given TEM-view commit always gives the same data.
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const [root = '../TEM-view', outFile = 'twin.json'] = process.argv.slice(2);
let seed = 20261201 >>> 0;
Math.random = () => { seed = (seed + 0x6d2b79f5) >>> 0; let t = seed; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };

const R = (f) => pathToFileURL(resolve(root, 'js', f)).href;
const { defaultState } = await import(R('state.js'));
const { Sim } = await import(R('sim.js'));
const { collectData } = await import(R('export.js'));
const SPA = await import(R('spa.js'));
const TOMO = await import(R('tomo.js'));
const P = await import(R('physics.js'));
const SI = await import(R('specimage.js'));

const out = {};
const L = (a) => Array.from(a, (v) => +(+v).toPrecision(6));
const mk = (o) => { const S = defaultState(); Object.assign(S, { clarity: 'real' }, o); const sim = new Sim(S); sim.update(0.05); return { S, sim }; };
const settle = (sim, k = 40) => { for (let i = 0; i < k; i++) sim.update(0.05); };

// EELS, SrTiO₃ tilt grain boundary, 400–500 eV: away from the boundary (Ti⁴⁺) and on it (oxygen vacancies: Ti³⁺)
// A 32 × 32 spectrum image summed over column bands (the boundary runs down the middle of the field); the truth is
// the twin's own Ti⁴⁺ / Ti³⁺ composition over the same band.
{
  const { sim } = mk({ mode: 'eels', spec: 'sto', eelsOffset: 400, eelsDisp: 0.1, siN: 32, siDwell: 50 });
  const st = SI.siRun(sim), n = st.plan.n, si = sim.si, N = si.n;
  const bands = { bulk: [2, 9], boundary: [14, 17] };
  out.eels = { edges: P.EDGES.map((e) => [e.name, e.E, e.key]) };
  for (const [name, [i0, i1]] of Object.entries(bands)) {
    const comp = {};
    for (const e of si.els) for (let y = 0; y < N; y++) for (let x = Math.floor((i0 * N) / n); x < Math.ceil(((i1 + 1) * N) / n); x++) comp[e.key] = (comp[e.key] ?? 0) + e.map[y * N + x];
    out.eels[name] = { band: [i0, i1], start: st.plan.E0, step: st.plan.dE, counts: L(SI.meanSpectrum(st, [i0, 0, i1, n - 1])), comp };
  }
}
// EDS, SrTiO₃: the summed spectrum and the specimen's elements
{
  const { S, sim } = mk({ mode: 'eds', spec: 'sto' });
  settle(sim);
  const d = collectData(sim, S), c = d.meta.calibration;
  out.eds = { cal: c, counts: L(d.arrays.spectrum.data), elements: [...new Set(sim.spec.elements.map((e) => P.EL[e].sym))] };
}
// STEM HAADF, SrTiO₃; and a drift series: each frame re-rendered with the stage moved by known whole pixels
{
  const { S, sim } = mk({ mode: 'stem', spec: 'sto' });
  const d = collectData(sim, S), im = d.arrays.image;
  out.stem = { n: im.shape[0], px: d.meta.calibration.pixel_A, img: L(im.data), a: 3.905 };
  const shifts = [[0, 0], [2, -1], [-3, 2], [1, 3], [-2, -2], [4, 0]], frames = [];
  for (const [dx, dy] of shifts) { sim.driftPos = [dx * sim.stemImg.dx, dy * sim.stemImg.dx]; sim.invalidate('drift'); sim.stemImg = null; sim.update(0.05); frames.push(L(collectData(sim, S).arrays.image.data)); }
  out.drift = { n: im.shape[0], shifts, frames };
}
// single-particle cryo-EM: a micrograph each of apoferritin and β-galactosidase (same pixel size and defocus)
for (const sample of ['apo', 'bgal']) {
  const st = SPA.runSPA({ sample, stopAfter: 'pick', px: 3.2 }), m = st.mic;
  out['spa_' + sample] = { M: m.M, px: st.p.px, N: st.N, img: L(m.img), parts: m.parts.map((q) => [q.x, q.y]), dfTrue_A: m.dfTrue, kV: st.p.kV, Cs_mm: st.p.Cs, A: st.p.A, twinPicks: { precision: m.precision, recall: m.recall } };
}
// tomography: gold beads on carbon, HAADF ±60° in 4° steps, with a known whole-pixel jitter (several draws)
{
  const ph = TOMO.beadPhantom(64), angles = TOMO.tilts('linear', 60, 4);
  out.tomo = { N: 64, angles, beads: ph.beads, series: [3, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20].map((s) => { const st = TOMO.series({ ph, angles, jitter: 1.0, seed: s }); return { seed: s, proj: st.proj.map(L), shifts: st.shifts }; }) };
}
writeFileSync(outFile, JSON.stringify(out));
console.log(`twin data written to ${outFile}: ${Object.keys(out).join(', ')}`);
