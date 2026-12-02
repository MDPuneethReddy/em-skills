# Skills on the digital twin

Each skill's `fixtures/sample` is synthetic and made for that skill. This check also runs the skills on
data from the [TEM-view](https://github.com/Advanced-EM/TEM-view) digital twin, a physics-based TEM
simulator, in its real-detector mode (shot noise, detector response), where the truth is what the twin
simulated:

| skill | twin data |
|---|---|
| eels-edge-id | SrTiO₃ spectrum image, away from (Ti⁴⁺) and on (Ti³⁺) a tilt grain boundary |
| edax-phase-map | SrTiO₃ EDS spectrum, with the holder's Cu system peak |
| ctf-fitter | an apoferritin micrograph, 300 kV |
| lattice-dspacing | SrTiO₃ HAADF image (rotated grains) |
| stem-drift-lock | SrTiO₃ HAADF frames re-rendered with the stage moved by known pixels |
| particle-picker | the apoferritin micrograph with its 40 particle positions |
| cryo2d-classify | apoferritin and β-galactosidase particles at the same defocus |
| tomo-align | a gold bead through ±60° HAADF tilt series with known jitter |

`dump.mjs` records the data (Math.random seeded, TEM-view pinned in CI, so the data never change
between runs). `run_twin.py` converts them into each skill's `input.json`, using only the preprocessing
an agent would do on real data, and runs the skill's `verify.py` unchanged. Every case has an expected
outcome and a reason in `expected.json`; failures there are known limitations of the reference
implementations, recorded so that they are visible and so that a fix shows up as a change.

```bash
git clone https://github.com/Advanced-EM/TEM-view ../TEM-view
pip install -r twin/requirements.txt
node twin/dump.mjs ../TEM-view twin.json
python3 twin/run_twin.py twin.json
```

A change that makes a known failure pass (or a pass fail) stops CI until `expected.json` is updated in
the same change. `--update-expected` rewrites it from the current outcomes; fill in the reasons.
SEM and FIB skills (scalebar-calibrate, sem-topography, fib-mill-seg) and grid-atlas-qc have no TEM
twin data yet.
