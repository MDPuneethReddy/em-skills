---
name: gain-orientation-check
slug: gain-orientation-check
technique: cryo-EM
category: Calibration
kind: MCP server
summary: Finds which rotation/flip of a gain reference matches raw movie frames and whether it multiplies or divides
description: >
  Scores all 8 rotations and flips of a cryo-EM gain reference against the summed raw (not gain-normalised)
  frames of a movie, with a significance-based confidence (high, medium, low, no_match), and reports the
  multiply-vs-divide convention plus the exact convert_gain call for MotionCor and RELION. Part of the
  cryoem-files-mcp server, which runs locally over stdio and also inspects MRC, TIFF/EER movies, STAR and mdoc files.
org: MDPuneethReddy
repo: MDPuneethReddy/cryoem-files-mcp
version: 0.1.0
license: BSD-3-Clause
runtime: python 3.11
tool_call: check_gain_orientation
tags:
  - gain-reference
  - motioncor
  - relion
  - eer
  - tiff
  - preprocessing
---

# gain-orientation-check

## Scope
Checks a gain reference against a raw cryo-EM movie before motion correction. Raw frames carry the
detector's fixed pixel pattern; the tool sums N frames, high-pass filters the sum and each of the 8
rotated/flipped gains (also removing row/column offsets and clipping hot pixels), and correlates them.
Each variant is scored as z = |r| x sqrt(n) over the n compared pixels. Verdicts: `no_match` if the best
z < 6, `high` if z >= 10 and at least 6 ahead of the runner-up, `low` if the top two are within 3,
otherwise `medium`. A negative correlation means a multiplicative gain (K2/K3, Falcon TIFF `.gain`); a
positive one means divisive. Gains twice the movie size (8K gain, 4K movie) are binned 2x to compare.

Expects a raw, integer-count movie (TIFF, EER or MRC) and a gain reference (`.gain`, TIFF, MRC, or `.dm4`
with the optional `[dm4]` extra) from the same session. Out of scope: gain-normalised (float) movies,
which give a weak or `no_match` result; motion correction itself; and estimating a gain from movies.
The MotionCor/RELION row-order and convention advice comes from reading their source code and the
tool has been tested on synthetic data only, so run motion correction on one movie with the converted
gain and check the corrected sum for detector pattern before processing a dataset.

## Safety
Read-only — no instrument control. `check_gain_orientation` reads files from disk and returns results; it
never moves the stage, changes beam conditions or dose, mills material, or alters column settings. The
server only reads inside the folders given with `--root` (refused outside them, including through
symlinks). The same server's `convert_gain` tool writes a new MRC file, overwrites an existing output only
with `overwrite=true`, and never overwrites its input.

## Usage
```json
{
  "tool": "check_gain_orientation",
  "arguments": {
    "gain": "/data/cryoem/session-001/gain.gain",
    "movie": "/data/cryoem/session-001/movies/FoilHole_0001_fractions.tiff",
    "n_frames": 20
  }
}
```

Returns a JSON object with `confidence`; for a match also `best` (e.g. `rot90+flip_y`, array view:
`numpy.rot90` counter-clockwise, then `numpy.flipud`), `rot90_ccw`, `flip_y`, `correlation`,
`gain_convention` and `next_step` (the `convert_gain` call for MotionCor and for RELION); and always
`z_best`, `z_runner_up`, `z_gap`, `pixels_compared`, `frames_summed`, `all_variants` and `thresholds`.
For `no_match` it gives a `problem` with cause and fix instead of an orientation.

Server setup (stdio): `cryoem-files-mcp --root /data/cryoem` — see the
[repository README](https://github.com/MDPuneethReddy/cryoem-files-mcp) for install and client config.
Relative paths resolve against the first `--root`, so after `python3 fixtures/generate.py` has written
the sample files, `examples/invoke.json` runs against them when the server is started with
`--root skills/gain-orientation-check`.

## Reproducibility
Runtime: `python 3.11`. Dependencies are pinned in `requirements.txt` and the check is deterministic
(no random draws; `--seed` is accepted for parity and unused). `fixtures/generate.py` (seed 0) writes a
synthetic 64x64 counting movie (8 frames, 15 e/px/frame, 6 % pixel-sensitivity variation) with its
multiplicative gain stored as `rot90+flip_y`, plus an unrelated decoy gain. It writes the committed
`fixtures/sample/input.json` (byte-identical on every run) and, for calling the MCP tool itself, the binary
`movie.tif` / `gain.mrc` / `decoy_gain.mrc`, which are not committed: run `python3 fixtures/generate.py` to create them. `verify.py`
runs the real tool: it writes `input.json` out as a TIFF movie and MRC gains in a temporary folder and calls
`check_gain_orientation` from the published `cryoem-files-mcp==0.1.0` package through its MCP server object
(the same file is `examples/gain-orientation/verify.py` in the tool's repository, where CI runs it). It must
recover `rot90+flip_y`, multiplicative, `high` (z = 34.6, runner-up 1.2), and `no_match` for the decoy (z = 0.9):

```bash
cd skills/gain-orientation-check
pip install -r requirements.txt && python3 verify.py --fixture fixtures/sample --seed 0
```
