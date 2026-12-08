#!/usr/bin/env python3
"""Reproducibility check for check_gain_orientation.

A small reference implementation of the scoring used by the cryoem-files-mcp server's
check_gain_orientation tool: sum the raw frames, high-pass filter the sum and each of the 8
rotate/flip variants of the gain (box-blur subtraction, row/column offset removal, robust clipping
of hot pixels), correlate them, and score each variant by significance z = |r| x sqrt(n).
Verdicts use the server's thresholds: no_match if z_best < 6; high if z_best >= 10 and the gap to
the runner-up >= 6; low if the gap < 3; otherwise medium. A negative correlation means a
multiplicative gain, a positive one a divisive gain.

Checks the fixture's ground truth: the true gain must be found as rot90+flip_y, multiplicative,
with high confidence, and the unrelated decoy gain must come back as no_match. The computation is
deterministic; --seed is accepted for interface parity with the other registry skills and unused.
"""
import argparse
import json
from pathlib import Path

import numpy as np

Z_MATCH, Z_HIGH, GAP_HIGH, GAP_MEDIUM = 6.0, 10.0, 6.0, 3.0
VARIANTS = [(k, f) for f in (False, True) for k in range(4)]


def variant_name(k, flip):
    return f"rot{k * 90}" + ("+flip_y" if flip else "")


def transform(g, k, flip):
    out = np.rot90(g, k)
    return np.flipud(out) if flip else out


def highpass(a, r=8):
    a = a.astype(np.float64)
    pad = np.pad(a, r + 1, mode="reflect")
    c = pad.cumsum(0).cumsum(1)
    size = 2 * r + 1
    s = c[size:, size:] - c[:-size, size:] - c[size:, :-size] + c[:-size, :-size]
    return a - s[: a.shape[0], : a.shape[1]] / size**2


def detrend_lines(a):
    a = a - a.mean(axis=0, keepdims=True)
    return a - a.mean(axis=1, keepdims=True)


def robust_clip(a, k=5.0):
    lo, med, hi = np.percentile(a, [15.87, 50, 84.13])
    sd = (hi - lo) / 2
    return a if not np.isfinite(sd) or sd <= 0 else np.clip(a, med - k * sd, med + k * sd)


def check_orientation(frames, gain):
    s = frames.sum(axis=0).astype(np.float64)
    ha_full = detrend_lines(highpass(s))
    scored = []
    for k, flip in VARIANTS:
        t = transform(gain, k, flip)
        if t.shape != s.shape:
            continue
        mask = np.isfinite(t) & (t > 0)
        n = int(mask.sum())
        ha = robust_clip(ha_full[mask])
        hb = robust_clip(detrend_lines(highpass(np.where(mask, t, np.nanmean(t[mask]))))[mask])
        ha, hb = ha - ha.mean(), hb - hb.mean()
        denom = np.sqrt((ha**2).sum() * (hb**2).sum())
        r = float((ha * hb).sum() / denom) if denom > 0 else 0.0
        scored.append({"variant": variant_name(k, flip), "rot90_ccw": k, "flip_y": flip,
                       "r": round(r, 4), "z": round(abs(r) * np.sqrt(n), 1), "n": n})
    scored.sort(key=lambda x: x["z"], reverse=True)
    best, runner = scored[0], scored[1]
    gap = round(best["z"] - runner["z"], 1)
    if best["z"] < Z_MATCH:
        conf = "no_match"
    elif gap < GAP_MEDIUM:
        conf = "low"
    elif best["z"] >= Z_HIGH and gap >= GAP_HIGH:
        conf = "high"
    else:
        conf = "medium"
    out = {"confidence": conf, "z_best": best["z"], "z_runner_up": runner["z"], "z_gap": gap,
           "pixels_compared": best["n"], "frames_summed": int(frames.shape[0]),
           "all_variants": {x["variant"]: {"r": x["r"], "z": x["z"]} for x in scored}}
    if conf != "no_match":
        out.update({"best": best["variant"], "rot90_ccw": best["rot90_ccw"], "flip_y": best["flip_y"],
                    "correlation": best["r"],
                    "gain_convention": "divide (raw / gain)" if best["r"] > 0 else "multiply (raw x gain)"})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", default="fixtures/sample")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    data = json.loads((Path(args.fixture) / "input.json").read_text())
    frames = np.array(data["frames"], dtype=np.int64)
    truth = data["ground_truth"]

    result = check_orientation(frames, np.array(data["gain"], dtype=np.float64))
    decoy = check_orientation(frames, np.array(data["decoy_gain"], dtype=np.float64))

    checks = {
        "best_variant": result.get("best") == truth["best"],
        "convention": result.get("gain_convention") == truth["gain_convention"],
        "confidence": result["confidence"] == truth["confidence"],
        "decoy_no_match": decoy["confidence"] == truth["decoy_confidence"],
    }
    ok = all(checks.values())
    print(json.dumps({
        "ok": ok,
        "result": result,
        "diagnostics": {"decoy": {k: decoy[k] for k in ("confidence", "z_best", "z_gap")},
                        "checks_vs_fixture": checks},
    }, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
