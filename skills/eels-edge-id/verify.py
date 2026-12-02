#!/usr/bin/env python3
"""Reproducibility check for identify_edges.

Fits a power-law background from the pre-edge window of the spectrum in
<fixture>/input.json (log-log linear regression), subtracts it, locates the
first sustained rise above the pre-edge noise floor as the edge onset, and
matches it to the reference core-loss edges.

When several references of the same edge family lie within the matching
tolerance (oxidation states of one element, e.g. Ti4+ and Ti3+ L2,3, whose
onsets differ by about 1 eV), the onset alone cannot choose between them.
The near-edge fine structure is then fingerprinted: the background-subtracted
spectrum and each candidate's reference peaks (library.json, or the input's
reference_fingerprints) are both high-pass filtered to remove the continuum
step, and the candidate with the highest correlation wins. Without
fingerprints for every candidate the result is reported as ambiguous instead
of guessed.
"""
import argparse
import json
import math
import re
from pathlib import Path

PRE_EDGE_FRACTION = 0.15
ONSET_SIGMA_THRESHOLD = 5.0
SUSTAIN_POINTS = 5
MATCH_TOLERANCE_EV = 10.0
HIGHPASS_EV = 4.0  # boxcar removed from both data and model: keeps 0.5-1.5 eV peaks, drops the edge step
WINDOW_PAD_EV = 3.0

SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "01234567890123456789+-")


def canonical(name):
    s = name.translate(SUB).lower()
    s = re.sub(r"\bl\s*(2\s*,\s*3|3\s*,\s*2)", "l23", s)
    s = re.sub(r"\bm\s*(4\s*,\s*5|5\s*,\s*4)", "m45", s)
    return re.sub(r"\s+", " ", s).strip()


def family(name):
    return re.sub(r"\s*\(.*\)\s*$", "", canonical(name))


def linreg(xs, ys):
    n = len(xs)
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    cov = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    var = sum((x - mean_x) ** 2 for x in xs)
    slope = cov / var
    intercept = mean_y - slope * mean_x
    return slope, intercept


def fit_power_law_background(energies, counts, n_pre):
    log_e = [math.log(e) for e in energies[:n_pre]]
    log_i = [math.log(max(c, 1e-6)) for c in counts[:n_pre]]
    slope, intercept = linreg(log_e, log_i)  # ln(I) = intercept + slope*ln(E)
    return lambda e: math.exp(intercept) * e ** slope


def highpass(values, half):
    out = []
    for i in range(len(values)):
        lo, hi = max(0, i - half), min(len(values), i + half + 1)
        out.append(values[i] - sum(values[lo:hi]) / (hi - lo))
    return out


def corr(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    ab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    aa = sum((x - ma) ** 2 for x in a)
    bb = sum((y - mb) ** 2 for y in b)
    return ab / math.sqrt(aa * bb) if aa > 0 and bb > 0 else 0.0


def fingerprint(energies, residual, candidates, prints):
    """Correlate the fine structure with each candidate's reference peaks; returns [(name, score)], best first."""
    lo = min(p[0] for c in candidates for p in prints[c]) - WINDOW_PAD_EV
    hi = max(p[0] for c in candidates for p in prints[c]) + WINDOW_PAD_EV
    idx = [i for i, e in enumerate(energies) if lo <= e <= hi]
    if len(idx) < 8:
        return []
    step = (energies[idx[-1]] - energies[idx[0]]) / (len(idx) - 1)
    half = max(1, int(round(HIGHPASS_EV / 2 / step)))
    data = highpass([residual[i] for i in idx], half)
    scores = []
    for c in candidates:
        model = [sum(a * math.exp(-((energies[i] - e0) ** 2) / (2 * max(s, step) ** 2)) for e0, s, a in prints[c]) for i in idx]
        scores.append((c, corr(data, highpass(model, half))))
    return sorted(scores, key=lambda x: -x[1])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", default="fixtures/sample")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()  # --seed accepted for CLI symmetry; unused (fully deterministic)

    data = json.loads((Path(args.fixture) / "input.json").read_text())
    energies = data["energies_ev"]
    counts = data["counts"]
    reference_edges = data["reference_edges_ev"]
    truth = data["ground_truth"]
    library = json.loads((Path(__file__).parent / "library.json").read_text())
    extra = data.get("reference_fingerprints", {})

    n_pre = int(len(energies) * PRE_EDGE_FRACTION)
    background = fit_power_law_background(energies, counts, n_pre)
    residual = [c - background(e) for e, c in zip(energies, counts)]

    pre_residual = residual[:n_pre]
    noise_std = (sum((r - sum(pre_residual) / n_pre) ** 2 for r in pre_residual) / n_pre) ** 0.5
    threshold = ONSET_SIGMA_THRESHOLD * noise_std

    onset_ev = None
    for i in range(n_pre, len(residual) - SUSTAIN_POINTS):
        if all(residual[i + k] > threshold for k in range(SUSTAIN_POINTS)):
            onset_ev = energies[i]
            break

    matched_edge, state, confidence, scores, ambiguous = None, None, None, [], []
    if onset_ev is not None:
        near = sorted((abs(onset_ev - e), n) for n, e in reference_edges.items() if abs(onset_ev - e) <= MATCH_TOLERANCE_EV)
        if near:
            fam = family(near[0][1])
            variants = [n for _, n in near if family(n) == fam]
            matched_edge = variants[0]
            if len(variants) > 1:
                prints = {}
                for n in variants:
                    entry = extra.get(n) or library.get(canonical(n))
                    if entry and entry.get("peaks"):
                        prints[n] = entry["peaks"]
                if len(prints) == len(variants):
                    scores = fingerprint(energies, residual, variants, prints)
                if scores:
                    matched_edge = scores[0][0]
                    best, second = scores[0][1], scores[1][1]
                    confidence = round(max(0.0, (best - second) / max(abs(best), 1e-9)), 4)
                else:
                    ambiguous = variants
            entry = extra.get(matched_edge) or library.get(canonical(matched_edge)) or {}
            state = entry.get("state")

    ok = (
        matched_edge == truth["edge"]
        and onset_ev is not None
        and abs(onset_ev - truth["onset_ev"]) <= MATCH_TOLERANCE_EV
    )

    print(json.dumps({
        "ok": ok,
        "result": {"edge": matched_edge, "onset_ev": onset_ev, "oxidation_state": state},
        "diagnostics": {
            "noise_std": round(noise_std, 3),
            "fingerprint_scores": {n: round(s, 4) for n, s in scores},
            "fingerprint_confidence": confidence,
            "ambiguous_between": ambiguous,
            "expected": truth,
        },
    }, indent=2, ensure_ascii=False))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
