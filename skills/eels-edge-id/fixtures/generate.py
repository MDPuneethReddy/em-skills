#!/usr/bin/env python3
"""Generate the deterministic fixture for eels-edge-id.

Builds a synthetic EELS spectrum as a power-law background plus one
ionization edge (a smoothed step with a slowly decaying post-edge tail) at a
known onset energy, with shot-noise-like additive noise. Seed is fixed so
re-running this script reproduces the committed fixtures/sample/input.json
exactly.
"""
import json
import math
import random
from pathlib import Path

SEED = 0
E_START_EV = 200.0
E_END_EV = 600.0
N_CHANNELS = 400
BACKGROUND_A = 5.0e6
BACKGROUND_EXPONENT = 3.0
EDGE_WIDTH_EV = 3.0
EDGE_JUMP = 1500.0
POST_EDGE_DECAY_EV = 100.0
NOISE_FACTOR = 0.03

# Reference core-loss edge onsets (eV), used both to generate and (in
# verify.py) to identify the edge.
REFERENCE_EDGES_EV = {"C K": 284.0, "N K": 400.0, "O K": 532.0}
TRUE_EDGE = "C K"


def background(e: float) -> float:
    return BACKGROUND_A * e ** (-BACKGROUND_EXPONENT)


def edge_signal(e: float, onset: float) -> float:
    step = 1.0 / (1.0 + math.exp(-(e - onset) / (EDGE_WIDTH_EV / 4)))
    tail = math.exp(-max(0.0, e - onset) / POST_EDGE_DECAY_EV)
    return EDGE_JUMP * step * tail


def main() -> None:
    rng = random.Random(SEED)
    onset = REFERENCE_EDGES_EV[TRUE_EDGE]
    energies = [E_START_EV + (E_END_EV - E_START_EV) * i / (N_CHANNELS - 1) for i in range(N_CHANNELS)]
    counts = []
    for e in energies:
        value = background(e) + edge_signal(e, onset)
        noisy = value + rng.gauss(0, NOISE_FACTOR * math.sqrt(max(value, 1.0)))
        counts.append(round(max(0.0, noisy), 2))

    fixture = {
        "energies_ev": energies,
        "counts": counts,
        "reference_edges_ev": REFERENCE_EDGES_EV,
        "ground_truth": {"edge": TRUE_EDGE, "onset_ev": onset},
    }
    out = Path(__file__).parent / "sample" / "input.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(fixture, indent=2) + "\n")
    print(f"wrote {out}")
    for state in ("ti4", "ti3"):
        valence_fixture(state)


# Oxidation-state fixtures: a Ti L2,3 edge whose Ti4+ and Ti3+ onsets (456 / 455 eV) are both within the
# matching tolerance, so only the fine structure decides. Spin-orbit split 2:1 continuum steps plus
# crystal-field split white lines. The peaks are generated 0.15 eV higher and 20 % broader than the
# library's, so the check does not rely on an exact copy of the reference.
TI = {
    "ti4": {"name": "Ti L2,3", "onset": 456.0, "so": 5.6, "peaks": [[457.9, 0.7, 1.0], [460.2, 0.9, 1.2], [463.1, 0.8, 0.9], [465.5, 1.0, 1.1]]},
    "ti3": {"name": "Ti L2,3 (Ti3+)", "onset": 455.0, "so": 5.5, "peaks": [[456.8, 1.1, 1.0], [458.5, 1.3, 1.0], [462.2, 1.2, 0.9], [464.1, 1.4, 0.9]]},
}


def valence_fixture(state: str) -> None:
    rng = random.Random(SEED + (1 if state == "ti4" else 2))
    t = TI[state]
    e0, e1, n = 420.0, 480.0, 400
    energies = [e0 + (e1 - e0) * i / (n - 1) for i in range(n)]
    counts = []
    for e in energies:
        step = lambda x: 1.0 / (1.0 + math.exp(-x / 0.4))
        cont = 300.0 * (2 * step(e - t["onset"]) + step(e - t["onset"] - t["so"])) / 3
        lines = sum(900.0 * a * math.exp(-((e - c - 0.15) ** 2) / (2 * (1.2 * s) ** 2)) for c, s, a in t["peaks"])
        value = 4.0e9 * e ** -2.6 + cont + lines
        counts.append(round(max(0.0, value + rng.gauss(0, math.sqrt(max(value, 1.0)))), 2))
    fixture = {
        "energies_ev": energies,
        "counts": counts,
        "reference_edges_ev": {"N K": 401.0, TI["ti4"]["name"]: 456.0, TI["ti3"]["name"]: 455.0, "O K": 532.0},
        "ground_truth": {"edge": t["name"], "onset_ev": t["onset"]},
    }
    out = Path(__file__).parent / f"valence_{state}" / "input.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(fixture, indent=2) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
