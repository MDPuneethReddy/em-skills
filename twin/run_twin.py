#!/usr/bin/env python3
"""Run the registry's skills on data from the TEM-view digital twin.

Each case turns twin data (twin/dump.mjs) into the skill's own input.json format, using only the
preprocessing an agent would do with real data (radial averages, line profiles, binning, normalisation),
and runs the skill's verify.py unchanged. The ground truth is what the twin simulated, never the skill's
own output.

    python3 twin/run_twin.py twin.json [--update-expected]

Every case has an expected outcome in twin/expected.json, with the reason. The run fails when an outcome
differs from it in either direction: a regression, or a skill that now passes a case it used to fail
(update expected.json in the same change). A markdown table goes to $GITHUB_STEP_SUMMARY when set.
"""
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SK = ROOT / "skills"
EXPECTED = Path(__file__).parent / "expected.json"


def gblur(a, s):
    ky, kx = np.fft.fftfreq(a.shape[0])[:, None], np.fft.fftfreq(a.shape[1])[None, :]
    return np.real(np.fft.ifft2(np.fft.fft2(a) * np.exp(-2 * (math.pi * s) ** 2 * (kx ** 2 + ky ** 2))))


def bilinear(a, x, y):
    x0, y0 = np.floor(x).astype(int), np.floor(y).astype(int)
    fx, fy = x - x0, y - y0
    x0, y0 = np.clip(x0, 0, a.shape[1] - 2), np.clip(y0, 0, a.shape[0] - 2)
    return a[y0, x0] * (1 - fx) * (1 - fy) + a[y0, x0 + 1] * fx * (1 - fy) + a[y0 + 1, x0] * (1 - fx) * fy + a[y0 + 1, x0 + 1] * fx * fy


def cases(T):
    """Yields (skill, case, fixture, note)."""
    # ------------------------------------------------ eels-edge-id: SrTiO3 core loss across the grain boundary
    e = T["eels"]
    refs = {name: E for name, E, _ in e["edges"] if 380 <= E <= 520}
    keyname = {key: name for name, _, key in e["edges"]}
    for site in ("bulk", "boundary"):
        s = e[site]
        E = s["start"] + s["step"] * (np.arange(len(s["counts"])) + 0.5)
        sel = (E >= 400) & (E < 500)
        Es, Is = E[sel], np.array(s["counts"])[sel]
        idx = np.linspace(0, len(Es) - 1, 400).round().astype(int)
        ti = max(("Ti", "Ti3"), key=lambda k: s["comp"].get(k, 0))
        truth = {"edge": keyname[ti], "onset_ev": dict((n, v) for n, v, _ in e["edges"])[keyname[ti]]}
        yield ("eels-edge-id", f"sto_{site}", {"energies_ev": Es[idx].tolist(), "counts": Is[idx].tolist(), "reference_edges_ev": refs, "ground_truth": truth},
               f"spectrum image, columns {s['band']} of 32; the twin puts {'Ti³⁺' if ti == 'Ti3' else 'Ti⁴⁺'} there")

    # ------------------------------------------------ edax-phase-map: SrTiO3 EDS, 0-10 keV
    d = T["eds"]
    c = d["cal"]
    Ek = c.get("energy_start_keV", 0.0) + c.get("energy_keV_per_channel", 0.01) * np.arange(len(d["counts"]))
    lines = {"O": 0.525, "Sr": 1.806, "Ti": 4.511}
    truth = sorted(set(d["elements"]) & set(lines))
    yield ("edax-phase-map", "sto", {"energies_kev": Ek[:1000].tolist(), "counts": d["counts"][:1000], "reference_lines_kev": lines, "ground_truth": {"elements": truth}},
           "references O Kα, Sr Lα, Ti Kα")
    yield ("edax-phase-map", "sto_cu_reference", {"energies_kev": Ek[:1000].tolist(), "counts": d["counts"][:1000], "reference_lines_kev": {**lines, "Cu": 8.048}, "ground_truth": {"elements": truth}},
           "Cu Kα added to the references; the specimen has none, but the twin adds a Cu system peak as real holders do")

    # ------------------------------------------------ ctf-fitter: apoferritin micrograph, normalised Thon rings
    m = T["spa_apo"]
    M, px = m["M"], m["px"]
    img = np.array(m["img"]).reshape(M, M)
    ps = np.abs(np.fft.fftshift(np.fft.fft2((img - img.mean()) * np.outer(np.hanning(M), np.hanning(M))))) ** 2
    yy, xx = np.indices(ps.shape) - M // 2
    r = np.hypot(xx, yy).round().astype(int)
    prof = np.bincount(r.ravel(), ps.ravel()) / np.maximum(np.bincount(r.ravel()), 1)
    s = np.arange(len(prof)) / (M * px)
    lam = 12.2643 / math.sqrt(m["kV"] * 1e3 * (1 + 0.97845e-6 * m["kV"] * 1e3))
    ok = (s > 0.03) & (s < 0.15)
    s2 = np.linspace(s[ok][0] ** 2, s[ok][-1] ** 2, 400)  # uniform in s²: constant ring period
    p2 = np.interp(np.sqrt(s2), s[ok], np.log(prof[ok]))
    w = max(3, int(0.005 / (s2[1] - s2[0])))
    lo = np.array([p2[max(0, i - w):i + w + 1].min() for i in range(len(p2))])
    hi = np.array([p2[max(0, i - w):i + w + 1].max() for i in range(len(p2))])
    yield ("ctf-fitter", "apo_micrograph", {"wavelength_angstrom": lam, "envelope_alpha": 0.0, "s_values": np.sqrt(s2).tolist(),
           "power_spectrum": np.clip((p2 - lo) / np.maximum(hi - lo, 1e-9), 0, 1).tolist(), "ground_truth": {"defocus_angstrom": -m["dfTrue_A"]}},
           f"{M}² at {px} Å/px, {m['kV']} kV; rings normalised 0..1 (envelope removed); the skill models neither Cs ({m['Cs_mm']} mm) nor amplitude contrast")

    # ------------------------------------------------ lattice-dspacing: SrTiO3 HAADF
    st = T["stem"]
    n, px = st["n"], st["px"]
    img = gblur(np.array(st["img"]).reshape(n, n), 0.6)
    p0 = img[n // 2 - 3:n // 2 + 4, :].mean(axis=0)
    yield ("lattice-dspacing", "sto_row_profile", {"intensity": (100 * (p0 - p0.min()) / (p0.max() - p0.min())).tolist(), "pixel_size_note": f"{px:.4f} Å/px",
           "ground_truth": {"d_spacing_px": st["a"] / px, "n_peaks": int((n - 1) / (st["a"] / px)) + 1}},
           "a row profile along the image x axis, as the fixture assumes; the specimen's grains are rotated (tilt grain boundary)")
    h = np.array(st["img"]).reshape(n, n)[:, : n // 2]
    F = np.abs(np.fft.fft2(h - h.mean()))
    F[0, 0] = 0
    F[:, (n // 2) // 2:] = 0
    iy, ix = np.unravel_index(np.argmax(F), F.shape)
    fx, fy = ix / (n // 2), (iy if iy < n // 2 else iy - n) / n
    k = math.hypot(fx, fy)
    u = np.array([fx, fy]) / k
    v = np.array([-u[1], u[0]])
    refl = {"100": st["a"], "110": st["a"] / math.sqrt(2), "200": st["a"] / 2, "210": st["a"] / math.sqrt(5)}
    hkl, d_true = min(refl.items(), key=lambda kv: abs(kv[1] - px / k))
    t = np.arange(100) - 50
    prof = np.mean([bilinear(img, n / 4 + t * u[0] + q * v[0], n / 2 + t * u[1] + q * v[1]) for q in range(-6, 7)], axis=0)
    yield ("lattice-dspacing", "sto_lattice_profile", {"intensity": (100 * (prof - prof.min()) / (prof.max() - prof.min())).tolist(), "pixel_size_note": f"{px:.4f} Å/px",
           "ground_truth": {"d_spacing_px": d_true / px, "n_peaks": int(round(100 / (d_true / px)))}},
           f"one grain, profile along its strongest lattice vector; SrTiO₃ ({hkl}) {d_true:.3f} Å = {d_true / px:.2f} px")

    # ------------------------------------------------ stem-drift-lock
    dr = T["drift"]
    n = dr["n"]
    c0 = n // 2 - 10
    fr = [np.array(f).reshape(n, n)[c0:c0 + 20, c0:c0 + 20] for f in dr["frames"]]
    mx = max(f.max() for f in fr)
    yield ("stem-drift-lock", "sto_haadf", {"crop_size": 20, "frames": [(100 * f / mx).round(3).tolist() for f in fr], "ground_truth": {"shifts": dr["shifts"]}},
           "each frame re-rendered with fresh shot noise, the stage moved by known whole pixels")

    # ------------------------------------------------ particle-picker: apoferritin, binned ×4
    m = T["spa_apo"]
    M, b = m["M"], 4
    small = -gblur(np.array(m["img"]).reshape(M, M), 6).reshape(M // b, b, M // b, b).mean(axis=(1, 3))
    parts = [[x / b - 0.5, y / b - 0.5] for x, y in m["parts"]]
    for tag, im2 in (("zscore", 20 + 6 * (small - np.median(small)) / small.std()), ("minmax", 100 * (small - small.min()) / (small.max() - small.min()))):
        yield ("particle-picker", f"apo_bin4_{tag}", {"width": M // b, "height": M // b, "image": im2.round(2).tolist(), "ground_truth": {"positions": parts}},
               f"{len(parts)} particles; inverted, low-passed, binned ×4, scaled {tag}; the twin's own picker: precision {m['twinPicks']['precision']:.2f}, recall {m['twinPicks']['recall']:.2f}")

    # ------------------------------------------------ cryo2d-classify: apoferritin vs β-galactosidase
    boxes, radial, labels = [], [], []
    for lab, nm in enumerate(("apo", "bgal")):
        m = T["spa_" + nm]
        M, N = m["M"], m["N"]
        img = gblur(np.array(m["img"]).reshape(M, M), 2)
        yy, xx = np.indices((N, N)) - N / 2 + 0.5
        rr = (np.hypot(xx, yy) / 2).astype(int)
        for x, y in m["parts"][:12]:
            x0, y0 = int(round(x)) - N // 2, int(round(y)) - N // 2
            if x0 < 0 or y0 < 0 or x0 + N > M or y0 + N > M:
                continue
            box = img[y0:y0 + N, x0:x0 + N]
            bb = box.reshape(8, N // 8, 8, N // 8).mean(axis=(1, 3))
            boxes.append(((bb - bb.mean()) / bb.std()).ravel().tolist())
            p = (np.bincount(rr.ravel(), box.ravel()) / np.bincount(rr.ravel()))[:16]
            radial.append(((p - p.mean()) / p.std()).tolist())
            labels.append(lab)
    o = np.random.default_rng(0).permutation(len(labels))
    gt = {"n_classes": 2, "labels": [labels[i] for i in o]}
    yield ("cryo2d-classify", "apo_vs_bgal_boxes", {"particles": [boxes[i] for i in o], "grid_size": 8, "ground_truth": gt},
           f"{labels.count(0)} + {labels.count(1)} single particles, same defocus and pixel size, low-passed, 8×8")
    yield ("cryo2d-classify", "apo_vs_bgal_radial", {"particles": [radial[i] for i in o], "grid_size": 4, "ground_truth": gt},
           "the same particles as rotational averages (the skill does no in-plane alignment)")

    # ------------------------------------------------ tomo-align: one gold bead through ±60° HAADF series
    tm = T["tomo"]
    N = tm["N"]
    c = N / 2 - 0.5
    bead = tm["beads"][2]
    xi = int(round(c + bead["x"] + 0.5))
    pix = (np.arange(N) - c).tolist()
    for ser in tm["series"]:
        yield ("tomo-align", f"bead_seed{ser['seed']}", {"pixels": pix, "angles_deg": tm["angles"],
               "projections": [np.array(p).reshape(N, N)[:, xi - 3:xi + 4].sum(axis=1).round(3).tolist() for p in ser["proj"]],
               "ground_truth": {"x0": bead["y"], "z0": -bead["z"], "shifts_px": [float(sv) for _, sv in ser["shifts"]]}},
               "1 px rms whole-pixel jitter, shot noise, carbon film")


def run_case(skill, fixture):
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "input.json").write_text(json.dumps(fixture))
        p = subprocess.run([sys.executable, "-I", "verify.py", "--fixture", d], cwd=SK / skill, capture_output=True, text=True, timeout=300)
    try:
        return json.loads(p.stdout)
    except json.JSONDecodeError:
        return {"ok": False, "error": (p.stderr or p.stdout)[-500:]}


def main():
    T = json.loads(Path(sys.argv[1]).read_text())
    update = "--update-expected" in sys.argv
    expected = json.loads(EXPECTED.read_text()) if EXPECTED.exists() else {}
    rows, bad = [], []
    for skill, case, fixture, note in cases(T):
        r = run_case(skill, fixture)
        cid = f"{skill}/{case}"
        got = "pass" if r.get("ok") else "fail"
        exp = expected.get(cid, {}).get("expect")
        mark = "ok" if got == exp else ("NEW" if exp is None else "MISMATCH")
        if mark != "ok":
            bad.append(cid)
        rows.append({"case": cid, "outcome": got, "expected": exp, "status": mark, "note": note, "why": expected.get(cid, {}).get("why", ""),
                     "result": r.get("result"), "diagnostics": r.get("diagnostics"), "error": r.get("error")})
        print(f"{got.upper():4} {mark:8} {cid:42} {json.dumps(r.get('result'), ensure_ascii=False)[:110]}")
    Path("twin-results.json").write_text(json.dumps(rows, indent=1, ensure_ascii=False))
    if update:
        EXPECTED.write_text(json.dumps({x["case"]: {"expect": x["outcome"], "why": x["why"] or "TODO"} for x in rows}, indent=2, ensure_ascii=False) + "\n")
        print(f"wrote {EXPECTED}")
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write("## Skills on the TEM-view digital twin\n\n| case | outcome | expected | why |\n|---|---|---|---|\n")
            for x in rows:
                f.write(f"| `{x['case']}` | {x['outcome']} | {x['expected'] or '—'} | {x['why']} |\n")
    if bad and not update:
        print(f"\n{len(bad)} case(s) differ from twin/expected.json: {', '.join(bad)}")
        return 1
    print(f"\n{len(rows)} cases, all as expected")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
