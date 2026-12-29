"""M4.3: QuadrupoleTrv -> xt.Quadrupole, one effect at a time, on LINAC4.

usage: python3 tools/m4_quad.py [--rerun]

Variants (machinery and beams: tools/m4_common.py), each against `travel` (the bit-exact port):
  quad_roundtrip  frame converters around every unchanged QuadrupoleTrv (cost of the conversion)
  quad_mkm        every QuadrupoleTrv -> xt.Quadrupole model "mat-kick-mat" (xsuite's choice for
                  model "adaptive"), gradient fixed, k1 from the actual P0 (GradientQuadrupole)
  quad_exact      the same with model "mat-kick-mat-exact" (exact kinematics; checked against
                  "drift-kick-drift-exact" with 200 kicks on single quadrupoles)
  ulp             (from M4.1) noise floor

Also single quadrupoles without space charge: the first MEBT quadrupole on the 3 MeV MEBT input and
the first transfer-line quadrupole on the 160 MeV TL input; the mat-kick-mat phase difference is
checked against the analytic one. Writes docs/validation/m4_3_quadrupole/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from m4_common import (CHAIN, CHAIN_INPUT, ROOT, SECTIONS, TL, compare, run_child,  # noqa: E402
                       run_variants, times_table, variant_tables)
from m4_drift import input_angles  # noqa: E402

OUT = ROOT / "docs/validation/m4_3_quadrupole"
VARIANTS = {"travel": "travel", "ulp": "travel", "quad_roundtrip": "travel", "quad_mkm": "travel",
            "quad_exact": "travel"}
SWAP = {"quad_roundtrip": "roundtrip", "quad_mkm": "mat-kick-mat", "quad_exact": "mat-kick-mat-exact"}


def child(variant: str, outdir: Path):
    from xtravel.native import swap_line
    if variant == "ulp":
        raise SystemExit("run tools/m4_constants.py first: it makes the ulp variant")
    how = SWAP.get(variant)
    run_child(variant, outdir, transform=(lambda line: swap_line(line, quad=how)) if how else None)


def _path_xt(x, xp, k2, h, n=400):
    """xtrack mat-kick-mat path length over h for one plane: 0.5 * integral of x'(s)^2 (Simpson)."""
    s = np.linspace(0.0, h, n + 1)[None, :]
    k = np.sqrt(np.abs(k2))[:, None]
    foc = (k2 > 0)[:, None]
    ks = k * s
    c = np.where(foc, np.cos(ks), np.cosh(ks))
    dc = np.where(foc, -k * np.sin(ks), k * np.sinh(ks))          # C'(s)
    xps = x[:, None] * dc + xp[:, None] * c                       # x'(s)
    w = np.ones(n + 1)
    w[1:-1:2], w[2:-1:2] = 4, 2
    return 0.5 * (xps ** 2 * w).sum(axis=1) * h / (3 * n)


def _matrix(x, xp, k2, h):
    k = np.sqrt(np.abs(k2))
    kh = k * h
    foc = k2 > 0
    c = np.where(foc, np.cos(kh), np.cosh(kh))
    s = np.where(foc, np.sin(kh) / k, np.sinh(kh) / k)
    dc = np.where(foc, -k * np.sin(kh), k * np.sinh(kh))
    return x * c + xp * s, x * dc + xp * c


def analytic_dphi(cord, p0, w, length, gradient):
    """Phase of mat-kick-mat minus TRAVEL for a quadrupole in two half sections (NS = 1)."""
    from xtravel.constants import CLIGHT
    x, xp, y, yp = (cord[:, i].copy() for i in range(4))
    p1 = p0 * (1 + cord[:, 5])
    beta = p1 / np.sqrt(p1 ** 2 + cord[:, 8] ** 2)
    k2 = gradient * CLIGHT * 1e-9 * cord[:, 7] / p1
    h = 0.5 * length
    total = np.zeros(len(x))
    for _ in range(2):
        f1 = np.sqrt(np.abs(1 + np.tan(xp) ** 2 + np.tan(yp) ** 2))
        path_xt = h + _path_xt(x, xp, k2, h) + _path_xt(y, yp, -k2, h)
        x, xp = _matrix(x, xp, k2, h)
        y, yp = _matrix(y, yp, -k2, h)
        f2 = np.sqrt(1 + np.tan(xp) ** 2 + np.tan(yp) ** 2)
        path_trv = h * 2 / (1 / f1 + 1 / f2)
        total += w / (beta * CLIGHT) * (path_xt - path_trv)
    return total


def one_quad():
    import xtrack as xt
    from xtravel.beam_elements import QuadrupoleTrv, ToNativeTrv, ToTravelTrv, twopifreq_from_freq
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.deck import card_data, read_deck
    from xtravel.io import flag_dead, read_dat
    from xtravel.native import GradientQuadrupole
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    rows = []
    cases = (("MEBT input, 3 MeV", CHAIN_INPUT, CHAIN[0][1]), ("TL input, 160 MeV", TL[2], TL[1]))
    for label, inp, deck in cases:
        beam = flag_dead(read_dat(repo / inp))
        card = next(c for c in read_deck(repo / deck).cards if c.ntype == 5)
        d = card_data(card)
        length, b, a = float(d[1]), float(d[2]), float(d[3])
        w = twopifreq_from_freq(beam.freq)
        al = beam.cord[:, 6] == 0

        def run(els):
            line = xt.Line(elements=els)
            line.config.XTRACK_GLOBAL_XY_LIMIT = None
            line.build_tracker()
            p = particles_from_beam(beam)
            line.track(p)
            return beam_from_particles(p, beam).cord[al]

        ref = run([QuadrupoleTrv(length=length, bstrength=b, raper=a, ns=1, twopifreq=w)])
        rms = ref.std(axis=0)
        an = analytic_dphi(beam.cord[al], beam.p0, w, length, b / a)
        for model, kicks in (("mat-kick-mat", 0), ("adaptive", 0), ("mat-kick-mat-exact", 0),
                             ("drift-kick-drift-exact", 200)):
            out = run([ToNativeTrv(twopifreq=w), GradientQuadrupole(length / 2, b / a, model, kicks),
                       GradientQuadrupole(length / 2, b / a, model, kicks), ToTravelTrv(twopifreq=w)])
            d = np.abs(out - ref).max(axis=0) / rms
            err = float(np.abs(out[:, 4] - ref[:, 4] - an).max()) if model in ("mat-kick-mat", "adaptive") else None
            rows.append({"beam": label, "card": card.index, "length": length, "gradient": b / a,
                         "model": model, "kicks": kicks, "d": d[:5].tolist(),
                         "dphi_max_deg": float(np.degrees(np.abs(out[:, 4] - ref[:, 4]).max())),
                         "dphi_err": err, "max_angle": float(np.abs(np.r_[ref[:, 1], ref[:, 3]]).max())})
    return rows


def quad_inventory():
    from xtravel.beam_elements import QuadrupoleTrv
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead, read_dat
    from xtravel.lattice import line_from_deck
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    inv = {}
    for name, deck, inp in [(n, d, CHAIN_INPUT) for n, d in CHAIN] + [TL]:
        line, _ = line_from_deck(read_deck(repo / deck), flag_dead(read_dat(repo / inp)))
        qs = [e for e in (line.element_dict[n] for n in line.element_names)
              if isinstance(e, QuadrupoleTrv)]
        inv[name] = (len(qs), float(sum(e.length / e.ns * 0.5 * e.n_half_steps for e in qs)))
    return inv


def write_report(res, times, one, inv, ang):
    L = ["# M4.3 - QuadrupoleTrv against xt.Quadrupole (LINAC4)", "",
         "Generated by `tools/m4_quad.py`. A swapped quadrupole is `ToNativeTrv`, `GradientQuadrupole`",
         "(an `xt.Quadrupole` whose k1 = G c 1e-9 q0 / P0 is set from the actual P0 before every track,",
         "G = BSTRENGTH / PAPER as in TRAVEL), `ToTravelTrv` (D25, D26). Everything else stays `*Trv`.",
         "LINAC4 from 3 MeV: MEBT -> DTL -> CCDTL -> PIMS chained (62-65 mA, space charge on); transfer",
         "line: nominal 2019.", "",
         "## The models", "",
         "| | transverse | time of flight per half section h |", "|---|---|---|",
         "| TRAVEL `QUADR` | thick linear matrix in (x, x'), K^2 = G c q / P of the particle | dt = h / ((vz1 + vz2)/2), vz = beta c / sqrt(1 + tan^2 x' + tan^2 y') at the two ends |",
         "| xt.Quadrupole `mat-kick-mat` | the same matrix in (x, px/(1+delta)), K^2 = k1 chi/(1+delta) | path h + (1/2) integral of (x'^2 + y'^2) along the trajectory |",
         "| xt.Quadrupole `mat-kick-mat-exact` | exact kinematics (beyond the paraxial matrix) | exact |",
         "",
         "So `mat-kick-mat` = TRAVEL in x, x', y, y'; the phases differ because TRAVEL averages the speeds",
         "at the two ends of each half section (a trapezoid rule for the path) where xtrack integrates",
         "the path along the trajectory. The difference is second order in the angles times (K h)^2.", "",
         "## Single quadrupole, no space charge", "",
         "Max difference to `QuadrupoleTrv` / rms of the beam; last column: mat-kick-mat phase minus the",
         "analytic difference (trapezoid against integral).", "",
         "| beam | card | L [m] | G [T/m] | model | kicks | x | x' | y | y' | phase | max dphi [deg] | dphi - analytic [rad] |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in one:
        err = f"{r['dphi_err']:.0e}" if r["dphi_err"] is not None else "-"
        L.append(f"| {r['beam']} | {r['card']} | {r['length']:.4f} | {r['gradient']:.2f} | {r['model']} | "
                 f"{r['kicks']} | " + " | ".join(f"{v:.1e}" for v in r["d"])
                 + f" | {r['dphi_max_deg']:.1e} | {err} |")
    L += ["", "## Quadrupoles per section", "",
          "| section | QuadrupoleTrv elements | quadrupole length [m] | rms x', y' at entry [mrad] |",
          "|---|---|---|---|"]
    for s in SECTIONS:
        L.append(f"| {s} | {inv[s][0]} | {inv[s][1]:.3f} | {1e3 * ang[s][0]:.2f}, {1e3 * ang[s][1]:.2f} |")
    L.append("")
    for v in ("quad_roundtrip", "quad_mkm", "quad_exact", "ulp"):
        L += [f"## {v} (against travel)", ""] + variant_tables(res[v], "travel", v)
    L += times_table(times)
    (OUT / "report.md").write_text("\n".join(L))
    (OUT / "results.json").write_text(json.dumps({"chain": res, "one_quad": one, "inventory": inv,
                                                  "input_angles": ang}, indent=1))


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--child":
        child(sys.argv[2], Path(sys.argv[3]))
        return 0
    OUT.mkdir(parents=True, exist_ok=True)
    one = one_quad()
    times = run_variants(__file__, VARIANTS, "--rerun" in sys.argv)
    res = {v: {s: compare(s, "travel", v) for s in SECTIONS}
           for v in ("quad_roundtrip", "quad_mkm", "quad_exact", "ulp")}
    write_report(res, times, one, quad_inventory(), input_angles())
    print("M4.3 quadrupole: report written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
