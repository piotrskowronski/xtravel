"""M4.1: TRAVEL's constants -> CODATA 2018, one effect at a time, on LINAC4.

usage: python3 tools/m4_constants.py [--rerun]

Variants, each tracked by xtravel (decks as xt.Lines) in its own process:
  travel   TRAVEL's constants (Params.f90), the bit-exact port (reference of this study)
  codata   CODATA 2018 constants in every kernel and in Python (XTRAVEL_CONSTANTS=codata, D24)
  massnhi  TRAVEL's constants; the input beams carry TRAVEL's own H- mass MASSNHI = 0.9392943081 GeV
           (the LINAC4 linac beams of the repository have 0.939, rounded), same kinetic energies
  mass     TRAVEL's constants; the input beams carry the CODATA H- mass (m_p + 2 m_e - 14.35 eV),
           same kinetic energies; compared with massnhi (the pure CODATA mass change)
  ulp      TRAVEL's constants, x of every input particle moved by +1 ULP: the noise floor (M0.6)

Beams: LINAC4 from 3 MeV, MEBT -> DTL -> CCDTL -> PIMS chained (each section's deck on the end beam
of the previous one; dead particles are carried along, flagged, so particles keep their identity),
and the transfer line (nominal 2019 deck on its own input beam). The beam at the end of each section
is compared with the travel variant. Writes docs/validation/m4_1_constants/.
"""
from __future__ import annotations

import dataclasses
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs/validation/m4_1_constants"
RUNS = ROOT / "reference/runs/m4_constants"
CHAIN = [("MEBT", "3.chopper/chopperoff.txt"), ("DTL", "4.DTL/DTL2015.txt"),
         ("CCDTL", "5.CCDTL/CCDTL.txt"), ("PIMS", "6.PIMS/PIMS.txt")]
CHAIN_INPUT = "3.chopper/MEBT_IN.DAT"
TL = ("TL", "7.TransferLine/nominal2019/L4T.txt", "7.TransferLine/nominal2019/LAYOUTDB_TLSTART.dat")
VARIANTS = {"travel": "travel", "codata": "codata", "massnhi": "travel", "mass": "travel",
            "ulp": "travel"}
# variant -> the variant it is compared with (one effect at a time)
BASE = {"codata": "travel", "massnhi": "travel", "mass": "massnhi", "ulp": "travel"}
MOMENTS = ["wc", "sig_x", "sig_y", "sig_phi", "sig_w", "erms_x", "erms_y", "erms_phiw"]
COORDS = ["x", "x'", "y", "y'", "phase", "W"]


def codata_h_minus_mass() -> float:
    mp, me = 0.93827208816, 0.51099895000e-3      # CODATA 2018 [GeV]
    return mp + 2 * me - 13.598434e-9 - 0.754195e-9


def with_mass(beam, mass: float):
    """The same beam with rest mass ``mass`` (header and every particle), each particle keeping its
    kinetic energy; P0 is the momentum of the reference kinetic energy."""
    c = beam.cord.copy()
    m_old = c[:, 8]
    p1 = beam.p0 * (1.0 + c[:, 5])
    w = np.sqrt(p1 * p1 + m_old * m_old) - m_old
    w0 = np.sqrt(beam.p0 ** 2 + beam.mass ** 2) - beam.mass
    p0 = np.sqrt(w0 * (w0 + 2 * mass))
    c[:, 5] = np.sqrt(w * (w + 2 * mass)) / p0 - 1.0
    c[:, 8] = mass
    return dataclasses.replace(beam, p0=float(p0), mass=mass, cord=c)


def with_ulp(beam):
    c = beam.cord.copy()
    c[:, 0] = np.nextafter(c[:, 0], np.inf)
    return dataclasses.replace(beam, cord=c)


def child(variant: str, outdir: Path):
    """Track the chain and the transfer line with the constants of this process."""
    from xtravel import constants
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead, read_dat
    from xtravel.lattice import line_from_deck
    from xtravel.repos import linac4_repository
    assert constants.CONSTANTS == VARIANTS[variant], (constants.CONSTANTS, variant)
    repo = linac4_repository()
    outdir.mkdir(parents=True, exist_ok=True)

    def prepare(beam):
        beam = flag_dead(beam)
        if variant == "mass":
            beam = with_mass(beam, codata_h_minus_mass())
        elif variant == "massnhi":
            beam = with_mass(beam, constants.MASSNHI)
        elif variant == "ulp":
            beam = with_ulp(beam)
        return beam

    def track(deck, beam):
        line, _ = line_from_deck(read_deck(deck), beam)
        line.build_tracker()
        p = particles_from_beam(beam)
        t = time.perf_counter()
        line.track(p)
        end = beam_from_particles(p, beam)
        return end, time.perf_counter() - t

    times = {}
    beam = prepare(read_dat(repo / CHAIN_INPUT))
    for name, deck in CHAIN:
        beam, times[name] = track(repo / deck, beam)
        np.savez(outdir / f"{name}.npz", cord=beam.cord, p0=beam.p0, mass=beam.mass)
        print(f"  {variant} {name}: {times[name]:.0f} s, alive {int((beam.cord[:, 6] == 0).sum())}",
              flush=True)
    name, deck, inp = TL
    end, times[name] = track(repo / deck, prepare(read_dat(repo / inp)))
    np.savez(outdir / f"{name}.npz", cord=end.cord, p0=end.p0, mass=end.mass)
    (outdir / "times.json").write_text(json.dumps(times))


def load(variant: str, section: str):
    d = np.load(RUNS / variant / f"{section}.npz")
    return d["cord"], float(d["p0"]), float(d["mass"])


def physical(cord, p0):
    """(x, x', y, y', phase, W) of every particle; W from each particle's own mass."""
    p1 = p0 * (1.0 + cord[:, 5])
    m = cord[:, 8]
    w = np.sqrt(p1 * p1 + m * m) - m
    return np.column_stack([cord[:, 0], cord[:, 1], cord[:, 2], cord[:, 3], cord[:, 4], w])


def compare(section: str, variant: str):
    from xtravel.stats import moments
    cb, p0b, mb = load(BASE[variant], section)
    cv, p0v, mv = load(variant, section)
    ab, av = cb[:, 6] == 0, cv[:, 6] == 0
    both = ab & av
    mb_, mv_ = moments(cb, p0b, mb), moments(cv, p0v, mv)
    rel = {}
    for k in MOMENTS:
        rel[k] = (mv_[k] - mb_[k]) / mb_[k] if mb_[k] != 0 else float("nan")
    rel["dphic_deg"] = np.degrees(mv_["dphic"] - mb_["dphic"])
    xb, xv = physical(cb, p0b)[both], physical(cv, p0v)[both]
    rms = xb.std(axis=0)
    d = (xv - xb) / rms
    return {"alive": (int(ab.sum()), int(av.sum())), "lost_differently": int((ab != av).sum()),
            "moments": rel, "max_over_rms": np.abs(d).max(axis=0).tolist(),
            "rms_over_rms": np.sqrt((d * d).mean(axis=0)).tolist(),
            "p0_rel": (p0v - p0b) / p0b, "w_mean_kev": 1e6 * float((xv[:, 5] - xb[:, 5]).mean())}


def write_report(res, times):
    from xtravel import constants as T
    sections = [s for s, _ in CHAIN] + [TL[0]]
    mh = codata_h_minus_mass()
    L = ["# M4.1 - TRAVEL's constants against CODATA 2018 (LINAC4)", "",
         "Generated by `tools/m4_constants.py`. Each variant changes one thing against the bit-exact",
         "port (`travel`); every deck runs as one xt.Line. LINAC4 from 3 MeV: MEBT -> DTL -> CCDTL ->",
         "PIMS chained (62-65 mA, space charge on); transfer line: nominal 2019 deck on its own input.",
         "", "| variant | what changes | size of the change |", "|---|---|---|",
         f"| codata | Q0, GEVC, EV..., c^2, DEGREE, masses in the code (`XTRAVEL_CONSTANTS=codata`, D24) "
         f"| Q0 {T.Q0 / 1.602176634e-19 - 1:+.2e}; GEVC vs 1e9 Q0/c in TRAVEL {T.GEVC / (1e9 * T.Q0 / T.CLIGHT) - 1:+.2e}; "
         f"c^2 {T.CLIGHT2 / 299792458.0 ** 2 - 1:+.1e}; DEGREE {T.DEGREE / (np.pi / 180) - 1:+.1e} |",
         f"| massnhi | H- rest mass of the linac input 0.939 -> {T.MASSNHI} GeV (TRAVEL's MASSNHI), same "
         f"kinetic energies | {T.MASSNHI / 0.939 - 1:+.2e} |",
         f"| mass | H- rest mass of all inputs {T.MASSNHI} -> {mh:.10f} GeV (CODATA: m_p + 2 m_e - "
         f"14.35 eV), same kinetic energies; against massnhi | {mh / T.MASSNHI - 1:+.2e} |",
         "| ulp | x of every input particle +1 ULP (noise floor, as M0.6) | ~1e-16 relative |", "",
         "Input masses: the LINAC4 linac beams of the repository (MEBT_IN.DAT and every stored section",
         f"input) carry 0.939 GeV, rounded ({0.939 / T.MASSNHI - 1:+.2e} against TRAVEL's MASSNHI); the "
         "transfer line's `LAYOUTDB_TLSTART.dat` carries MASSNHI. `massnhi` changes the linac input from",
         "0.939 to MASSNHI (no change for the transfer line); `mass` then goes from MASSNHI to CODATA and",
         "is compared with `massnhi`.", ""]
    for variant in ("codata", "massnhi", "mass", "ulp"):
        L += [f"## {variant} (against {BASE[variant]})", "",
              f"| end of | alive {BASE[variant]} / {variant} | lost differently | P0 rel | mean dW [keV] | "
              + " | ".join(f"{k} rel" for k in MOMENTS) + " | centroid phase [deg] |",
              "|---|---|---|---|---|" + "---|" * len(MOMENTS) + "---|"]
        for s in sections:
            r = res[variant][s]
            L.append(f"| {s} | {r['alive'][0]} / {r['alive'][1]} | {r['lost_differently']} | "
                     f"{r['p0_rel']:+.1e} | {r['w_mean_kev']:+.2e} | "
                     + " | ".join(f"{r['moments'][k]:+.1e}" for k in MOMENTS)
                     + f" | {r['moments']['dphic_deg']:+.1e} |")
        L += ["", "Per particle (alive in both), difference / rms of the beam, max and rms over particles:", "",
              "| end of | " + " | ".join(COORDS) + " |", "|---|" + "---|" * len(COORDS)]
        for s in sections:
            r = res[variant][s]
            L.append(f"| {s} | " + " | ".join(f"{a:.1e} ({b:.1e})" for a, b in
                                             zip(r["max_over_rms"], r["rms_over_rms"])) + " |")
        L.append("")
    L += ["## Run times (xt.Line.track) [s]", "", "| variant | " + " | ".join(sections) + " |",
          "|---|" + "---|" * len(sections)]
    for v, t in times.items():
        L.append(f"| {v} | " + " | ".join(f"{t[s]:.0f}" for s in sections) + " |")
    L.append("")
    (OUT / "report.md").write_text("\n".join(L))
    (OUT / "results.json").write_text(json.dumps(res, indent=1))


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--child":
        child(sys.argv[2], Path(sys.argv[3]))
        return 0
    OUT.mkdir(parents=True, exist_ok=True)
    times = {}
    for variant, consts in VARIANTS.items():
        if (RUNS / variant / "times.json").exists() and "--rerun" not in sys.argv:
            times[variant] = json.loads((RUNS / variant / "times.json").read_text())
            continue                       # results of an earlier run (same code); --rerun redoes
        env = dict(os.environ, XTRAVEL_CONSTANTS=consts)
        t = time.perf_counter()
        subprocess.run([sys.executable, "-W", "ignore", __file__, "--child", variant,
                        str(RUNS / variant)], env=env, check=True, cwd=Path.home())
        print(f"{variant}: done ({time.perf_counter() - t:.0f} s)", flush=True)
        times[variant] = json.loads((RUNS / variant / "times.json").read_text())
    sections = [s for s, _ in CHAIN] + [TL[0]]
    res = {v: {s: compare(s, v) for s in sections} for v in BASE}
    write_report(res, times)
    print("M4.1 constants: report written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
