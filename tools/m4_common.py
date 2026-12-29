"""Shared machinery of the M4 studies (tools/m4_*.py): track LINAC4 variants, compare, tabulate.

Beams: LINAC4 from 3 MeV, MEBT -> DTL -> CCDTL -> PIMS chained (each section's deck on the end beam
of the previous one; dead particles are carried along, flagged, so particles keep their identity),
and the transfer line (nominal 2019 deck on its own input beam). Each variant runs in its own
process (constants are chosen at import, D24) and stores its end beams in reference/runs/m4/<variant>;
a stored variant is reused unless --rerun is given (the travel reference is TRAVEL bit for bit).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / "reference/runs/m4"
CHAIN = [("MEBT", "3.chopper/chopperoff.txt"), ("DTL", "4.DTL/DTL2015.txt"),
         ("CCDTL", "5.CCDTL/CCDTL.txt"), ("PIMS", "6.PIMS/PIMS.txt")]
CHAIN_INPUT = "3.chopper/MEBT_IN.DAT"
TL = ("TL", "7.TransferLine/nominal2019/L4T.txt", "7.TransferLine/nominal2019/LAYOUTDB_TLSTART.dat")
SECTIONS = [s for s, _ in CHAIN] + [TL[0]]
MOMENTS = ["wc", "sig_x", "sig_y", "sig_phi", "sig_w", "erms_x", "erms_y", "erms_phiw"]
COORDS = ["x", "x'", "y", "y'", "phase", "W"]


def run_child(variant: str, outdir: Path, prepare=None, transform=None):
    """Track the chain and the transfer line in this process. ``prepare(beam)`` changes an input
    beam (after FLAGDEAD), ``transform(line)`` returns the line to track (e.g. with swaps)."""
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead, read_dat
    from xtravel.lattice import line_from_deck
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    outdir.mkdir(parents=True, exist_ok=True)

    def prep(beam):
        beam = flag_dead(beam)
        return prepare(beam) if prepare else beam

    def track(deck, beam):
        line, _ = line_from_deck(read_deck(deck), beam)
        if transform:
            line = transform(line)
        line.build_tracker()
        p = particles_from_beam(beam)
        t = time.perf_counter()
        line.track(p)
        return beam_from_particles(p, beam), time.perf_counter() - t

    times = {}
    beam = prep(read_dat(repo / CHAIN_INPUT))
    for name, deck in CHAIN:
        beam, times[name] = track(repo / deck, beam)
        np.savez(outdir / f"{name}.npz", cord=beam.cord, p0=beam.p0, mass=beam.mass)
        print(f"  {variant} {name}: {times[name]:.0f} s, alive {int((beam.cord[:, 6] == 0).sum())}",
              flush=True)
    name, deck, inp = TL
    end, times[name] = track(repo / deck, prep(read_dat(repo / inp)))
    np.savez(outdir / f"{name}.npz", cord=end.cord, p0=end.p0, mass=end.mass)
    (outdir / "times.json").write_text(json.dumps(times))


def run_variants(script: str, variants: dict, rerun: bool) -> dict:
    """Run ``script --child <variant> <dir>`` for every variant without stored results, with
    XTRAVEL_CONSTANTS = variants[variant]. Returns the tracking times."""
    times = {}
    for variant, consts in variants.items():
        done = RUNS / variant / "times.json"
        if not done.exists() or rerun:
            env = dict(os.environ, XTRAVEL_CONSTANTS=consts)
            t = time.perf_counter()
            subprocess.run([sys.executable, "-W", "ignore", script, "--child", variant,
                            str(RUNS / variant)], env=env, check=True, cwd=Path.home())
            print(f"{variant}: done ({time.perf_counter() - t:.0f} s)", flush=True)
        times[variant] = json.loads(done.read_text())
    return times


def load(variant: str, section: str):
    d = np.load(RUNS / variant / f"{section}.npz")
    return d["cord"], float(d["p0"]), float(d["mass"])


def physical(cord, p0):
    """(x, x', y, y', phase, W) of every particle; W from each particle's own mass."""
    p1 = p0 * (1.0 + cord[:, 5])
    m = cord[:, 8]
    w = np.sqrt(p1 * p1 + m * m) - m
    return np.column_stack([cord[:, 0], cord[:, 1], cord[:, 2], cord[:, 3], cord[:, 4], w])


def compare(section: str, base: str, variant: str):
    from xtravel.stats import moments
    cb, p0b, mb = load(base, section)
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


def variant_tables(res: dict, base: str, variant: str) -> list:
    """Markdown: moments table and per-particle table of one variant against its base."""
    L = [f"| end of | alive {base} / {variant} | lost differently | P0 rel | mean dW [keV] | "
         + " | ".join(f"{k} rel" for k in MOMENTS) + " | centroid phase [deg] |",
         "|---|---|---|---|---|" + "---|" * len(MOMENTS) + "---|"]
    for s in SECTIONS:
        r = res[s]
        L.append(f"| {s} | {r['alive'][0]} / {r['alive'][1]} | {r['lost_differently']} | "
                 f"{r['p0_rel']:+.1e} | {r['w_mean_kev']:+.2e} | "
                 + " | ".join(f"{r['moments'][k]:+.1e}" for k in MOMENTS)
                 + f" | {r['moments']['dphic_deg']:+.1e} |")
    L += ["", "Per particle (alive in both), difference / rms of the beam, max and rms over particles:", "",
          "| end of | " + " | ".join(COORDS) + " |", "|---|" + "---|" * len(COORDS)]
    for s in SECTIONS:
        r = res[s]
        L.append(f"| {s} | " + " | ".join(f"{a:.1e} ({b:.1e})" for a, b in
                                         zip(r["max_over_rms"], r["rms_over_rms"])) + " |")
    return L + [""]


def times_table(times: dict) -> list:
    L = ["## Run times (xt.Line.track) [s]", "", "| variant | " + " | ".join(SECTIONS) + " |",
         "|---|" + "---|" * len(SECTIONS)]
    for v, t in times.items():
        L.append(f"| {v} | " + " | ".join(f"{t[s]:.0f}" for s in SECTIONS) + " |")
    return L + [""]
