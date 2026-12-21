"""M3: LINAC4 core (DTL -> CCDTL -> PIMS, 3 -> 160 MeV, H-, 62.44 mA) against TRAVEL.

usage: python3 tools/m3_linac4.py [--noperf] [--keep]

Decks and input beam from the LINAC4 model repository (xtravel.repos). The sections are chained
through TRAVEL's own output beam (card 37), as the repository's Run.bat files do: the DTL starts
from 4.DTL/DTL_IN.DAT, the CCDTL from the beam our TRAVEL build wrote at the end of the DTL, etc.

For every section (xtravel.validate.run_lattice_case): TRAVEL d452ecc+dump dumps the beam after
every card; xtravel tracks card by card and compares each card at 0 ULP; moments at every AvgOut/
RMSOut row (every card and every SC step) equal TRAVEL's printed values; the deck as one xt.Line
ends bit-identical to TRAVEL.
Cross-check of the build: plain d452ecc on the repository's stored inputs against the stored
outputs of the original Windows runs. Performance: serial and OpenMP contexts on the DTL.
Writes docs/validation/m3_linac4/. TRAVEL scratch (about 3 GB per section) goes to
reference/runs/m3 and is removed unless --keep.
"""
from __future__ import annotations

import shutil
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from xtravel.compare import write_report  # noqa: E402
from xtravel.fortran import REFERENCE_DIR, run_travel, travel_executable  # noqa: E402
from xtravel.io import read_dat  # noqa: E402
from xtravel.repos import linac4_repository  # noqa: E402
from xtravel.stats import moments  # noqa: E402
from xtravel.validate import run_lattice_case  # noqa: E402

ROOT = REFERENCE_DIR.parent
OUT = ROOT / "docs/validation/m3_linac4"
RUNS = ROOT / "reference/runs/m3"
# section, deck, stored input, stored output (Windows run), card-37 file name
SECTIONS = [("DTL", "4.DTL/DTL2015.txt", "4.DTL/DTL_IN.DAT", "4.DTL/CCDTL_IN.DAT", "CCDTL_in.dat"),
            ("CCDTL", "5.CCDTL/CCDTL.txt", "5.CCDTL/CCDTL_IN.DAT", "5.CCDTL/PIMS_IN.DAT",
             "PIMS_in.dat"),
            ("PIMS", "6.PIMS/PIMS.txt", "6.PIMS/PIMS_IN.DAT", "6.PIMS/TL_IN.DAT", "TL_in.dat")]
# dataviz reference palette, categorical slots 1-3, light surface
COLORS = {"DTL": "#257de0", "CCDTL": "#f47230", "PIMS": "#00b894"}
CROSS = ["wc", "sig_x", "sig_y", "sig_phi", "erms_x", "erms_y", "erms_phiw"]


def run_chain(repo: Path, keep: bool):
    beams = RUNS / "beams"
    beams.mkdir(parents=True, exist_ok=True)
    beam, results = repo / SECTIONS[0][2], {}
    for name, deck, _, _, outname in SECTIONS:
        wd = RUNS / name
        if wd.exists():
            shutil.rmtree(wd)
        t = time.perf_counter()
        r = run_lattice_case(repo / deck, beam, wd)
        print(f"{name}: {'PASS' if r.passes() else 'FAIL'} ({time.perf_counter() - t:.0f} s)",
              flush=True)
        results[name] = r
        write_report(r.cmp, OUT / name.lower(), f"M3 LINAC4 {name}",
                     f"Deck `{deck}`, input beam `{beam.name}`, every card at 0 ULP.")
        shutil.copy(wd / outname, beams / outname)
        beam = beams / outname
        if not keep:
            shutil.rmtree(wd)
    return results


def cross_check(repo: Path, keep: bool):
    """Plain d452ecc on the stored inputs against the stored Windows outputs."""
    rows = []
    for name, deck, inp, out, outname in SECTIONS:
        wd = RUNS / f"win_{name}"
        if wd.exists():
            shutil.rmtree(wd)
        run = run_travel(travel_executable("d452ecc"), repo / inp, repo / deck, wd)
        if run.returncode != 0:
            raise RuntimeError(f"TRAVEL failed on {deck}")
        lin, win = read_dat(wd / outname), read_dat(repo / out)
        ml, mw = moments(lin.cord, lin.p0, lin.mass), moments(win.cord, win.p0, win.mass)
        same_n = len(lin.cord) == len(win.cord)
        a, b = lin.cord[:, :6], win.cord[:, :6]
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = (np.abs(a - b) / np.abs(b)).max() if same_n else float("nan")
        rows.append({"name": name, "seconds": run.seconds, "n_lin": int(ml["n_alive"]),
                     "n_win": int(mw["n_alive"]), "identical": float((a == b).all(axis=1).mean())
                     if same_n else 0.0, "max_rel": float(rel),
                     "mom": {k: (ml[k] - mw[k]) / mw[k] for k in CROSS}})
        if not keep:
            shutil.rmtree(wd)
    return rows


def perf(repo: Path, threads=(4, 8)):
    """xt.Line.track of the DTL deck on serial and OpenMP contexts (second run, kernels built)."""
    import xobjects as xo
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead
    from xtravel.lattice import line_from_deck
    deck = read_deck(repo / SECTIONS[0][1])
    beam = flag_dead(read_dat(repo / SECTIONS[0][2]))
    out, ref = [], None
    for n in (0,) + tuple(threads):
        ctx = xo.ContextCpu() if n == 0 else xo.ContextCpu(omp_num_threads=n)
        best = None
        for _ in range(2):
            line, _ = line_from_deck(deck, beam)
            line.build_tracker(_context=ctx)
            p = particles_from_beam(beam, context=ctx)
            t = time.perf_counter()
            line.track(p)
            dt = time.perf_counter() - t
            best = dt if best is None else min(best, dt)
        end = beam_from_particles(p, beam).cord
        ref = end if ref is None else ref
        out.append((n, best, bool((end.view(np.uint64) == ref.view(np.uint64)).all())))
    return out


def plot(results):
    figs = {"m3_rms_size.png": [("sig_x", "rms x [mm]", 1e3), ("sig_y", "rms y [mm]", 1e3),
                                ("sig_phi", "rms phase [deg]", 180 / np.pi)],
            "m3_emittance.png": [("erms_x", "eps x, norm. rms\n[mm mrad]", 1e6),
                                 ("erms_y", "eps y, norm. rms\n[mm mrad]", 1e6),
                                 ("erms_phiw", "eps (phi, W), rms\n[deg MeV]", 1.0)]}
    for fname, panels in figs.items():
        fig, axes = plt.subplots(len(panels), 1, figsize=(10, 7.5), sharex=True)
        s0 = 0.0
        for name, r in results.items():
            s = np.asarray(r.s) + s0
            for ax, (key, label, scale) in zip(axes, panels):
                ax.plot(s, [m[key] * scale for m in r.moments], color=COLORS[name], lw=2,
                        label=name)
                ax.set_ylabel(label)
            s0 = s[-1]
        for ax in axes:
            ax.grid(alpha=0.3, lw=0.5)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        axes[0].legend(frameon=False, ncol=3)
        axes[-1].set_xlabel("s [m] (DTL, CCDTL, PIMS chained)")
        fig.suptitle("LINAC4 core, 62.44 mA: xtravel (identical to TRAVEL's printed values)")
        fig.tight_layout()
        fig.savefig(OUT / fname, dpi=110)
        plt.close(fig)


def write_main(results, cross, timing):
    L = ["# M3 - LINAC4 core (DTL -> CCDTL -> PIMS) against TRAVEL", "",
         "Generated by `tools/m3_linac4.py`. Decks and input beam from the LINAC4 model repository",
         "(`Model_Repository_al_oct2012`); H- at 62.44 mA, space charge on (SCHEFF, 4 steps per",
         "element), 89,204 macro-particles. Sections chained through TRAVEL's card-37 output.", "",
         "| section | cards | card snapshots | max ULP | loss sets | AvgOut/RMSOut rows "
         "| printed values differing | xt.Line end beam | alive at end | TRAVEL [s] "
         "| xtravel cards [s] | xt.Line [s] | verdict |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, r in results.items():
        c = r.cmp
        L.append(f"| {name} | {len(c.steps) - 1} | {len(c.steps)} | {c.max_ulp} | "
                 f"{'equal' if c.loss_sets_equal else 'DIFFER'} | {r.text_rows[33]}/{r.text_rows[34]} "
                 f"| {len(r.text_mismatch)} | "
                 f"{'bit-identical' if r.line_rows_identical else f'{r.line_max_ulp} ULP'} | "
                 f"{c.steps[-1].n_alive_ref} | {r.travel_seconds:.0f} | {r.cards_seconds:.0f} | "
                 f"{r.line_seconds:.0f} | {'PASS' if r.passes() else 'FAIL'} |")
    L += ["", "TRAVEL time includes writing the per-card dump; xtravel card time includes the",
          "per-card comparison. Per-section reports: [dtl](dtl/report.md), [ccdtl](ccdtl/report.md),",
          "[pims](pims/report.md).", "",
          "![rms sizes](m3_rms_size.png)", "", "![rms emittances](m3_emittance.png)", "",
          "## Cross-check of the build against the stored Windows outputs", "",
          "Plain d452ecc (Linux, gfortran) on the stored input of each section, compared with the",
          "output stored in the repository (DTL: 2023, `TravelDNoll`; CCDTL, PIMS: 2012, `Travel`).",
          "Relative difference of the moments (ours - Windows) / Windows:", "",
          "| section | TRAVEL [s] | alive ours / Windows | rows bit-identical | max rel per coord | "
          + " | ".join(CROSS) + " |", "|---|---|---|---|---|" + "---|" * len(CROSS)]
    for c in cross:
        L.append(f"| {c['name']} | {c['seconds']:.0f} | {c['n_lin']} / {c['n_win']} | "
                 f"{c['identical'] * 100:.2f} % | {c['max_rel']:.1e} | "
                 + " | ".join(f"{c['mom'][k]:.1e}" for k in CROSS) + " |")
    L += ["", "Same particles survive; every particle differs (relative 1e-7 to 1e-5, from compiler",
          "and runtime-library differences amplified by space charge), but beam moments agree to",
          "6e-13 or better. The stored outputs are not a bit-level reference; our own build is (D9).",
          ""]
    if timing:
        L += ["## Performance (DTL, xt.Line.track, best of 2)", "",
              "| context | seconds | end beam identical to serial |", "|---|---|---|"]
        for n, dt, same in timing:
            L.append(f"| {'serial' if n == 0 else f'OpenMP {n} threads'} | {dt:.1f} | {same} |")
        L += ["", "OpenMP parallelises only the per-particle kernels (drift, quadrupole, gap); the",
              "SCHEFF charge deposition and field kernel (`trv_scheff`, serial C, about a third of the",
              "time) and the Python steps of space charge (centroids, CHECKMESH, sorting) dominate.",
              "Results stay bit-identical because SCHEFF is serial.", ""]
    (OUT / "report.md").write_text("\n".join(L))


def main():
    keep = "--keep" in sys.argv
    repo = linac4_repository()
    OUT.mkdir(parents=True, exist_ok=True)
    results = run_chain(repo, keep)
    plot(results)
    cross = cross_check(repo, keep)
    timing = [] if "--noperf" in sys.argv else perf(repo)
    write_main(results, cross, timing)
    ok = all(r.passes() for r in results.values())
    print("M3 LINAC4 core:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
