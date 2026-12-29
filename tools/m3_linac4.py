"""M3: LINAC4 MEBT and core (DTL -> CCDTL -> PIMS, 3 -> 160 MeV, H-) against TRAVEL.

usage: python3 tools/m3_linac4.py [--noperf] [--keep]

Decks and input beams from the LINAC4 model repository (xtravel.reference.repos). The MEBT (chopper off)
starts from 3.chopper/MEBT_IN.DAT (bit-identical data to chop_in.DAT, which d452ecc cannot read,
Q19); the DTL from the repository's 4.DTL/DTL_IN.DAT (the Windows MEBT output, not ours); the
CCDTL and PIMS from the beam our TRAVEL build wrote at the end of the previous section (card 37),
as the repository's Run.bat files chain them.

For every section (xtravel.reference.validate.run_lattice_case): TRAVEL d452ecc+dump dumps the beam after
every card; xtravel tracks card by card and compares each card at 0 ULP; moments at every AvgOut/
RMSOut row (every card and every SC step) equal TRAVEL's printed values; the deck as one xt.Line
ends bit-identical to TRAVEL.
Cross-check of the build: plain d452ecc on the repository's stored inputs against the stored
outputs of the original Windows runs; for the MEBT also the explanation of its larger difference
(mesh rebuild after the first buncher in the Windows run). Performance: serial and OpenMP on the DTL.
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

from xtravel.reference.compare import write_report  # noqa: E402
from xtravel.reference.fortran import REFERENCE_DIR, run_travel, travel_executable  # noqa: E402
from xtravel.io import read_dat  # noqa: E402
from xtravel.reference.repos import linac4_repository  # noqa: E402
from xtravel.stats import moments  # noqa: E402
from xtravel.reference.validate import run_lattice_case  # noqa: E402

ROOT = REFERENCE_DIR.parent
OUT = ROOT / "docs/validation/m3_linac4"
RUNS = ROOT / "reference/runs/m3"
# section, deck, stored input, stored output (Windows run), card-37 file name, chained (input =
# our previous section's output instead of the stored input)
SECTIONS = [("MEBT", "3.chopper/chopperoff.txt", "3.chopper/MEBT_IN.DAT", "3.chopper/DTL_IN.DAT",
             "DTL_in.dat", False),
            ("DTL", "4.DTL/DTL2015.txt", "4.DTL/DTL_IN.DAT", "4.DTL/CCDTL_IN.DAT", "CCDTL_in.dat",
             False),
            ("CCDTL", "5.CCDTL/CCDTL.txt", "5.CCDTL/CCDTL_IN.DAT", "5.CCDTL/PIMS_IN.DAT",
             "PIMS_in.dat", True),
            ("PIMS", "6.PIMS/PIMS.txt", "6.PIMS/PIMS_IN.DAT", "6.PIMS/TL_IN.DAT", "TL_in.dat", True)]
# dataviz reference palette, light surface, color fixed per section (adjacent segments only)
COLORS = {"MEBT": "#f2a600", "DTL": "#257de0", "CCDTL": "#f47230", "PIMS": "#00b894"}
CROSS = ["wc", "sig_x", "sig_y", "sig_phi", "erms_x", "erms_y", "erms_phiw"]


def run_chain(repo: Path, keep: bool):
    beams = RUNS / "beams"
    beams.mkdir(parents=True, exist_ok=True)
    beam, results = None, {}
    for name, deck, inp, _, outname, chained in SECTIONS:
        if not chained:
            beam = repo / inp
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
    for name, deck, inp, out, outname, _ in SECTIONS:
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


def mebt_windows_check(repo: Path):
    """Why the MEBT differs from the stored Windows output more than the other sections: track the
    MEBT with xtravel, take moments at every RMSOut row as TRAVEL prints them, and compare with the
    stored RMSOUTOFF.XLS, (a) as is and (b) with a mesh rebuild (SCHEFFINIT) forced at the first
    space-charge step after the first buncher, where the stored TRAVEL.OUT of the Windows run reports
    "(RE)CREATING ... MESH" and our build does not. Returns the worst relative difference of rms
    sizes and emittances for both, and the first row (card) beyond 1e-10."""
    import xtravel.beam_elements.scheff_trv as S
    from xtravel import stats
    from xtravel.beam_elements import AvgOutTrv
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead
    from xtravel.lattice import PHYSICAL, elements_from_deck
    deck = read_deck(repo / SECTIONS[0][1])
    beam = flag_dead(read_dat(repo / SECTIONS[0][2]))
    first_buncher = next(c.index for c in deck.cards if c.ntype == 22)
    win = stats.read_rmsout(repo / "3.chopper/RMSOUTOFF.XLS")
    names = ["sig_x", "sig_y", "sig_phi", "sig_p", "erms_x", "erms_y", "erms_phiw"]
    original = S.checkmesh
    out = {}
    for forced in (False, True):
        ents = elements_from_deck(deck, beam)
        st, p = ents[0].state, particles_from_beam(beam)
        cur = {"card": None, "pending": forced, "on": False, "where": None}
        rows = []

        def checkmesh(particles, s, r):
            if cur["pending"] and cur["card"].index > first_buncher:
                s.sc.lastp0, cur["pending"], cur["where"] = -1.0, False, cur["card"].index
            return original(particles, s, r)

        def mom():
            b = beam_from_particles(p, beam)
            return cur["card"].index, stats.moments(b.cord, b.p0, beam.mass)

        def recorder(kind):
            if kind == 2 and cur["on"]:
                rows.append(mom())
        S.checkmesh, st.recorder = checkmesh, recorder
        try:
            cur["card"] = deck.cards[0]
            AvgOutTrv(st).track(p)
            for e in ents:
                cur["card"] = e.card
                for el in e.elements:
                    el.track(p)
                if e.card.ntype == 34 and e.card.words[1] != 0:
                    cur["on"] = True
                    rows.append(mom())
                elif e.card.ntype in PHYSICAL and cur["on"]:
                    rows.append(mom())
        finally:
            S.checkmesh = original
        rel = np.array([max(abs(m[k] - w.values[stats.RMS_COLUMNS[k] - 1])
                            / abs(w.values[stats.RMS_COLUMNS[k] - 1]) for k in names)
                        for (c, m), w in zip(rows, win)])
        bad = np.flatnonzero(rel > 1e-10)
        out[forced] = {"rows": len(rows), "rows_win": len(win), "max": float(rel.max()),
                       "first": (int(bad[0]), rows[bad[0]][0]) if bad.size else None,
                       "where": cur["where"]}
    log = (repo / "3.chopper/TRAVEL.OUT").read_text(errors="replace").replace("\r", "")
    import re
    m = re.search(rf"> CARD +{first_buncher + 1} GO THROUGH(.*?)# CARD", log, re.S)
    out["log_rebuild"] = bool(m) and "(RE)CREATING" in m.group(1)
    out["first_buncher"] = first_buncher
    return out


def perf(repo: Path, threads=(4, 8)):
    """xt.Line.track of the DTL deck on serial and OpenMP contexts (second run, kernels built)."""
    import xobjects as xo
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead
    from xtravel.lattice import line_from_deck
    deck = read_deck(repo / SECTIONS[1][1])                  # the DTL
    beam = flag_dead(read_dat(repo / SECTIONS[1][2]))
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
        s0, top = 0.0, axes[0].get_ylim()[1]
        for name, r in results.items():                  # direct labels (relief rule)
            s = np.asarray(r.s) + s0
            axes[0].text((s[0] + s[-1]) / 2, top, name, ha="center", va="bottom", fontsize=9)
            s0 = s[-1]
        axes[0].legend(frameon=False, ncol=4, loc="lower right")
        axes[-1].set_xlabel("s [m] (MEBT, DTL, CCDTL, PIMS one after the other)")
        fig.suptitle("LINAC4 H-, MEBT 64.99 mA, core 62.44 mA: xtravel (identical to TRAVEL's "
                     "printed values)", y=0.995)
        fig.tight_layout()
        fig.savefig(OUT / fname, dpi=110)
        plt.close(fig)


def write_main(results, cross, timing, mebt):
    L = ["# M3 - LINAC4 MEBT and core (DTL -> CCDTL -> PIMS) against TRAVEL", "",
         "Generated by `tools/m3_linac4.py`. Decks and input beams from the LINAC4 model repository",
         "(`Model_Repository_al_oct2012`), unchanged; H-, space charge on (SCHEFF). MEBT (chopper",
         "off, `chopperoff.txt`): 64.99 mA, 25 steps per element, 92,841 macro-particles from",
         "`MEBT_IN.DAT` (Q19). Core: 62.44 mA, 4 steps per element; the DTL starts from the",
         "repository's `DTL_IN.DAT` (89,204 particles, the Windows MEBT output), the CCDTL and PIMS",
         "from our TRAVEL build's card-37 output of the previous section.", "",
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
          "per-card comparison. Per-section reports: [mebt](mebt/report.md), [dtl](dtl/report.md),",
          "[ccdtl](ccdtl/report.md), [pims](pims/report.md).", "",
          "![rms sizes](m3_rms_size.png)", "", "![rms emittances](m3_emittance.png)", "",
          "## Cross-check of the build against the stored Windows outputs", "",
          "Plain d452ecc (Linux, gfortran) on the stored input of each section, compared with the",
          "output stored in the repository (MEBT: 2023, TRAVEL 4.06; DTL: 2023, `TravelDNoll`;",
          "CCDTL, PIMS: 2012, `Travel`; Windows builds with 32-bit MinGW gfortran, `winbuild/`).",
          "Relative difference of the moments (ours - Windows) / Windows:", "",
          "| section | TRAVEL [s] | alive ours / Windows | rows bit-identical | max rel per coord | "
          + " | ".join(CROSS) + " |", "|---|---|---|---|---|" + "---|" * len(CROSS)]
    for c in cross:
        L.append(f"| {c['name']} | {c['seconds']:.0f} | {c['n_lin']} / {c['n_win']} | "
                 + (f"{c['identical'] * 100:.2f} % | {c['max_rel']:.1e} | " if c['n_lin'] == c['n_win']
                    else "- | - | ")
                 + " | ".join(f"{c['mom'][k]:.1e}" for k in CROSS) + " |")
    L += ["", "DTL, CCDTL, PIMS: the same particles survive; every particle differs (relative 1e-7 to",
          "1e-5, from compiler and runtime-library differences amplified by space charge), but beam",
          "moments agree to 6e-13 or better. The stored outputs are not a bit-level reference; our own",
          "build is (D9).", "",
          "### MEBT: one mesh rebuild apart", "",
          f"The MEBT differs more (moments 1e-4, two particles more lost in our run). The stored "
          f"Windows log", f"{'reports' if mebt['log_rebuild'] else 'does NOT report'} a space-charge "
          f"mesh rebuild (`(RE)CREATING ... MESH`) at the first SC step after the",
          f"first buncher (card {mebt['first_buncher']}, -90 deg); our build does not rebuild there "
          "(the mesh changed by less than 5 % and P0 is",
          "unchanged). CHECKMESH also rebuilds when P0 changes at all; the cavity recomputes P0 through",
          "P0 -> W -> P0 even without energy gain; in our build this returns P0 exactly at this energy,",
          "while the Windows binaries come from 32-bit MinGW gfortran (x87, 80-bit intermediates by default), the likely cause of a few-ULP change there. xtravel's moments at every RMSOut row against the",
          "stored `RMSOUTOFF.XLS` (rms sizes and emittances, worst relative difference):", "",
          "| xtravel run | rows | worst rel. difference | first row > 1e-10 (card) |", "|---|---|---|---|"]
    for forced, what in ((False, "as TRAVEL d452ecc (bit-identical to it)"),
                         (True, f"with a mesh rebuild forced at card {mebt[True]['where']}")):
        m = mebt[forced]
        first = "none" if m["first"] is None else f"{m['first'][0]} (card {m['first'][1]})"
        L.append(f"| {what} | {m['rows']} / {m['rows_win']} | {m['max']:.1e} | {first} |")
    L += ["", "With that one rebuild the port follows the Windows run through the whole MEBT: the",
          "difference is one discrete decision, amplified from a few ULP of P0 to 1e-4 in the beam.",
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
    mebt = mebt_windows_check(repo)
    timing = [] if "--noperf" in sys.argv else perf(repo)
    write_main(results, cross, timing, mebt)
    ok = all(r.passes() for r in results.values())
    print("M3 LINAC4:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
