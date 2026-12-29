"""M6 / EOS lattice 6: Linac2 (protons, 750 keV -> 50 MeV, 202.56 MHz) against TRAVEL.

usage: python3 tools/m3_linac2.py [--keep]

Decks and beam from the user's copy of EOS HadronLinacs `Linac2/PATH/linac2/travel/Linac2/`
(here `~/cern/acc-models-linac2/travel/Linac2`; XTRAVEL_LINAC2 overrides): `Linac2.in` (nominal),
`Linac2t3d.in` (TRACE3D settings, the deck of its Travel.bat) and `Linac2Q1_25offRem.in`
(LA1.QDN25 off, rematched), each on `travelBeam.dat` (50 000 protons). 2880 cards: 3 tanks,
130 gaps with RF phase tracking (card 21), 133 quadrupoles, space charge.

1. Bit-exact (xtravel.reference.validate.run_lattice_case): TRAVEL d452ecc+dump against xtravel card by card
   at 0 ULP, the moments at every AvgOut/RMSOut row, and the deck as one xt.Line.
2. Version cross-check: plain d452ecc against the stored outputs of the 2008 Windows TRAVEL 4.06
   runs (AvgOut/RMSOut printed with 15 digits; BEAMT.DAT of the Travel.bat deck).
Writes docs/validation/m6_linac2/. TRAVEL scratch (~10 GB per deck) in reference/runs/m6_linac2,
removed unless --keep.
"""
from __future__ import annotations

import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from xtravel.reference.compare import write_report
from xtravel.reference.fortran import REFERENCE_DIR, run_travel, travel_executable
from xtravel.io import read_dat
from xtravel.stats import moments, read_avgout, read_rmsout
from xtravel.reference.validate import run_lattice_case

ROOT = REFERENCE_DIR.parent
OUT = ROOT / "docs/validation/m6_linac2"
RUNS = ROOT / "reference/runs/m6_linac2"
SRC = Path(os.environ.get("XTRAVEL_LINAC2",
                          Path.home() / "cern/acc-models-linac2/travel/Linac2"))
BEAM = "travelBeam.dat"
# deck, its AvgOut/RMSOut file names, stored 2008 Windows outputs (avg, rms, end beam or None)
DECKS = [("Linac2.in", "Avgnominal.xls", "RMSnominal.xls", "AVGNOMINAL.XLS", "RMSNOMINAL.XLS", None),
         ("Linac2t3d.in", "AvgOut.xls", "RMSOut.xls", "AVGOUT.XLS", "RMSOUT.XLS", "BEAMT.DAT"),
         ("Linac2Q1_25offRem.in", "Avg25off.xls", "RMS25off.xls", "AVG25OFF.XLS", "RMS25OFF.XLS",
          None)]
# columns compared with the Windows tables (index in the row values, name)
AVG_COLS = [(3, "alive %"), (4, "x"), (6, "y"), (8, "phase"), (10, "W")]
RMS_COLS = [(5, "x rms"), (7, "y rms"), (9, "phase rms"), (14, "W std")]


def bit_exact(keep: bool):
    rows = []
    for deck, *_ in DECKS:
        wd = RUNS / deck.replace(".in", "")
        if wd.exists():
            shutil.rmtree(wd)
        t = time.perf_counter()
        r = run_lattice_case(SRC / deck, SRC / BEAM, wd)
        print(f"{deck}: {'PASS' if r.passes() else 'FAIL'} ({time.perf_counter() - t:.0f} s)",
              flush=True)
        write_report(r.cmp, OUT / deck.replace(".in", "").lower(), f"Linac2 {deck}",
                     f"Deck `{deck}`, input beam `{BEAM}` (EOS lattice 6), every card at 0 ULP.")
        rows.append((deck, r))
        if not keep:
            shutil.rmtree(wd)
    return rows


def _table_diff(ours, theirs, cols):
    """Max relative difference per column over the rows both tables have (same card numbers)."""
    a = {(r.ncard, r.ntype, i): r.values for i, r in enumerate(ours)}
    b = {(r.ncard, r.ntype, i): r.values for i, r in enumerate(theirs)}
    keys = [k for k in a if k in b]
    out = {}
    for c, name in cols:
        x = np.array([a[k][c] for k in keys])
        y = np.array([b[k][c] for k in keys])
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.abs(x - y) / np.maximum(np.abs(y), 1e-300)
        out[name] = (float(np.nanmax(rel)), float(rel[-1]))
    return len(ours), len(theirs), len(keys), out


def windows_check(keep: bool):
    rows = []
    for deck, avg, rms, wavg, wrms, wbeam in DECKS:
        wd = RUNS / f"win_{deck.replace('.in', '')}"
        if wd.exists():
            shutil.rmtree(wd)
        run = run_travel(travel_executable("d452ecc"), SRC / BEAM, SRC / deck, wd)
        if run.returncode != 0:
            raise RuntimeError(f"TRAVEL failed on {deck}")
        r = {"deck": deck, "seconds": run.seconds,
             "avg": _table_diff(read_avgout(wd / avg), read_avgout(SRC / wavg), AVG_COLS),
             "rms": _table_diff(read_rmsout(wd / rms), read_rmsout(SRC / wrms), RMS_COLS)}
        end = read_dat(wd / "BEAMT.DAT")
        r["alive"] = int((end.cord[:, 6] == 0).sum())
        if wbeam:
            win = read_dat(SRC / wbeam)
            r["alive_win"] = int((win.cord[:, 6] == 0).sum())
            ml, mw = moments(end.cord, end.p0, end.mass), moments(win.cord, win.p0, win.mass)
            r["beam"] = {k: (ml[k] - mw[k]) / mw[k] for k in
                         ("wc", "sig_x", "sig_y", "sig_phi", "erms_x", "erms_y", "erms_phiw")}
            same = len(end.cord) == len(win.cord)
            r["identical_rows"] = float((end.cord[:, :6] == win.cord[:, :6]).all(axis=1).mean()) \
                if same else 0.0
        rows.append(r)
        if not keep:
            shutil.rmtree(wd)
    return rows


def write_main(exact, win):
    L = ["# Linac2 (EOS lattice 6) against TRAVEL", "",
         "Generated by `tools/m3_linac2.py`. Decks and beam: EOS HadronLinacs",
         "`Linac2/PATH/linac2/travel/Linac2/` (protons 750 keV -> 50 MeV, 202.56 MHz, 50 000 particles,",
         "2880 cards: 130 gaps with RF phase tracking, 133 quadrupoles, space charge).", "",
         "## 1. xtravel against TRAVEL d452ecc, bit for bit", "",
         "| deck | result | per card max ULP | AvgOut/RMSOut rows checked | rows max rel | one xt.Line "
         "max ULP | TRAVEL [s] | xtravel card by card [s] | xt.Line [s] |",
         "|---|---|---|---|---|---|---|---|---|"]
    for deck, r in exact:
        L.append(f"| `{deck}` | {'**PASS**' if r.passes() else '**FAIL**'} | {r.cmp.max_ulp} | "
                 f"{r.text_rows.get(33, 0)} / {r.text_rows.get(34, 0)} | {r.text_max_rel:.1e} | "
                 f"{r.line_max_ulp} | {r.travel_seconds:.0f} | {r.cards_seconds:.0f} | "
                 f"{r.line_seconds:.0f} |")
    L += ["", "Per-card reports: the subfolders.", "",
          "## 2. TRAVEL d452ecc (Linux) against the 2008 Windows TRAVEL 4.06 outputs", "",
          "Rows are matched by position, card number and type. Relative difference: max over all rows"
          " (at the last row).", "",
          "| deck | rows ours / 2008 / matched | " + " | ".join(n for _, n in AVG_COLS + RMS_COLS)
          + " | alive at end |", "|---|---|" + "---|" * (len(AVG_COLS) + len(RMS_COLS)) + "---|"]
    for r in win:
        na, nb, nk, da = r["avg"]
        _, _, _, dr = r["rms"]
        cells = [f"{a:.1e} ({b:.1e})" for a, b in list(da.values()) + list(dr.values())]
        alive = f"{r['alive']}" + (f" / {r['alive_win']} (2008)" if "alive_win" in r else "")
        L.append(f"| `{r['deck']}` | {na} / {nb} / {nk} | " + " | ".join(cells) + f" | {alive} |")
    for r in win:
        if "beam" in r:
            L += ["", f"End beam of `{r['deck']}` against the stored 2008 `BEAMT.DAT`: "
                  f"{100 * r['identical_rows']:.1f} % of the rows identical; moments (relative): "
                  + ", ".join(f"{k} {v:+.1e}" for k, v in r["beam"].items()) + "."]
    L += ["", "**Where the runs part (`Linac2.in`).** The first AvgOut/RMSOut rows agree to ~1e-14; the",
          "first space-charge step inside the first drift (card 7) already changes the energy spread",
          "by 1.9e-7 relative, far above rounding: the space-charge kick of the 2008 TRAVEL 4.06 differs",
          "from d452ecc (as in the LINAC4 MEBT Windows check). From card 37 particles are lost",
          "differently (0.012 %), and the 2008 rms phase has spikes our run does not have (card 906:",
          "0.57 rad against 0.15 rad), likely a few particles far out in phase. To ask the TRAVEL",
          "developers which space-charge change happened between 4.06 and 4.08."]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "report.md").write_text("\n".join(L) + "\n")


def main():
    keep = "--keep" in sys.argv
    if not (SRC / BEAM).exists():
        raise SystemExit(f"Linac2 files not found in {SRC} (set XTRAVEL_LINAC2)")
    win = windows_check(keep)
    exact = bit_exact(keep)
    write_main(exact, win)
    print("Linac2: report written")
    return 0 if all(r.passes() for _, r in exact) else 1


if __name__ == "__main__":
    sys.exit(main())
