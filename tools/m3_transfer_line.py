"""M3: LINAC4 transfer line (L4T, 160 MeV H-, bends and debuncher) against TRAVEL.

usage: python3 tools/m3_transfer_line.py [--keep]

Every transfer-line deck of the LINAC4 model repository (xtravel.reference.repos, 7.TransferLine), unchanged,
on the input beam its Run.bat uses. For each deck (xtravel.reference.validate.run_lattice_case): TRAVEL
d452ecc+dump dumps the beam after every card; xtravel tracks card by card and compares each card at
0 ULP; moments at every AvgOut/RMSOut row (every physical card, every SC step and the two rows
inside every bend) equal TRAVEL's printed values; the deck as one xt.Line ends bit-identical.
Cross-check of the build: where the repository keeps the AvgOut/RMSOut files of the original
Windows run, our TRAVEL's printed rows against them.
Writes docs/validation/m3_transfer_line/. TRAVEL scratch (up to 3.3 GB per deck) goes to
reference/runs/m3_tl and is removed unless --keep.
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

from xtravel import stats  # noqa: E402
from xtravel.reference.compare import write_report  # noqa: E402
from xtravel.deck import read_deck  # noqa: E402
from xtravel.reference.fortran import REFERENCE_DIR  # noqa: E402
from xtravel.reference.repos import linac4_repository  # noqa: E402
from xtravel.reference.validate import output_file, run_lattice_case  # noqa: E402

ROOT = REFERENCE_DIR.parent
OUT = ROOT / "docs/validation/m3_transfer_line"
RUNS = ROOT / "reference/runs/m3_tl"
TL = "7.TransferLine"
H = "3_BENDINGS_HORIZONTAL"
# id, deck, input beam, stored Windows (AvgOut, RMSOut) or None, description
DECKS = [
    ("nominal", "nominal2019/L4T.txt", "nominal2019/LAYOUTDB_TLSTART.dat",
     (f"{H}/AVE.XLS", f"{H}/RMS-nomi.XLS"),
     "nominal 2019, 62.5 mA (same deck as 3_BENDINGS_HORIZONTAL/L4T.txt)"),
    ("nominal_25mA", "nominal2019/L4T1.txt", "nominal2019/LAYOUTDB_TLSTART.dat", None,
     "2019, 25 mA, the whole line to the PSB"),
    ("l4z", "todump/L4T-L4Z.txt", "todump/TL_IN.DAT", ("todump/AVGOUT.XLS", "todump/RMSOUT.XLS"),
     "L4T-L4Z dump line, 62.44 mA (2012)"),
    ("zero", f"{H}/L4T-zero.txt", f"{H}/LAYOUTDB_TLSTART.dat",
     (f"{H}/AVE-ZERO.XLS", f"{H}/RMS-ZERO.XLS"), "zero current (2012)"),
    ("disp", f"{H}/L4T-disp.txt", f"{H}/LAYOUTDB_TLSTART.dat",
     (f"{H}/AVE-DISP.XLS", f"{H}/RMS-DISP.XLS"), "dispersion study (2012)"),
    ("disp_ellypse", f"{H}/L4T-disp-ellypse.txt", f"{H}/LAYOUTDB_TLSTART.dat",
     (f"{H}/AVE-DISP-ELLY.XLS", f"{H}/RMS-DISP-ELLY.XLS"), "dispersion study, variant (2012)"),
    ("v2011", f"{H}/L4T-version2011.txt", f"{H}/LAYOUTDB_TLSTART.dat", None,
     "2011 version, whole line"),
    ("cc_v1", f"{H}/ThreeHorBendsRec_CCv1.txt", f"{H}/LAYOUTDB_TLSTART.dat", None,
     "three horizontal bends, first version with apertures (2011)"),
    ("apertures_2011", f"{H}/L4T-aperturesnotfinal.txt", f"{H}/LAYOUTDB_TLSTART.dat", None,
     "apertures of 10 Oct 2011"),
]
# dataviz reference palette, slots 1 and 2
COLORS = {"nominal": "#257de0", "nominal_25mA": "#f47230"}
CROSS = ["sig_x", "sig_y", "sig_phi", "sig_w", "erms_x", "erms_y", "erms_phiw"]


def run_all(tl: Path, keep: bool):
    results = {}
    for ident, deck, beam, stored, _ in DECKS:
        wd = RUNS / ident
        if wd.exists():
            shutil.rmtree(wd)
        t = time.perf_counter()
        r = run_lattice_case(tl / deck, tl / beam, wd)
        print(f"{ident}: {'PASS' if r.passes() else 'FAIL'} ({time.perf_counter() - t:.0f} s)",
              flush=True)
        write_report(r.cmp, OUT / ident, f"M3 transfer line: {ident}",
                     f"Deck `{deck}`, input beam `{beam}`, every card at 0 ULP.")
        cross = cross_check(tl, deck, wd, stored) if stored else None
        results[ident] = (r, cross)
        if not keep:
            shutil.rmtree(wd)
    return results


def without_bend_rows(rows):
    """Drop the two RMSOUTPUT rows printed inside every card 4 (after the entrance fringe, after
    the body; Q23): in a run of rows of one card 4 they are the first and the second to last."""
    out, i = [], 0
    while i < len(rows):
        j = i
        while j < len(rows) and rows[j].ntype == 4 and rows[j].ncard == rows[i].ncard:
            j += 1
        if j - i >= 3:
            run = rows[i:j]
            out += run[1:-2] + run[-1:]
            i = j
        else:
            out.append(rows[i])
            i += 1
    return out


def cross_check(tl: Path, deck: str, wd: Path, stored):
    """Our TRAVEL's printed AvgOut/RMSOut rows against the stored Windows ones. The Windows runs
    (2012) predate the two RMSOut rows inside card 4, which are dropped from ours first."""
    parsed = read_deck(tl / deck)
    ours = {33: stats.read_avgout(wd / output_file(parsed, 33, "AvgOut.xls")),
            34: without_bend_rows(stats.read_rmsout(wd / output_file(parsed, 34, "RMSOut.xls")))}
    win = {33: stats.read_avgout(tl / stored[0]), 34: stats.read_rmsout(tl / stored[1])}
    out = {"rows": {f: (len(ours[f]), len(win[f])) for f in (33, 34)}}
    # card numbers may be shifted by a card added to the deck after the Windows run
    shift = {o.ncard - w.ncard for f in (33, 34) for o, w in zip(ours[f][1:], win[f][1:])}
    same = all(len(ours[f]) == len(win[f]) for f in (33, 34)) and len(shift) == 1
    out["same_rows"] = same
    out["shift"] = shift.pop() if len(shift) == 1 else None
    if not same:
        return out
    rel = {}
    for k in CROSS:
        col = stats.RMS_COLUMNS[k] - 1
        a = np.array([r.values[col] for r in ours[34]])
        b = np.array([r.values[col] for r in win[34]])
        with np.errstate(divide="ignore", invalid="ignore"):
            d = np.abs(a - b) / np.abs(b)
        rel[k] = float(np.nanmax(np.where(b != 0, d, np.abs(a - b))))
    out["rel"] = rel
    out["alive"] = (ours[33][-1].values[3], win[33][-1].values[3])     # alive % at the end
    return out


def plot(results):
    panels = [("sig_x", "rms x [mm]", 1e3), ("sig_y", "rms y [mm]", 1e3),
              ("sig_phi", "rms phase [deg]", 180 / np.pi),
              ("erms_x", "eps x, norm. rms\n[mm mrad]", 1e6)]
    fig, axes = plt.subplots(len(panels), 1, figsize=(10, 9), sharex=True)
    for ident, color in COLORS.items():
        r = results[ident][0]
        label = {"nominal": "L4T.txt, 62.5 mA", "nominal_25mA": "L4T1.txt, 25 mA"}[ident]
        for ax, (key, ylabel, scale) in zip(axes, panels):
            ax.plot(r.s, [m[key] * scale for m in r.moments], color=color, lw=2, label=label)
            ax.set_ylabel(ylabel)
    for ax in axes:
        ax.grid(alpha=0.3, lw=0.5)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].legend(frameon=False, ncol=2, loc="upper left")
    axes[-1].set_xlabel("s [m] from the start of the transfer line")
    fig.suptitle("LINAC4 transfer line, H- 160 MeV: xtravel (identical to TRAVEL's printed values)",
                 y=0.995)
    fig.tight_layout()
    fig.savefig(OUT / "m3_tl_rms.png", dpi=110)
    plt.close(fig)


def write_main(results):
    L = ["# M3 - LINAC4 transfer line against TRAVEL", "",
         "Generated by `tools/m3_transfer_line.py`. Every transfer-line deck of the LINAC4 model",
         "repository (`Model_Repository_al_oct2012/7.TransferLine`), unchanged, on the input beam",
         "its `Run.bat` uses (89,574 particles at 160 MeV, `LAYOUTDB_TLSTART.dat`; the dump line",
         "`TL_IN.DAT`, 89,202). Cards: drifts, quadrupoles, bends (card 4 with second-order fringes,",
         "card 17), vertical bends between rotations (card 20), shifts as markers (card 7), apertures,",
         "the debuncher (cards 21, 22), space charge (SCHEFF), output cards (32-38, 70).", "",
         "| deck | description | cards | max ULP | loss sets | AvgOut/RMSOut rows "
         "| printed values differing | xt.Line end beam | alive at end | TRAVEL [s] "
         "| xtravel cards [s] | xt.Line [s] | verdict |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    desc = {d[0]: (d[1], d[4]) for d in DECKS}
    for ident, (r, _) in results.items():
        c = r.cmp
        L.append(f"| [{ident}]({ident}/report.md) | `{desc[ident][0]}`: {desc[ident][1]} | "
                 f"{len(c.steps) - 1} | {c.max_ulp} | "
                 f"{'equal' if c.loss_sets_equal else 'DIFFER'} | {r.text_rows[33]}/{r.text_rows[34]} "
                 f"| {len(r.text_mismatch)} | "
                 f"{'bit-identical' if r.line_rows_identical else f'{r.line_max_ulp} ULP'} | "
                 f"{c.steps[-1].n_alive_ref} | {r.travel_seconds:.0f} | {r.cards_seconds:.0f} | "
                 f"{r.line_seconds:.0f} | {'PASS' if r.passes() else 'FAIL'} |")
    L += ["", "TRAVEL time includes writing the per-card dump; xtravel card time includes the",
          "per-card comparison. Inside every bend TRAVEL prints two extra RMSOut rows (after the",
          "entrance fringe and after the body) whose rms sizes subtract the centroids of the last",
          "AVGOUTPUT and sum over the alive list of the last ADJOURNINDX (Q23); the harness",
          "reproduces both.", "", "![rms sizes](m3_tl_rms.png)", "",
          "The narrow spikes are the rows between `20 -90` and `20 90` around the vertical bends: the beam",
          "is rotated by 90 deg there, so x and y exchange.", "",
          "## Cross-check of the build against the stored Windows outputs", "",
          "Our TRAVEL (d452ecc, Linux) against the AvgOut/RMSOut files the repository keeps from the",
          "original Windows runs (2012). Those runs do not have the two RMSOut rows inside each bend",
          "(Q23: added to TRAVEL later); they are dropped from ours before comparing. Worst relative",
          "difference over all RMSOut rows:", "",
          "| deck | rows ours / Windows (AvgOut, RMSOut) | alive % ours / Windows | "
          + " | ".join(CROSS) + " |", "|---|---|---|" + "---|" * len(CROSS)]
    for ident, (_, x) in results.items():
        if x is None:
            continue
        rows = f"{x['rows'][33][0]}/{x['rows'][33][1]}, {x['rows'][34][0]}/{x['rows'][34][1]}"
        if not x["same_rows"]:
            L.append(f"| {ident} | {rows} (rows differ) | - |" + " - |" * len(CROSS))
            continue
        if x["shift"]:
            rows += f" (card numbers +{x['shift']}: deck edited after the run)"
        L.append(f"| {ident} | {rows} | {x['alive'][0]:.4f} / {x['alive'][1]:.4f} | "
                 + " | ".join(f"{x['rel'][k]:.1e}" for k in CROSS) + " |")
    L.append("")
    (OUT / "report.md").write_text("\n".join(L))


def main():
    keep = "--keep" in sys.argv
    tl = linac4_repository() / TL
    OUT.mkdir(parents=True, exist_ok=True)
    results = run_all(tl, keep)
    plot(results)
    write_main(results)
    ok = all(r.passes() for r, _ in results.values())
    print("M3 transfer line:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
