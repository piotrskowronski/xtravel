"""M4.2: DriftTrv -> xt.Drift (expanded and exact), one effect at a time, on LINAC4.

usage: python3 tools/m4_drift.py [--rerun]

Variants (machinery and beams: tools/m4_common.py), each against `travel` (the bit-exact port):
  drift_roundtrip  frame converters ToNativeTrv/ToTravelTrv around every unchanged DriftTrv:
                   the cost of the conversion alone (D25)
  drift_expanded   every DriftTrv -> xt.Drift(model="expanded") between converters
  drift_exact      every DriftTrv -> xt.Drift(model="exact") between converters
  ulp              (from M4.1) x of every input particle +1 ULP: noise floor

Also one 0.5 m drift, without space charge, on the MEBT input (3 MeV, the largest divergences) and on
the transfer-line input (160 MeV): measured difference against the analytic one. Writes
docs/validation/m4_2_drift/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from m4_common import (CHAIN, CHAIN_INPUT, ROOT, SECTIONS, TL, compare, load, run_child,  # noqa: E402
                       run_variants, times_table, variant_tables)

OUT = ROOT / "docs/validation/m4_2_drift"
VARIANTS = {"travel": "travel", "ulp": "travel", "drift_roundtrip": "travel",
            "drift_expanded": "travel", "drift_exact": "travel"}
SWAP = {"drift_roundtrip": "roundtrip", "drift_expanded": "expanded", "drift_exact": "exact"}
L_ONE = 0.5


def child(variant: str, outdir: Path):
    from xtravel.native import swap_line
    if variant == "ulp":
        raise SystemExit("run tools/m4_constants.py first: it makes the ulp variant")
    how = SWAP.get(variant)
    run_child(variant, outdir, transform=(lambda line: swap_line(line, drift=how)) if how else None)


def one_drift():
    """A single drift of L_ONE, no space charge: DriftTrv against xt.Drift, measured and analytic."""
    import xtrack as xt
    from xtravel.beam_elements import DriftTrv, ToNativeTrv, ToTravelTrv, twopifreq_from_freq
    from xtravel.constants import CLIGHT
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.io import flag_dead, read_dat
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    rows = []
    for label, f in (("MEBT input, 3 MeV", CHAIN_INPUT), ("TL input, 160 MeV", TL[2])):
        beam = flag_dead(read_dat(repo / f))
        w = twopifreq_from_freq(beam.freq)
        a = beam.cord[:, 6] == 0
        out = {}
        for how in ("trv", "expanded", "exact"):
            els = ([DriftTrv(length=L_ONE, ns=1, twopifreq=w)] if how == "trv" else
                   [ToNativeTrv(twopifreq=w), xt.Drift(length=L_ONE, model=how),
                    ToTravelTrv(twopifreq=w)])
            line = xt.Line(elements=els)
            line.config.XTRACK_GLOBAL_XY_LIMIT = None
            line.build_tracker()
            p = particles_from_beam(beam)
            line.track(p)
            out[how] = beam_from_particles(p, beam).cord[a]
        c = beam.cord[a]
        xp, yp = c[:, 1], c[:, 3]
        p1 = beam.p0 * (1 + c[:, 5])
        beta = p1 / np.sqrt(p1 ** 2 + c[:, 8] ** 2)
        path = {"trv": np.sqrt(1 + np.tan(xp) ** 2 + np.tan(yp) ** 2),
                "expanded": 1 + (xp ** 2 + yp ** 2) / 2, "exact": 1 / np.sqrt(1 - xp ** 2 - yp ** 2)}
        t = out["trv"]
        for how in ("expanded", "exact"):
            d = out[how] - t
            dphi_an = w * L_ONE / (beta * CLIGHT) * (path[how] - path["trv"])
            dx_an = L_ONE * xp * (path["exact"] - 1) if how == "exact" else 0 * xp
            rows.append({"beam": label, "model": how, "rms_xp": float(xp.std()),
                         "max_xp": float(np.abs(np.r_[xp, yp]).max()),
                         "dx_max_rms": float(np.abs(d[:, 0]).max() / t[:, 0].std()),
                         "dx_err": float(np.abs(d[:, 0] - dx_an).max()),
                         "dphi_max_rms": float(np.abs(d[:, 4]).max() / t[:, 4].std()),
                         "dphi_max_deg": float(np.degrees(np.abs(d[:, 4]).max())),
                         "dphi_err": float(np.abs(d[:, 4] - dphi_an).max())})
    return rows


def drift_inventory():
    """Number of DriftTrv elements and total drift length per section."""
    from xtravel.beam_elements import DriftTrv
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead, read_dat
    from xtravel.lattice import line_from_deck
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    inv = {}
    for name, deck, inp in [(n, d, CHAIN_INPUT) for n, d in CHAIN] + [TL]:
        line, _ = line_from_deck(read_deck(repo / deck), flag_dead(read_dat(repo / inp)))
        drifts = [e for e in (line.element_dict[n] for n in line.element_names)
                  if isinstance(e, DriftTrv)]
        inv[name] = (len(drifts), float(sum(e.length / e.ns * 0.5 * e.n_half_steps for e in drifts)))
    return inv


def input_angles():
    """rms x' and y' of the beam entering each section (travel variant)."""
    from xtravel.io import flag_dead, read_dat
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    beams = {"MEBT": flag_dead(read_dat(repo / CHAIN_INPUT)).cord}
    prev = "MEBT"
    for name, _ in CHAIN[1:]:
        beams[name] = load("travel", prev)[0]
        prev = name
    beams["TL"] = flag_dead(read_dat(repo / TL[2])).cord
    out = {}
    for k, c in beams.items():
        a = c[:, 6] == 0
        out[k] = (float(c[a, 1].std()), float(c[a, 3].std()))
    return out


def write_report(res, times, one, inv, ang):
    L = ["# M4.2 - DriftTrv against xt.Drift (LINAC4)", "",
         "Generated by `tools/m4_drift.py`. A swapped drift is `ToNativeTrv`, `xt.Drift`, `ToTravelTrv`",
         "(D25); consecutive drifts share the converters. Everything else stays `*Trv`. LINAC4 from 3 MeV:",
         "MEBT -> DTL -> CCDTL -> PIMS chained (62-65 mA, space charge on); transfer line: nominal 2019.",
         "",
         "## The three drift models", "",
         "| | position | time of flight (path factor f: dt = L f / (beta c)) |", "|---|---|---|",
         "| TRAVEL `DRIFT` | x += L x' | f = sqrt(1 + tan^2 x' + tan^2 y') |",
         "| xt.Drift expanded | x += L px/(1+delta) = L x' | f = 1 + (x'^2 + y'^2)/2 |",
         "| xt.Drift exact | x += L px/pz = L x'/sqrt(1 - x'^2 - y'^2) | f = 1/sqrt(1 - x'^2 - y'^2) |",
         "",
         "With x' = P_x/P (D12): expanded = TRAVEL in x and y; the flight times differ at 4th order",
         "(f_TRAVEL - f_expanded = (x'^4 + y'^4)/3 - (x'^2 + y'^2)^2/8 + ...). Exact differs from TRAVEL",
         "at 3rd order in x (L x'(x'^2 + y'^2)/2) and at 4th order in time. TRAVEL itself mixes the",
         "readings of x' (Q1): slope in the position update, angle (tan) in the speed.", "",
         f"## One drift of {L_ONE} m, no space charge", "",
         "Measured difference to `DriftTrv`, and its deviation from the analytic one (last two columns).", "",
         "| beam | model | rms x' [mrad] | max angle [mrad] | max dx / rms x | max dphi [deg] | "
         "max dphi / rms phi | dx - analytic [m] | dphi - analytic [rad] |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in one:
        L.append(f"| {r['beam']} | {r['model']} | {1e3 * r['rms_xp']:.2f} | {1e3 * r['max_xp']:.1f} | "
                 f"{r['dx_max_rms']:.1e} | {r['dphi_max_deg']:.1e} | {r['dphi_max_rms']:.1e} | "
                 f"{r['dx_err']:.0e} | {r['dphi_err']:.0e} |")
    L += ["", "## Drifts per section", "",
          "| section | DriftTrv elements | drift length [m] | rms x', y' at entry [mrad] |",
          "|---|---|---|---|"]
    for s in SECTIONS:
        L.append(f"| {s} | {inv[s][0]} | {inv[s][1]:.3f} | {1e3 * ang[s][0]:.2f}, {1e3 * ang[s][1]:.2f} |")
    L.append("")
    for v in ("drift_roundtrip", "drift_expanded", "drift_exact", "ulp"):
        L += [f"## {v} (against travel)", ""] + variant_tables(res[v], "travel", v)
    L += times_table(times)
    (OUT / "report.md").write_text("\n".join(L))
    (OUT / "results.json").write_text(json.dumps({"chain": res, "one_drift": one, "inventory": inv,
                                                  "input_angles": ang}, indent=1))


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--child":
        child(sys.argv[2], Path(sys.argv[3]))
        return 0
    OUT.mkdir(parents=True, exist_ok=True)
    times = run_variants(__file__, VARIANTS, "--rerun" in sys.argv)
    res = {v: {s: compare(s, "travel", v) for s in SECTIONS}
           for v in ("drift_roundtrip", "drift_expanded", "drift_exact", "ulp")}
    write_report(res, times, one_drift(), drift_inventory(), input_angles())
    print("M4.2 drift: report written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
