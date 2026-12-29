"""M4.4: CavityTrv (card 22) -> native RFGap (D28), one effect at a time, on LINAC4.

usage: python3 tools/m4_gap.py [--rerun]

Variants (machinery and beams: tools/m4_common.py), each against `travel` (the bit-exact port):
  gap_roundtrip  frame converters around every unchanged CavityTrv (cost of the conversion)
  gap_cavity     every CavityTrv -> NativeGap with radial_model 0: xt.Cavity's longitudinal kick
                 only (no radial dependence of the gain, no RF focusing), reference following the
                 synchronous particle. Measures what xt.Cavity lacks for a linac.
  gap_panofsky   NativeGap with radial_model 1: the native gap physics (I0 gain, I1 RF focusing at
                 the mid-gap velocity, K with gamma)
  ulp            (from M4.1) noise floor
In all NativeGap variants the synchronous phase is TRAVEL's own (DPHI, or RFPHI from WC with
card 21), so only the gap physics changes.

Also single gaps without space charge (synthetic beams, 352.2 MHz, 1 MV): the chain of checks
RFGap = NumPy model (xtravel/reference/rf_gap_reference.py) = CavityTrv with TRAVEL's approximations, and the
size of each approximation. Writes docs/validation/m4_4_gap/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from m4_common import (CHAIN, CHAIN_INPUT, ROOT, SECTIONS, TL, compare, run_child,  # noqa: E402
                       run_variants, times_table, variant_tables)

OUT = ROOT / "docs/validation/m4_4_gap"
VARIANTS = {"travel": "travel", "ulp": "travel", "gap_roundtrip": "travel", "gap_cavity": "travel",
            "gap_panofsky": "travel"}
SWAP = {"gap_roundtrip": "roundtrip", "gap_cavity": "cavity", "gap_panofsky": "panofsky"}


def child(variant: str, outdir: Path):
    from xtravel.native import swap_line
    if variant == "ulp":
        raise SystemExit("run tools/m4_constants.py first: it makes the ulp variant")
    how = SWAP.get(variant)
    run_child(variant, outdir, transform=(lambda line: swap_line(line, gap=how)) if how else None)


def _beam(ekin, sig, n=20000, mass=0.93827208816, freq=352.2e6, seed=3):
    from xtravel.io import TravelBeam
    rng = np.random.default_rng(seed)
    c = np.zeros((n, 9))
    c[:, 0], c[:, 1] = rng.normal(0, sig, n), rng.normal(0, 2e-3, n)
    c[:, 2], c[:, 3] = rng.normal(0, sig, n), rng.normal(0, 2e-3, n)
    c[:, 4], c[:, 5] = rng.normal(0, 0.3, n), rng.normal(0, 1e-3, n)
    c[:, 7], c[:, 8] = 1.0, mass
    return TravelBeam(p0=float(np.sqrt((mass + ekin) ** 2 - mass ** 2)), phi0=0.0, freq=freq,
                      mass=mass, charge=1.0, cord=c)


def one_gap():
    """Single gaps: max |difference| to CavityTrv of each variant, and rms / rms kick."""
    from xtravel.beam_elements import RFGap
    from xtravel.beam_elements.cavity_trv import CavityTrv, TrvState
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.reference.rf_gap_reference import from_particles, thin_gap
    volt, dphi = 1.0e6, -0.5
    rows = []
    for ekin in (0.003, 0.05, 0.16):
        for sig in (1.5e-3, 3e-3):
            b = _beam(ekin, sig)
            pt = particles_from_beam(b, "travel")
            CavityTrv(volt, dphi, 1, 0.0, TrvState(b.mass, b.charge, b.freq), nelm=1).track(pt)
            ref = beam_from_particles(pt, b, "travel")
            kick = ref.cord - b.cord
            out = {}
            for name, kw in (("model_travel", dict(travel=True)),
                             ("k_with_gamma", dict(k_without_gamma=False, truncated_series=True)),
                             ("full_series", dict(k_without_gamma=True, truncated_series=False)),
                             ("model_native", {})):
                pn = particles_from_beam(b, "native")
                r = thin_gap(from_particles(pn), volt, b.freq, dphi + np.pi / 2, 1.0, True, **kw)
                for k in ("px", "py", "zeta", "delta"):
                    getattr(pn, k)[:] = r[k]
                pn.p0c[:] = r["p0c"]
                out[name] = beam_from_particles(pn, b, "native")
            pg = particles_from_beam(b, "native")
            RFGap(voltage=volt, frequency=b.freq, phase=dphi + np.pi / 2, radial_model=1,
                  update_p0c=1).track(pg)
            out["rfgap"] = beam_from_particles(pg, b, "native")
            pc = particles_from_beam(b, "native")
            RFGap(voltage=volt, frequency=b.freq, phase=dphi + np.pi / 2, update_p0c=1).track(pc)
            out["xt_cavity"] = beam_from_particles(pc, b, "native")
            for name, o in out.items():
                d = o.cord - ref.cord
                rows.append({"ekin_mev": 1e3 * ekin, "sig_mm": 1e3 * sig, "variant": name,
                             "p0_rel": o.p0 / ref.p0 - 1,
                             "max_xp": float(np.abs(d[:, 1]).max()), "max_dp": float(np.abs(d[:, 5]).max()),
                             "rel_xp": float(np.sqrt((d[:, 1] ** 2).mean()) / kick[:, 1].std()),
                             "rel_dp": float(np.sqrt((d[:, 5] ** 2).mean()) / kick[:, 5].std())})
    return rows


def gap_inventory():
    from xtravel.beam_elements.cavity_trv import CavityTrv
    from xtravel.deck import read_deck
    from xtravel.io import flag_dead, read_dat
    from xtravel.lattice import line_from_deck
    from xtravel.reference.repos import linac4_repository
    repo = linac4_repository()
    inv = {}
    for name, deck, inp in [(n, d, CHAIN_INPUT) for n, d in CHAIN] + [TL]:
        line, _ = line_from_deck(read_deck(repo / deck), flag_dead(read_dat(repo / inp)))
        gaps = [e for e in (line.element_dict[n] for n in line.element_names)
                if isinstance(e, CavityTrv)]
        inv[name] = (len(gaps), float(sum(abs(g.volt) for g in gaps)) * 1e-6)
    return inv


DESCR = {
    "model_travel": "NumPy model with TRAVEL's approximations (K without gamma, truncated series)",
    "k_with_gamma": "model, only K with gamma (Q24 corrected)",
    "full_series": "model, only the exact Bessel functions",
    "model_native": "model, native physics (both)",
    "rfgap": "RFGap radial_model 1 (C kernel)",
    "xt_cavity": "RFGap radial_model 0 (= xt.Cavity + reference update)",
}


def write_report(res, times, one, inv):
    L = ["# M4.4 - CavityTrv against the native RF gap RFGap (LINAC4)", "",
         "Generated by `tools/m4_gap.py`. A swapped gap is `ToNativeTrv`, `NativeGap`, `ToTravelTrv`:",
         "`NativeGap` is a thin `RFGap` (D28, `docs/proposals/rf_gap.md`) with the phase of TRAVEL's",
         "synchronous particle (DPHI, or RFPHI from WC with card 21, computed by the original",
         "`CavityTrv`), the voltage in GV (the native frame keeps GeV) and `update_p0c = 1` (the",
         "reference follows the synchronous particle, as TRAVEL's P0 = NEWP0). Everything else stays",
         "`*Trv`. LINAC4 from 3 MeV: MEBT -> DTL -> CCDTL -> PIMS chained (space charge on); transfer",
         "line: nominal 2019.", "",
         "## The models", "",
         "| | energy gain | transverse |", "|---|---|---|",
         "| TRAVEL `CAVITY` (card 22) | q V cos(alpha) XI0, XI0 = I0 series to a^3, a = (K r/2)^2, K = 2 pi f/(beta0 c) | dP_r ~ -q V K sin(alpha) XI1OKR (1 - beta_m beta0)/beta_m r, XI1OKR = I1(Kr)/(Kr) to a^2 |",
         "| `RFGap` radial_model 1 | q V T I0(K r) sin(psi), K = 2 pi f/(beta0 gamma0 c), exact I0 | the same with exact I1(Kr)/(Kr) and K with gamma |",
         "| `RFGap` radial_model 0 = `xt.Cavity` | q V sin(psi) | none |",
         "",
         "psi = alpha + pi/2 in this frame (cos -> sin). The only physics differences between TRAVEL",
         "and radial_model 1 are TRAVEL's approximations: K without gamma (quirk Q24, the gain at radius",
         "r is too large by (pi r / lambda)^2 relative) and the truncated series.", "",
         "## Single gap, no space charge", "",
         "Synthetic proton beams (x, y Gaussian with the given sigma, x', y' 2 mrad, phase 0.3 rad,",
         "dp 1e-3), 352.2 MHz, 1 MV, DPHI = -0.5 rad. Difference to `CavityTrv`: max |d| in x' [rad]",
         "and dp, and rms(d) / rms(kick of CavityTrv).", "",
         "| W [MeV] | sigma [mm] | variant | P0 rel | max x' | max dp | rms x' / rms kick | rms dp / rms kick |",
         "|---|---|---|---|---|---|---|---|"]
    for r in one:
        L.append(f"| {r['ekin_mev']:.0f} | {r['sig_mm']:.1f} | {DESCR[r['variant']]} | {r['p0_rel']:+.1e} | "
                 f"{r['max_xp']:.1e} | {r['max_dp']:.1e} | {r['rel_xp']:.1e} | {r['rel_dp']:.1e} |")
    L += ["", "So: the model with TRAVEL's approximations reproduces `CavityTrv` to rounding; `RFGap`",
          "reproduces the native model to rounding (also `tests/test_rf_gap.py`); K with gamma is",
          "almost the whole physics difference, energy independent as (pi r/lambda)^2 predicts; the",
          "series truncation matters only at 3 MeV with large beams. `xt.Cavity` misses the RF",
          "(de)focusing entirely (the x' column).", "",
          "## Gaps per section", "",
          "| section | CavityTrv elements | sum of abs(VOLT) [MV] |", "|---|---|---|"]
    for s in SECTIONS:
        L.append(f"| {s} | {inv[s][0]} | {inv[s][1]:.2f} |")
    L.append("")
    for v in ("gap_roundtrip", "gap_cavity", "gap_panofsky", "ulp"):
        L += [f"## {v} (against travel)", ""] + variant_tables(res[v], "travel", v)
    L += times_table(times)
    (OUT / "report.md").write_text("\n".join(L))
    (OUT / "results.json").write_text(json.dumps({"chain": res, "one_gap": one, "inventory": inv},
                                                 indent=1))


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--child":
        child(sys.argv[2], Path(sys.argv[3]))
        return 0
    OUT.mkdir(parents=True, exist_ok=True)
    one = one_gap()
    times = run_variants(__file__, VARIANTS, "--rerun" in sys.argv)
    res = {v: {s: compare(s, "travel", v) for s in SECTIONS}
           for v in ("gap_roundtrip", "gap_cavity", "gap_panofsky", "ulp")}
    write_report(res, times, one, gap_inventory())
    print("M4.4 gap: report written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
