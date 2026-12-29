"""M0.5: round-trip precision of TRAVEL beam <-> xt.Particles in both frames (D12).

Writes docs/validation/m0_coordinates/report.md.
"""
import datetime
from pathlib import Path

import numpy as np

from xtravel.coords import beam_from_particles, particles_from_beam
from xtravel.io import read_dat
from xtravel.reference.repos import linac4_repository

ROOT = Path(__file__).resolve().parent.parent


def _l4():
    try:
        return linac4_repository()
    except FileNotFoundError:
        return Path("/box/Public/L4/Model_Repository_al_oct2012")   # reported as missing


BEAMS = {
    "Linac4 DTL input (H-)": Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT",
    "Linac4 CCDTL input": _l4() / "5.CCDTL/CCDTL_in.dat",
    "LINAC3 RFQ output (Pb29+)": Path.home() / "cern/acc-models-linac3/sections/ITM/RFQ_out29.dat",
}
COLS = ["x", "x'", "y", "y'", "phase", "delta", "lost", "charge", "mass"]

md = ["# M0.5: TRAVEL beam <-> xt.Particles round trip", "",
      f"Generated {datetime.date.today()} by `tools/m0_coordinates.py`. For each beam: "
      "`beam_from_particles(particles_from_beam(beam, frame), beam, frame)` compared bit for bit "
      "with the input. Each cell: % of particles exact / maximum error in ULP.", ""]
for frame in ("travel", "native"):
    md += [f"## frame = `{frame}`", "", "| Beam | N | " + " | ".join(COLS) + " | P0 |",
           "|---|---|" + "---|" * (len(COLS) + 1)]
    for name, f in BEAMS.items():
        if not f.exists():
            md.append(f"| {name} | missing `{f}` |")
            continue
        b = read_dat(f)
        bb = beam_from_particles(particles_from_beam(b, frame), b, frame)
        u = np.abs(bb.cord.view(np.int64) - b.cord.view(np.int64))
        cells = [f"{100 * np.mean(u[:, i] == 0):.2f} / {u[:, i].max()}" for i in range(9)]
        md.append(f"| {name} | {b.n} | " + " | ".join(cells) + f" | {'exact' if bb.p0 == b.p0 else 'differs'} |")
    md.append("")
md += ["Conclusion (D12): only the TRAVEL frame is exact, so the `*Trv` elements work in it; "
       "conversion to the native frame happens only at boundaries with native xsuite elements.", ""]
out = ROOT / "docs/validation/m0_coordinates/report.md"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text("\n".join(md))
print("\n".join(md))
