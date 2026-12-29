"""M0.6 - validate the comparison harness on TRAVEL itself (first DTL cell, full beam, SC on).

1. determinism: two identical runs of the instrumented build must agree to 0 ULP at every
   snapshot (after every card and before/after every SC kick);
2. sensitivity: the input x of every particle moved by +1 ULP; the report shows how the
   difference grows through drift, cavity, quadrupole and space charge (input for the
   D10 tolerances of M1).

Writes docs/validation/m0_compare_determinism/ and docs/validation/m0_compare_1ulp/.
Needs the d452ecc+dump build (README, Bootstrap). About 10 s and 1 GB of temporary dumps
in reference/runs/m0_compare (deleted at the end unless --keep).
"""
from __future__ import annotations

import dataclasses
import shutil
import sys
from pathlib import Path

import numpy as np

from xtravel.reference.compare import (ATOL, RTOL, compare_runs, snapshots_from_trackdump,
                             tolerance_floor, write_report)
from xtravel.reference.fortran import REFERENCE_DIR, read_trackdump, run_travel, travel_executable
from xtravel.io import read_dat, write_dat

ROOT = REFERENCE_DIR.parent
DECK = ROOT / "tests/data/dtl_first_cell.txt"
BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"
BUILD = "d452ecc+dump"
RUNS = REFERENCE_DIR / "runs/m0_compare"
DOCS = ROOT / "docs/validation"
ENV = {"XTRAVEL_DUMP": "ELEM,SC"}

DESCRIPTION = (
    f"Deck `tests/data/dtl_first_cell.txt` (first Linac4 DTL cell: SC 62.44 mA rings of charge, "
    f"NS = 4, drift, cavity, drift, quadrupole, drift, cavity, drift), beam `{BEAM}` "
    f"(89 204 particles), build `{BUILD}` with tracking dumps after every card and before/after "
    f"every SC kick.")


def dump_run(name, beam):
    r = run_travel(travel_executable(BUILD), beam, DECK, RUNS / name, env=ENV, timeout=600)
    if r.returncode != 0:
        raise RuntimeError(f"{name}: TRAVEL failed\n{r.stdout[-2000:]}")
    return snapshots_from_trackdump(read_trackdump(r.workdir / "TRACKDUMP.BIN"))


def main():
    keep = "--keep" in sys.argv
    RUNS.mkdir(parents=True, exist_ok=True)
    ref = dump_run("ref", BEAM)

    again = dump_run("ref_again", BEAM)
    cmp = compare_runs(ref, again)
    p = write_report(cmp, DOCS / "m0_compare_determinism",
                     "M0.6 - determinism: TRAVEL run twice", DESCRIPTION,
                     criterion={"max_ulp": 0})
    print(p, "max ULP", cmp.max_ulp, "pass", cmp.passes(max_ulp=0))

    b = read_dat(BEAM)
    cord = b.cord.copy()
    cord[:, 0] = np.nextafter(cord[:, 0], np.inf)
    shifted = RUNS / "DTL_IN_x_plus_1ulp.DAT"
    write_dat(shifted, dataclasses.replace(b, cord=cord))
    pert = dump_run("x_plus_1ulp", shifted)
    cmp = compare_runs(ref, pert)
    p = write_report(
        cmp, DOCS / "m0_compare_1ulp",
        "M0.6 - sensitivity: input x moved by 1 ULP",
        DESCRIPTION + " Test run: the same, with x of every particle moved by +1 ULP "
        "(`numpy.nextafter`). It shows how much a last-bit difference grows: the noise floor "
        "that any port which is not bit-exact (space charge) has to be judged against, and "
        "the calibration of the D14 combined tolerance (table at the end).",
        criterion={"combined": True})
    by_rtol, by_atol = tolerance_floor(ref, pert)
    T = ["", "## D14 calibration: combined tolerance needed by this 1-ULP run", "",
         "A value is within if relative <= rtol OR |difference| <= atol x rms. "
         "Over all snapshots and phase-space coordinates:", "",
         "| given rtol | values above it | atol (x rms) needed |", "|---|---|---|"]
    T += [f"| {r:g} | {n} | {a:.2e} |" for r, a, n in by_rtol]
    T += ["", "| given atol (x rms) | values above it | rtol needed |", "|---|---|---|"]
    T += [f"| {a:g} | {n} | {r:.2e} |" for a, r, n in by_atol]
    T += ["", f"Defaults chosen (D14): rtol = {RTOL:g}, atol = {ATOL:g} x rms.", ""]
    with open(p, "a") as f:
        f.write("\n".join(T))
    print(p, "max ULP", cmp.max_ulp, "max rel", cmp.max_rel, "n_out", cmp.n_out,
          "excess", cmp.max_excess)

    if not keep:
        shutil.rmtree(RUNS)


if __name__ == "__main__":
    main()
