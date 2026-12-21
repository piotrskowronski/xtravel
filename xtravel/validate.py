"""M1 harness: run one deck on one beam through TRAVEL (with dumps) and through the *Trv
elements, and compare every snapshot (``xtravel.compare``)."""
from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

from .compare import RunComparison, compare_runs, snapshots_from_trackdump
from .coords import particles_from_beam
from .deck import read_deck
from .fortran import read_trackdump, run_travel, travel_executable
from .io import flag_dead, read_dat
from .lattice import elements_from_deck, track_cards

DUMP_BUILD = "d452ecc+dump"


def run_case(deck: Path | str, beam_file: Path | str, workdir: Path | str,
             build: str = DUMP_BUILD, sc: bool = False, timeout: float = 600) -> RunComparison:
    """TRAVEL ``build`` dumps the beam after every card (and around every SC kick if ``sc``);
    xtravel tracks the same deck card by card from the same file, after TRAVEL's FLAGDEAD."""
    deck, beam_file, workdir = Path(deck), Path(beam_file), Path(workdir)
    run = run_travel(travel_executable(build), beam_file, deck, workdir,
                     env={"XTRAVEL_DUMP": "ELEM,SC" if sc else "ELEM"}, timeout=timeout)
    if run.returncode != 0:
        raise RuntimeError(f"TRAVEL failed (rc={run.returncode}) on {deck.name}:\n"
                           + run.stdout[-1500:])
    ref = snapshots_from_trackdump(read_trackdump(workdir / "TRACKDUMP.BIN"))
    beam = flag_dead(read_dat(beam_file))
    test = track_cards(elements_from_deck(read_deck(deck), beam), particles_from_beam(beam), beam)
    return compare_runs(ref, test)


def write_deck(path: Path | str, body: str, comment: str = "xtravel test deck") -> Path:
    """A deck file as TRAVEL decks are written: CRLF line ends, SENTINEL at the end.
    ``body`` uses plain newlines."""
    path = Path(path)
    lines = [f"c {comment}"] + [l for l in body.strip("\n").split("\n")] + ["SENTINEL", ""]
    path.write_bytes("\r\n".join(lines).encode())
    return path


@dataclass
class M2Result:
    """M2 run: card-by-card comparison of every snapshot (``cmp``), the end of an ``xt.Line``
    against TRAVEL's last snapshot, and beam moments against TRAVEL's AvgOut/RMSOut."""
    cmp: RunComparison
    line_max_ulp: int               # xt.Line end beam vs TRAVEL's final beam (all 9 columns)
    line_rows_identical: bool
    moments_ref: list[dict]         # xtravel.stats.moments of TRAVEL's snapshots (kind 1 phys, 2)
    moments_test: list[dict]        # same for xtravel's snapshots
    moments_max_ulp: int            # between the two lists
    text_rows: int                  # AvgOut/RMSOut rows matched
    text_max_rel: float             # max |printed(moment) - TRAVEL text| / |text| (0: identical)
    text_mismatch: list             # (row, key, ours, travel) where printed values differ
    s: list[float]                  # TOTLEN of the AvgOut rows [m]
    labels: list[str]
    travel_seconds: float = 0.0     # TRAVEL run (with dumps)
    line_seconds: float = 0.0       # xt.Line.track (kernels already compiled)

    def passes(self) -> bool:
        return (self.cmp.passes(max_ulp=0) and self.line_max_ulp == 0 and self.line_rows_identical
                and self.moments_max_ulp == 0 and not self.text_mismatch and self.text_rows > 0)


def _moment_snapshots(snaps, physical, own_type):
    """Snapshots where TRAVEL prints AvgOut (own_type 33) or RMSOut (34): when the card switches
    the output on, after every physical card, before every SC kick."""
    return [s for s in snaps
            if (s.key[1] == 1 and (s.ntype in physical or s.ntype == own_type)) or s.key[1] == 2]


def run_m2_case(deck: Path | str, beam_file: Path | str, workdir: Path | str,
                build: str = DUMP_BUILD, timeout: float = 600) -> M2Result:
    import numpy as np
    from .compare import ulp_distance
    from .lattice import PHYSICAL, line_from_deck
    from .coords import beam_from_particles
    from . import stats
    deck, beam_file, workdir = Path(deck), Path(beam_file), Path(workdir)
    run = run_travel(travel_executable(build), beam_file, deck, workdir,
                     env={"XTRAVEL_DUMP": "ELEM,SC"}, timeout=timeout)
    if run.returncode != 0:
        raise RuntimeError(f"TRAVEL failed (rc={run.returncode}) on {deck.name}:\n"
                           + run.stdout[-1500:])
    ref = snapshots_from_trackdump(read_trackdump(workdir / "TRACKDUMP.BIN"))
    beam = flag_dead(read_dat(beam_file))
    parsed = read_deck(deck)
    test = track_cards(elements_from_deck(parsed, beam), particles_from_beam(beam), beam)
    cmp = compare_runs(ref, test)

    # the whole deck as one xt.Line
    line, _ = line_from_deck(parsed, beam)
    line.build_tracker()
    p = particles_from_beam(beam)
    t0 = time.perf_counter()
    line.track(p)
    line_seconds = time.perf_counter() - t0
    end = beam_from_particles(p, beam).cord
    last = ref[-1].cord
    u = ulp_distance(last, end)
    line_ulp = int(np.max(u)) if u.size else 0
    rows_same = bool((last.view(np.uint64) == end.view(np.uint64)).all())

    # moments of TRAVEL's particles and of ours at every printed row, then TRAVEL's printed values
    keys = list(stats.AVG_COLUMNS) + list(stats.RMS_COLUMNS)
    mref, mtest, mismatch, maxrel, mu = [], [], [], 0.0, 0
    files = ((33, stats.read_avgout(workdir / "AvgOut.xls"), stats.AVG_COLUMNS),
             (34, stats.read_rmsout(workdir / "RMSOut.xls"), stats.RMS_COLUMNS))
    for own, rows, cols in files:
        sref = _moment_snapshots(ref, PHYSICAL, own)
        stest = _moment_snapshots(test, PHYSICAL, own)
        if not (len(rows) == len(sref) == len(stest)):
            mismatch.append((own, "rows", len(rows), len(sref), len(stest)))
        for row, a_, b_ in zip(rows, sref, stest):
            ma = stats.moments(a_.cord, a_.scalars["p0"], beam.mass)
            mb = stats.moments(b_.cord, b_.scalars["p0"], beam.mass)
            if own == 33:
                mref.append(ma)
                mtest.append(mb)
            if row.ncard != a_.key[0]:
                mismatch.append((own, "card", row.ncard, a_.key))
            for k in keys:
                mu = max(mu, int(ulp_distance(np.array([ma[k]]), np.array([mb[k]]))[0]))
            for k, col in cols.items():
                t, o = row.values[col - 1], stats.printed(ma[k])
                if t != o:
                    mismatch.append((own, row.ncard, k, ma[k], t))
                if t != 0:
                    maxrel = max(maxrel, abs(o - t) / abs(t))
    avg = files[0][1]
    n = len(avg)
    s = [r.values[2] for r in avg]
    labels = [f"{r.ncard}/{r.ntype}" for r in avg]
    return M2Result(cmp, line_ulp, rows_same, mref, mtest, mu, n, maxrel, mismatch, s, labels,
                    run.seconds, line_seconds)
