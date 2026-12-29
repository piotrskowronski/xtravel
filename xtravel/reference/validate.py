"""M1 harness: run one deck on one beam through TRAVEL (with dumps) and through the *Trv
elements, and compare every snapshot (``xtravel.reference.compare``)."""
from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .compare import RunComparison, compare_runs, snapshots_from_trackdump
from ..coords import particles_from_beam
from ..deck import read_deck
from .fortran import read_trackdump, run_travel, travel_executable
from ..io import flag_dead, read_dat
from ..lattice import elements_from_deck, track_cards

DUMP_BUILD = "d452ecc+dump"


def run_case(deck: Path | str, beam_file: Path | str, workdir: Path | str,
             build: str = DUMP_BUILD, sc: bool = False, timeout: float = 600) -> RunComparison:
    """TRAVEL ``build`` dumps the beam after every card (and around every SC kick if ``sc``);
    xtravel tracks the same deck card by card from the same file, after TRAVEL's FLAGDEAD."""
    deck, beam_file, workdir = Path(deck), Path(beam_file), Path(workdir)
    run = run_travel(travel_executable(build), beam_file, deck, workdir,
                     extra_files=read_deck(deck).input_files(),
                     env={"XTRAVEL_DUMP": "ELEM,SC" if sc else "ELEM"}, timeout=timeout)
    if run.returncode != 0:
        raise RuntimeError(f"TRAVEL failed (rc={run.returncode}) on {deck.name}:\n"
                           + run.stdout[-1500:])
    ref = snapshots_from_trackdump(read_trackdump(workdir / "TRACKDUMP.BIN"))
    beam = flag_dead(read_dat(beam_file))
    test = track_cards(elements_from_deck(read_deck(deck), beam), particles_from_beam(beam), beam)
    return compare_runs(ref, test)


@dataclass
class StatResult:
    """Random cards (D39): TRAVEL and xtravel draw different random numbers, so the beams are
    compared by their moments at every snapshot, within ``nsigma`` standard errors."""
    keys: list
    worst: list          # per snapshot: (max |difference| / standard error, what)
    passes: bool
    nsigma: float


def _stat_rows(cord):
    alive = cord[:, 6] == 0
    return cord[alive][:, [0, 1, 2, 3, 4, 5, 8]]     # + the mass (card 31 changes it)


def compare_statistical(ref, test, nsigma: float = 5.0) -> StatResult:
    """Per snapshot (same keys): alive counts within nsigma sqrt(lost + 1); per coordinate the mean
    within nsigma sqrt(var_ref / n_ref + var_test / n_test), and the variance within nsigma times
    its standard error from the fourth central moment, sqrt(sum (m4 - var^2) / n) (+ 1e-300):
    not the Gaussian sqrt(2 / n) var, as a beam with decays or scattering has a core and a halo
    (high kurtosis)."""
    names = ("x", "xp", "y", "yp", "phi", "dp", "mass")
    tk = {s.key: s for s in test}
    keys, worst, ok = [], [], True
    for r in ref:
        t = tk.get(r.key)
        if t is None:
            ok = False
            worst.append((np.inf, "missing snapshot"))
            keys.append(r.key)
            continue
        a, b = _stat_rows(r.cord), _stat_rows(t.cord)
        na, nb = len(a), len(b)
        nall = len(r.cord)
        lost = max(nall - na, nall - nb)
        cand = [(abs(na - nb) / np.sqrt(lost + 1.0), "alive")]
        if na > 1 and nb > 1:
            with np.errstate(all="ignore"):
                for i, nm in enumerate(names):
                    va, vb = a[:, i].var(), b[:, i].var()
                    m4a = np.mean((a[:, i] - a[:, i].mean())**4)
                    m4b = np.mean((b[:, i] - b[:, i].mean())**4)
                    se_m = np.sqrt(va / na + vb / nb) + 1e-300
                    se_v = np.sqrt(max(m4a - va * va, 0.0) / na + max(m4b - vb * vb, 0.0) / nb) + 1e-300
                    cand.append((abs(a[:, i].mean() - b[:, i].mean()) / se_m, f"mean {nm}"))
                    cand.append((abs(va - vb) / se_v, f"var {nm}"))
        w = max(cand, key=lambda c: (np.nan_to_num(c[0], nan=np.inf)))
        if not w[0] <= nsigma:
            ok = False
        keys.append(r.key)
        worst.append(w)
    return StatResult(keys, worst, ok, nsigma)


def run_statistical(deck: Path | str, beam_file: Path | str, workdir: Path | str,
                    seed=0, nsigma: float = 5.0, sc: bool = False,
                    timeout: float = 600) -> StatResult:
    """``run_case`` for decks with random cards (1, 10, 31, 60-69; D39): moments, not bits."""
    deck, beam_file, workdir = Path(deck), Path(beam_file), Path(workdir)
    run = run_travel(travel_executable(DUMP_BUILD), beam_file, deck, workdir,
                     extra_files=read_deck(deck).input_files(),
                     env={"XTRAVEL_DUMP": "ELEM,SC" if sc else "ELEM"}, timeout=timeout)
    if run.returncode != 0:
        raise RuntimeError(f"TRAVEL failed (rc={run.returncode}) on {deck.name}:\n"
                           + run.stdout[-1500:])
    ref = snapshots_from_trackdump(read_trackdump(workdir / "TRACKDUMP.BIN"))
    beam = flag_dead(read_dat(beam_file))
    test = track_cards(elements_from_deck(read_deck(deck), beam, seed=seed),
                       particles_from_beam(beam), beam)
    return compare_statistical(ref, test, nsigma)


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
    from ..lattice import PHYSICAL, PRINTS, PRINTS_AVG_ONLY, line_from_deck
    from ..coords import beam_from_particles
    from .. import stats
    deck, beam_file, workdir = Path(deck), Path(beam_file), Path(workdir)
    run = run_travel(travel_executable(build), beam_file, deck, workdir,
                     extra_files=read_deck(deck).input_files(),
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
    parsed_deck = read_deck(deck)
    files = ((33, stats.read_avgout(workdir / output_file(parsed_deck, 33, "AvgOut.xls")),
              stats.AVG_COLUMNS),
             (34, stats.read_rmsout(workdir / output_file(parsed_deck, 34, "RMSOut.xls")),
              stats.RMS_COLUMNS))
    for own, rows, cols in files:
        kinds = PHYSICAL | (PRINTS if own == 33 else PRINTS - PRINTS_AVG_ONLY)
        sref = _moment_snapshots(ref, kinds, own)
        stest = _moment_snapshots(test, kinds, own)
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


@dataclass
class LatticeResult:
    """A long deck (M3): per-particle comparison after every card (streamed, TRAVEL dump kind 0/1
    only), moments at every AvgOut/RMSOut row (every physical card and every SC step) against
    TRAVEL's printed values, and the deck as one xt.Line against TRAVEL's final beam."""
    cmp: RunComparison
    text_rows: dict                 # {33: rows, 34: rows}
    text_mismatch: list
    text_max_rel: float
    line_max_ulp: int
    line_rows_identical: bool
    travel_seconds: float
    cards_seconds: float            # card-by-card tracking with comparisons
    line_seconds: float             # xt.Line.track
    s: list = None                  # TOTLEN of AvgOut rows
    moments: list = None            # xtravel moments at the AvgOut rows

    def passes(self) -> bool:
        return (self.cmp.passes(max_ulp=0) and self.line_max_ulp == 0 and self.line_rows_identical
                and not self.text_mismatch and min(self.text_rows.values(), default=0) > 0)


def run_lattice_case(deck: Path | str, beam_file: Path | str, workdir: Path | str,
                     build: str = DUMP_BUILD, timeout: float = 3600, line: bool = True,
                     context=None) -> LatticeResult:
    """Like ``run_m2_case`` for decks too long to dump every SC step: TRAVEL dumps the beam after
    every card only (XTRAVEL_DUMP=ELEM; ~6.4 MB per card for 89k particles, so put ``workdir`` on
    a large disk); xtravel tracks card by card and compares each card as it goes (one snapshot pair
    in memory). SC steps are checked through the moments TRAVEL prints in AvgOut/RMSOut."""
    import numpy as np
    from .. import stats
    from .compare import Snapshot, compare_snapshots, ulp_distance
    from ..coords import beam_from_particles
    from ..lattice import PHYSICAL, PRINTS, PRINTS_AVG_ONLY, line_from_deck
    from ..beam_elements import AvgOutTrv
    deck, beam_file, workdir = Path(deck), Path(beam_file), Path(workdir)
    run = run_travel(travel_executable(build), beam_file, deck, workdir,
                     extra_files=read_deck(deck).input_files(),
                     env={"XTRAVEL_DUMP": "ELEM"}, timeout=timeout)
    if run.returncode != 0:
        raise RuntimeError(f"TRAVEL failed (rc={run.returncode}) on {deck.name}:\n"
                           + run.stdout[-1500:])
    ref = {}                               # key -> snapshots in order (card 9 repeats keys)
    ref_last = None                        # the last after-card snapshot (the end of the deck)
    for s_ in snapshots_from_trackdump(read_trackdump(workdir / "TRACKDUMP.BIN")):
        ref.setdefault(s_.key, []).append(s_)
        if s_.key[1] == 1:
            ref_last = s_
    beam = flag_dead(read_dat(beam_file))
    parsed = read_deck(deck)
    entries = elements_from_deck(parsed, beam)
    state = entries[0].state
    particles = particles_from_beam(beam, context=context)

    steps, missing, rows = [], [], {33: [], 34: []}   # rows: xtravel moments at printed rows
    # indx: INDX(1:NGOOD), the alive set at the last ADJOURNINDX (start, OPTIONS block of a physical
    # card, every SC step); RMSOUTPUT sums over it without checking CORD(7) (Q23)
    # cen: CENTERVALUES_MOD, the averages of the last AVGOUTPUT (same places), which RMSOUTPUT
    # subtracts (Q23)
    cur = {"card": None, "isc": 0, "on": set(), "indx": None, "cen": None}

    def snap(key, ntype):
        b = beam_from_particles(particles, beam)
        return Snapshot(key, b.cord, {"p0": b.p0, "rfphi": state.rfphi, "wc": state.wc}, ntype)

    def check(key, ntype):
        t = snap(key, ntype)
        if ref.get(key):
            steps.append(compare_snapshots(ref[key].pop(0), t))
        else:
            missing.append(key)
        return t

    def record(t, own_card=None, files=(33, 34)):
        m = None
        for f in ((own_card,) if own_card else files):
            if f in cur["on"] or f == own_card:
                m = m or stats.moments(t.cord, t.scalars["p0"], beam.mass)
                rows[f].append(m)

    def refresh(t):                        # ADJOURNINDX and AVGOUTPUT
        cur["indx"] = t.cord[:, 6] == 0
        cur["cen"] = t                     # moments computed only if a card-4 row needs them

    def recorder(kind):                    # SC: AvgOut/RMSOut rows are printed before the kick
        if kind == 5:                      # an AVGOUTPUT inside a card (card 90): AvgOut row only
            if 33 in cur["on"]:
                c = cur["card"]
                t = snap((c.index, 5, 0), c.ntype)
                rows[33].append(stats.moments(t.cord, t.scalars["p0"], beam.mass))
            return
        if kind == 4:                      # RMSOUTPUT inside card 4: an RMSOut row only, over the
            if 34 in cur["on"]:            # stale INDX (particles killed since count, frozen)
                c = cur["card"]
                t = snap((c.index, 4, cur["isc"]), c.ntype)
                cord = t.cord.copy()
                cord[cur["indx"], 6] = 0.0
                a = cur["cen"]
                cen = stats.moments(a.cord, a.scalars["p0"], beam.mass)
                rows[34].append(stats.moments(cord, t.scalars["p0"], beam.mass, cen))
            return
        if kind == 2:
            cur["isc"] += 1
            c = cur["card"]
            t = snap((c.index, 2, cur["isc"]), c.ntype)
            refresh(t)
            record(t)

    t0 = time.perf_counter()
    AvgOutTrv(state).track(particles)
    refresh(check((0, 0, 0), 0))
    state.recorder = recorder
    try:
        for e in entries:
            cur["card"], cur["isc"] = e.card, 0
            for el in e.elements:
                el.track(particles)
            t = check((e.card.index, 1, cur["isc"]), e.card.ntype)
            nt = e.card.ntype
            if nt in (33, 34):
                on = card_data_on(e.card)
                if on:
                    record(t, own_card=nt)          # the card prints the current beam
                    cur["on"].add(nt)
                else:
                    cur["on"].discard(nt)
            elif nt in PHYSICAL or nt in PRINTS:   # PRINTS: no ADJOURNINDX, but these cards
                refresh(t)                         # lose no particle: INDX is the same
                record(t, files=(33,) if nt in PRINTS_AVG_ONLY else (33, 34))
    finally:
        state.recorder = None
    cards_seconds = time.perf_counter() - t0
    cmp = RunComparison(steps, missing_in_test=[k for k, lst in ref.items() if k[1] <= 1
                                                for _ in lst],   # not paired (popped) above
                        missing_in_ref=missing)

    # TRAVEL's printed moments
    mismatch, maxrel, nrows = [], 0.0, {}
    avg_name = output_file(parsed, 33, "AvgOut.xls")
    for f, reader, cols, name in ((33, stats.read_avgout, stats.AVG_COLUMNS, avg_name),
                                  (34, stats.read_rmsout, stats.RMS_COLUMNS,
                                   output_file(parsed, 34, "RMSOut.xls"))):
        printed_rows = reader(workdir / name) if (workdir / name).exists() else []
        nrows[f] = len(printed_rows)
        if len(printed_rows) != len(rows[f]):
            mismatch.append((f, "rows", len(printed_rows), len(rows[f])))
        for i, (row, m) in enumerate(zip(printed_rows, rows[f])):
            for k, col in cols.items():
                tv, o = row.values[col - 1], stats.printed(m[k])
                if tv != o and not (np.isnan(tv) and np.isnan(o)):
                    mismatch.append((f, i, row.ncard, k, m[k], tv))
                if tv != 0 and np.isfinite(tv):
                    maxrel = max(maxrel, abs(o - tv) / abs(tv))
    avg = stats.read_avgout(workdir / avg_name) if (workdir / avg_name).exists() else []

    # the deck as one xt.Line
    line_ulp, rows_same, line_seconds = -1, False, 0.0
    if line:
        ln, _ = line_from_deck(parsed, beam)
        ln.build_tracker(_context=context) if context is not None else ln.build_tracker()
        p = particles_from_beam(beam, context=context)
        t1 = time.perf_counter()
        ln.track(p)
        line_seconds = time.perf_counter() - t1
        end = beam_from_particles(p, beam).cord
        last = ref_last.cord
        u = ulp_distance(np.asarray(last), end)
        line_ulp = int(np.max(u)) if u.size else 0
        rows_same = bool((np.ascontiguousarray(last).view(np.uint64) == end.view(np.uint64)).all())
    return LatticeResult(cmp, nrows, mismatch, maxrel, line_ulp, rows_same, run.seconds,
                         cards_seconds, line_seconds, [r.values[2] for r in avg], rows[33])


def card_data_on(card) -> bool:
    """Cards 33/34: output switched on (word 2 /= 0)."""
    return len(card.words) > 1 and card.words[1] != 0


def output_file(deck, ntype: int, default: str) -> str:
    """Name of the AvgOut (33) or RMSOut (34) file the deck writes: word 3 of the cards that switch
    the output on (a file number into the deck's file list). One file per type is supported."""
    names = {deck.file(c.words[2]) for c in deck.cards
             if c.ntype == ntype and card_data_on(c) and len(c.words) > 2}
    if len(names) > 1:
        raise NotImplementedError(f"card {ntype} writes to several files: {sorted(names)}")
    return names.pop() if names else default
