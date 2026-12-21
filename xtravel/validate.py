"""M1 harness: run one deck on one beam through TRAVEL (with dumps) and through the *Trv
elements, and compare every snapshot (``xtravel.compare``)."""
from __future__ import annotations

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
