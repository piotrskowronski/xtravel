"""Run the Fortran TRAVEL reference executable.

TRAVEL cannot take paths in file names and writes its outputs into the current
directory, so every run gets its own directory: the beam, the deck and any extra
files (field maps, ...) are copied there and TRAVEL is started inside it.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path

REFERENCE_DIR = Path(__file__).resolve().parents[2] / "reference"   # the repository's reference/


def travel_executable(commit: str) -> Path:
    """Path of the executable built by ``reference/build_travel.sh <commit>``."""
    exe = REFERENCE_DIR / "build" / commit / "src" / "travel"
    if not exe.is_file():
        raise FileNotFoundError(
            f"{exe} not found: run reference/build_travel.sh {commit}")
    return exe


@dataclass
class TravelRun:
    workdir: Path
    returncode: int
    seconds: float
    stdout: str
    outputs: dict[str, Path] = field(default_factory=dict)

    @property
    def beam_out(self) -> Path:
        return self.workdir / "BEAMT.DAT"


def run_travel(exe: Path | str, beam: Path | str, deck: Path | str,
               workdir: Path | str, extra_files=(), debug: bool = False,
               timeout: float | None = None, env: dict | None = None) -> TravelRun:
    """Run TRAVEL on ``beam`` with ``deck`` inside a fresh ``workdir``.

    The output beam is written to ``workdir/BEAMT.DAT``; every file TRAVEL
    creates is listed in ``TravelRun.outputs``. ``env`` adds environment
    variables, e.g. ``{"XTRAVEL_DUMP": "DECKONLY"}`` for an instrumented build.
    """
    exe, beam, deck, workdir = (Path(p).resolve() for p in (exe, beam, deck, workdir))
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    shutil.copy2(beam, workdir / "BEAM_IN.DAT")
    shutil.copy2(deck, workdir / "DECK.TXT")
    for f in extra_files:
        shutil.copy2(f, workdir / Path(f).name)
    before = {p.name for p in workdir.iterdir()}

    args = [str(exe)] + (["--debug"] if debug else []) + [
        "BEAM_IN.DAT", "DECK.TXT", "BEAMT.DAT"]
    t0 = time.perf_counter()
    proc = subprocess.run(args, cwd=workdir, stdin=subprocess.DEVNULL,
                          capture_output=True, text=True, timeout=timeout,
                          env={**os.environ, **(env or {})})
    seconds = time.perf_counter() - t0
    (workdir / "stdout.txt").write_text(proc.stdout + proc.stderr)
    outputs = {p.name: p for p in workdir.iterdir()
               if p.name not in before and p.name != "stdout.txt"}
    return TravelRun(workdir, proc.returncode, seconds,
                     proc.stdout + proc.stderr, outputs)


def fortran_deck_data(deck: Path | str, beam: Path | str, workdir: Path | str,
                      commit: str = "d452ecc+dump"):
    """The DATA array of ``deck`` as TRAVEL's own READDECK builds it.

    Uses a build with patch 0002 (``XTRAVEL_DUMP=DECKONLY``): TRAVEL reads the
    beam and the deck, writes DECKDATA.BIN and stops before tracking.
    """
    import numpy as np
    run = run_travel(travel_executable(commit), beam, deck, workdir,
                     env={"XTRAVEL_DUMP": "DECKONLY"}, timeout=120)
    f = Path(workdir) / "DECKDATA.BIN"
    if not f.exists():
        raise RuntimeError(f"TRAVEL did not dump the deck (rc={run.returncode}):\n"
                           + run.stdout[-2000:])
    raw = f.read_bytes()
    n = int(np.frombuffer(raw, "<i4", 1)[0])
    return np.frombuffer(raw, "<f8", n, 4).copy()


# ---- Tracking dumps (patch 0003, TRACKDUMP.BIN) ------------------------------------------

DUMP_KINDS = {0: "initial", 1: "after_card", 2: "before_sc", 3: "after_sc"}
DUMP_SCALARS = ("p0", "phi0", "rfphi", "wc", "freq", "mass", "charge", "time", "totlen")


@dataclass
class DumpRecord:
    """One beam snapshot written by ``XTRDUMP_BEAM`` (patch 0003)."""
    kind: int        # 0 initial beam, 1 after a card, 2 before an SC kick, 3 after an SC kick
    seq: int         # running number of the record in the file
    ncard: int       # card number (TRAVEL's NCARD; 0 for the initial beam)
    ntype: int       # card type of that card
    isc: int         # SC step within this card (1-based; 0 before the first)
    norays: int
    ngood: int
    scalars: dict    # DUMP_SCALARS -> float, TRAVEL's internal units
    cord: "np.ndarray"  # (norays, 9) float64 view into the memory-mapped file

    @property
    def kind_name(self) -> str:
        return DUMP_KINDS[self.kind]


def read_trackdump(path: Path | str) -> list[DumpRecord]:
    """Read TRACKDUMP.BIN. Coordinates are memory-mapped (read-only views), so a dump of
    many gigabytes costs no RAM until the arrays are used; ``.copy()`` what you keep."""
    import numpy as np
    mm = np.memmap(path, dtype=np.uint8, mode="r")
    if bytes(mm[:8]) != b"XTRDUMP1":
        raise ValueError(f"{path}: not an xtravel tracking dump")
    version, nscal, ncord = (int(v) for v in mm[8:20].view("<i4"))
    if version != 1 or nscal != len(DUMP_SCALARS) or ncord != 9:
        raise ValueError(f"{path}: unsupported dump layout {version=} {nscal=} {ncord=}")
    records, pos = [], 20
    while pos < mm.size:
        ints = mm[pos:pos + 28].view("<i4")
        kind, seq, ncard, ntype, isc, norays, ngood = (int(v) for v in ints)
        pos += 28
        sc = mm[pos:pos + 8 * nscal].view("<f8")
        pos += 8 * nscal
        nbytes = 8 * ncord * norays
        if pos + nbytes > mm.size:
            raise ValueError(f"{path}: truncated record {seq}")
        cord = mm[pos:pos + nbytes].view("<f8").reshape(norays, ncord)
        pos += nbytes
        records.append(DumpRecord(kind, seq, ncard, ntype, isc, norays, ngood,
                                  dict(zip(DUMP_SCALARS, (float(v) for v in sc))), cord))
    return records
