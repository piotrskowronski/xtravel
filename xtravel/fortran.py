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

REFERENCE_DIR = Path(__file__).resolve().parent.parent / "reference"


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
