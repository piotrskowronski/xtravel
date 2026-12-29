"""M7 (D44): the modelling code runs without the reference subpackage (no gfortran, no TRAVEL
tree): a copy of the package without ``xtravel/reference`` and the old-path aliases imports,
builds a line from a deck, swaps in native elements and tracks, in a fresh interpreter."""
import shutil
import subprocess
import sys
from pathlib import Path

import xtravel

ALIASES = ("fortran", "compare", "validate", "rf_gap_reference", "repos")

SCRIPT = r'''
import sys
import numpy as np
import xtravel
assert xtravel.__file__.startswith(sys.argv[1]), xtravel.__file__
from xtravel.deck import read_deck
from xtravel.io import TravelBeam
from xtravel.coords import particles_from_beam
from xtravel.lattice import line_from_deck, track_cards, elements_from_deck
from xtravel.native import swap_line
rng = np.random.default_rng(0)
n = 200
cord = np.zeros((n, 9))
cord[:, :6] = rng.normal(0, [1e-3, 1e-3, 1e-3, 1e-3, 0.1, 1e-3], (n, 6))
cord[:, 7], cord[:, 8] = 1.0, 0.93827203
beam = TravelBeam(p0=0.0751, phi0=0.0, freq=352.2e6, mass=0.93827203, charge=1.0, cord=cord)
deck = read_deck(sys.argv[2])
snaps = track_cards(elements_from_deck(deck, beam), particles_from_beam(beam), beam)
assert len(snaps) > 3
line, _ = line_from_deck(deck, beam)
native = swap_line(line, drift="exact", quad="mat-kick-mat")
p = particles_from_beam(beam)
native.track(p)
assert np.isfinite(p.x[p.state > 0]).all() and (p.state > 0).sum() > 150
assert not any(m.startswith("xtravel.reference") for m in sys.modules)
print("OK")
'''


def test_core_without_reference(tmp_path):
    src = Path(xtravel.__file__).parent
    dst = tmp_path / "pkg" / "xtravel"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("reference", "__pycache__",
                                                            *(f"{m}.py" for m in ALIASES)))
    deck = tmp_path / "deck.txt"
    deck.write_text('23 2;\n3 0.2 "d1";\n5 0.1 0.02 0.01 0 0 0 0 "q";\n3 0.2 "d2";\n'
                    '21 1;\n3 0.1 "d3";\n')
    run = subprocess.run([sys.executable, "-c", SCRIPT, str(dst), str(deck)],
                         cwd=tmp_path, capture_output=True, text=True, timeout=1200,
                         env={**__import__("os").environ, "PYTHONPATH": str(tmp_path / "pkg")})
    assert run.returncode == 0 and "OK" in run.stdout, run.stdout[-2000:] + run.stderr[-3000:]
