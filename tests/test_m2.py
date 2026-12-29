"""M2: the simple MeV proton lattice against TRAVEL (see tools/m2_lattice.py): every snapshot
0 ULP, the xt.Line end beam bit-identical, moments identical and equal to TRAVEL's AvgOut/RMSOut."""
import shutil
from pathlib import Path

import numpy as np
import pytest

from m2_cases import CASES
from xtravel import stats
from xtravel.beams import proton_beam
from xtravel.reference.fortran import travel_executable
from xtravel.io import read_dat, write_dat
from xtravel.reference.validate import run_m2_case, write_deck

DTL_BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"


def _have():
    try:
        travel_executable("d452ecc+dump")
    except FileNotFoundError:
        return False
    return DTL_BEAM.exists()


@pytest.fixture(scope="module")
def proton_file(tmp_path_factory):
    f = tmp_path_factory.mktemp("m2") / "proton.DAT"
    write_dat(f, proton_beam(read_dat(DTL_BEAM)))
    return f


@pytest.mark.skipif(not _have(), reason="TRAVEL d452ecc+dump or DTL beam missing")
@pytest.mark.parametrize("case", list(CASES))
def test_m2_lattice(case, proton_file, tmp_path):
    desc, body = CASES[case]
    r = run_m2_case(write_deck(tmp_path / "deck.txt", body, desc), proton_file, tmp_path / "run")
    shutil.rmtree(tmp_path / "run")
    assert r.passes(), (r.cmp.max_ulp, r.cmp.max_scalar_ulp, r.line_max_ulp, r.moments_max_ulp,
                        r.text_rows, r.text_mismatch[:5])


def test_ellipse_matches_textbook():
    rng = np.random.default_rng(1)
    x = rng.normal(size=1000)
    y = 0.3 * x + rng.normal(size=1000)
    c = np.cov(x, y, bias=True)
    assert stats.ellipse(x, y) == pytest.approx(np.sqrt(np.linalg.det(c)), rel=1e-12)


def test_proton_beam():
    if not DTL_BEAM.exists():
        pytest.skip("DTL beam missing")
    b = proton_beam(read_dat(DTL_BEAM))
    assert b.charge == 1.0 and (b.cord[:, 7] == 1.0).all() and (b.cord[:, 8] == b.mass).all()
