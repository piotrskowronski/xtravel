from pathlib import Path

import numpy as np
import pytest

from xtravel.io import TravelBeam, read_dat, write_dat

DTL_IN = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"


def test_roundtrip_synthetic(tmp_path):
    rng = np.random.default_rng(1)
    cord = rng.normal(size=(17, 9))
    cord[:, 6] = 0
    cord[3, 6] = 5.0
    b = TravelBeam(0.075, 0.1, 352.21e6, 0.939, -1.0, cord, date="01/01/2026", time="12:00")
    write_dat(tmp_path / "b.dat", b)
    r = read_dat(tmp_path / "b.dat")
    assert r.same_data(b) and (r.date, r.time) == (b.date, b.time)
    write_dat(tmp_path / "alive.dat", b, write_dead=False)
    assert read_dat(tmp_path / "alive.dat").n == 16


@pytest.mark.skipif(not DTL_IN.exists(), reason="DTL test beam not available")
def test_roundtrip_bytes_real_file(tmp_path):
    b = read_dat(DTL_IN)
    assert b.n == 89204 and b.real_dtype == "<f8"
    write_dat(tmp_path / "x.dat", b)
    assert (tmp_path / "x.dat").read_bytes() == DTL_IN.read_bytes()
