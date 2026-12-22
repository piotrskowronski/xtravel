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


# ---- text beams (TXTWRITE / TXTREAD; M6) ----------------------------------------------------

def test_read_txt_matches_dat_of_the_same_beam(tmp_path):
    """Path Manager's example beam (EOS HadronLinacs, Travel/Tools/BeamConversion/Example), first
    200 particles, as text (Lahey D exponents) and as .DAT."""
    import numpy as np
    from xtravel.io import read_dat, read_txt
    data = Path(__file__).parent / "data/pathmanager_example"
    t, d = read_txt(data / "ExampleBeam_200.txt"), read_dat(data / "ExampleBeam_200.DAT")
    assert (t.p0, t.phi0, t.freq, t.mass, t.charge) == (d.p0, d.phi0, d.freq, d.mass, d.charge)
    assert t.cord.shape == (200, 9)
    assert np.max(np.abs(t.cord - d.cord) / np.maximum(np.abs(d.cord), 1e-300)) < 3e-16
    # variant without the title and FLNB lines
    lines = (data / "ExampleBeam_200.txt").read_text(encoding="latin-1").splitlines()
    (tmp_path / "nohead.txt").write_text("\n".join(lines[2:]) + "\n", encoding="latin-1")
    h = read_txt(tmp_path / "nohead.txt")
    assert np.array_equal(h.cord, t.cord) and h.p0 == t.p0


def test_write_txt_round_trip(tmp_path):
    import dataclasses
    import numpy as np
    from xtravel.io import read_dat, read_txt, write_txt
    d = read_dat(Path(__file__).parent / "data/pathmanager_example/ExampleBeam_200.DAT")
    rng = np.random.default_rng(0)
    cord = d.cord.copy()
    cord[:, :6] *= 1.0 + rng.normal(0, 1e-3, (len(cord), 6))     # full-precision values
    cord[::5, 6] = 7                                              # some lost
    b = dataclasses.replace(d, cord=cord)
    write_txt(tmp_path / "all.txt", b, write_dead=True)
    write_txt(tmp_path / "alive.txt", b)
    r_all, r_alive = read_txt(tmp_path / "all.txt"), read_txt(tmp_path / "alive.txt")
    assert r_all.p0 == b.p0 and r_all.mass == b.mass
    rel = np.abs(r_all.cord - cord) / np.maximum(np.abs(cord), 1e-300)
    assert np.max(rel[cord != 0]) < 1e-14                         # 15 significant digits
    assert len(r_alive.cord) == int((cord[:, 6] == 0).sum())
