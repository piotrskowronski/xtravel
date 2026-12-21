"""M3: LINAC4 core decks against TRAVEL (opt-in: XTRAVEL_M3=1; about 7 minutes and 3 GB of
scratch per section; needs the LINAC4 repository, see xtravel.repos)."""
import os
import shutil

import pytest

from xtravel.fortran import REFERENCE_DIR
from xtravel.repos import linac4_repository
from xtravel.validate import run_lattice_case

SECTIONS = [("4.DTL/DTL2015.txt", "CCDTL_in.dat"), ("5.CCDTL/CCDTL.txt", "PIMS_in.dat"),
            ("6.PIMS/PIMS.txt", "TL_in.dat")]


def _repo():
    try:
        return linac4_repository()
    except FileNotFoundError:
        return None


@pytest.mark.skipif(os.environ.get("XTRAVEL_M3") != "1", reason="opt-in: XTRAVEL_M3=1")
@pytest.mark.skipif(_repo() is None, reason="LINAC4 repository not available")
def test_linac4_core_chain():
    repo = _repo()
    tmp_path = REFERENCE_DIR.parent / "reference/runs/test_m3"    # not /tmp: 3 GB per section
    shutil.rmtree(tmp_path, ignore_errors=True)
    tmp_path.mkdir(parents=True)
    beam = repo / "4.DTL/DTL_IN.DAT"
    for i, (deck, outname) in enumerate(SECTIONS):
        wd = tmp_path / f"s{i}"
        r = run_lattice_case(repo / deck, beam, wd)
        assert r.passes(), (deck, r.cmp.max_ulp, r.text_mismatch[:3], r.line_max_ulp)
        beam = tmp_path / f"in{i}.dat"
        shutil.copy(wd / outname, beam)
        shutil.rmtree(wd)
    shutil.rmtree(tmp_path)
