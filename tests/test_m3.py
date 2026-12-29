"""M3: LINAC4 MEBT, core and transfer-line decks against TRAVEL (opt-in: XTRAVEL_M3=1; about 15
minutes and up to 3 GB of scratch per deck; needs the LINAC4 repository, see xtravel.reference.repos)."""
import os
import shutil

import pytest

from xtravel.reference.fortran import REFERENCE_DIR
from xtravel.reference.repos import linac4_repository
from xtravel.reference.validate import run_lattice_case

# deck, card-37 output, stored input (None: our previous section's output)
SECTIONS = [("3.chopper/chopperoff.txt", "DTL_in.dat", "3.chopper/MEBT_IN.DAT"),
            ("4.DTL/DTL2015.txt", "CCDTL_in.dat", "4.DTL/DTL_IN.DAT"),
            ("5.CCDTL/CCDTL.txt", "PIMS_in.dat", None), ("6.PIMS/PIMS.txt", "TL_in.dat", None)]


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
    beam = None
    for i, (deck, outname, stored) in enumerate(SECTIONS):
        beam = repo / stored if stored else beam
        wd = tmp_path / f"s{i}"
        r = run_lattice_case(repo / deck, beam, wd)
        assert r.passes(), (deck, r.cmp.max_ulp, r.text_mismatch[:3], r.line_max_ulp)
        beam = tmp_path / f"in{i}.dat"
        shutil.copy(wd / outname, beam)
        shutil.rmtree(wd)
    shutil.rmtree(tmp_path)


# transfer line: deck, input beam (the decks' Run.bat inputs)
TL = "7.TransferLine/"
TRANSFER_LINE = [(TL + "nominal2019/L4T.txt", TL + "nominal2019/LAYOUTDB_TLSTART.dat"),
                 (TL + "todump/L4T-L4Z.txt", TL + "todump/TL_IN.DAT")]


@pytest.mark.skipif(os.environ.get("XTRAVEL_M3") != "1", reason="opt-in: XTRAVEL_M3=1")
@pytest.mark.skipif(_repo() is None, reason="LINAC4 repository not available")
@pytest.mark.parametrize("deck,beam", TRANSFER_LINE)
def test_linac4_transfer_line(deck, beam):
    repo = _repo()
    wd = REFERENCE_DIR.parent / "reference/runs/test_m3_tl"
    shutil.rmtree(wd, ignore_errors=True)
    r = run_lattice_case(repo / deck, repo / beam, wd)
    assert r.passes(), (deck, r.cmp.max_ulp, r.text_mismatch[:3], r.line_max_ulp)
    shutil.rmtree(wd)


# LEBT: three solenoids as (r, z) field maps (card 46, the .mf2 files next to the deck), SC 8 mA
@pytest.mark.skipif(_repo() is None, reason="LINAC4 repository not available")
def test_linac4_lebt():
    repo = _repo()
    wd = REFERENCE_DIR.parent / "reference/runs/test_m3_lebt"
    shutil.rmtree(wd, ignore_errors=True)
    r = run_lattice_case(repo / "1.LEBT/lebt.txt", repo / "1.LEBT/oystein-8-11-11.dat", wd)
    assert r.passes(), (r.cmp.max_ulp, r.text_mismatch[:3], r.line_max_ulp)
    assert r.cmp.steps[-1].n_alive_test == 10239
    shutil.rmtree(wd)


# MEBT with the chopper on: 3D maps (cards 50 quadrupoles QuadChop.em3, 54 plates *.ef3); ~4 min
@pytest.mark.skipif(os.environ.get("XTRAVEL_M3") != "1", reason="opt-in: XTRAVEL_M3=1")
@pytest.mark.skipif(_repo() is None, reason="LINAC4 repository not available")
def test_linac4_chopper_on():
    repo = _repo()
    wd = REFERENCE_DIR.parent / "reference/runs/test_m3_chopon"
    shutil.rmtree(wd, ignore_errors=True)
    # chop_in.DAT (Run.bat) is the 2010 beam layout TRAVEL d452ecc cannot read; MEBT_IN.DAT holds
    # the same 92 841 particles
    r = run_lattice_case(repo / "3.chopper/chopperon.txt", repo / "3.chopper/MEBT_IN.DAT", wd)
    assert r.passes(), (r.cmp.max_ulp, r.text_mismatch[:3], r.line_max_ulp)
    shutil.rmtree(wd)
