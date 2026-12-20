# xtravel

xSuite module with TRAVEL physics.

TRAVEL linac physics (RF acceleration with space charge) as an xsuite family package.

* `docs/00_PLAN.md` — implementation plan; `docs/decisions.md` — decision log
* `docs/journal.md` — dated work log; `docs/presentation_notes.md` — points for the developers' meeting
* `reference/` — build and run scripts for the Fortran TRAVEL reference

Install (system Python, no venv): `pip install --user --no-build-isolation --no-deps -e .`

## Setup

```sh
git clone git@github.com:piotrskowronski/xtravel ~/cern/xSuite/xtravel
git clone ssh://git@gitlab.cern.ch:7999/skowron/travel.git ~/cern/travel   # TRAVEL Fortran sources (reference)
pip3 install --user --no-build-isolation --no-deps -e ~/cern/xSuite/xtravel
~/cern/xSuite/xtravel/reference/build_travel.sh d501fb6     # needs PATCHES=reference/patches/0001-*.patch to run
~/cern/xSuite/xtravel/reference/build_travel.sh 3c720ad
```

The xsuite packages are installed as described in `~/cern/xSuite/INSTALL.md`.
