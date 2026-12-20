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
~/cern/xSuite/xtravel/reference/build_travel.sh d452ecc
```

The xsuite packages are installed as described in `docs/INSTALL_xsuite.md` (copy of `~/cern/xSuite/INSTALL.md`).

## Bootstrap on a new machine

Paths assume `~/cern` on every machine; keep them, because docs and scripts use them.

1. **System packages** (Fedora/RHEL, global install, no venv). The full list with reasons is in
   `docs/INSTALL_xsuite.md` (copy of `~/cern/xSuite/INSTALL.md`); the short version:

       sudo dnf install gcc gcc-gfortran make git python3-devel python3-pip \
           python3-numpy python3-scipy python3-pandas python3-pytest \
           python3-Cython python3-wheel python3-lark python3-ruamel-yaml \
           python3-poetry-core meson python3-setuptools_scm python3-rich \
           python3-pytest-mock python3-pytest-xdist python3-h5py

2. **Repositories** (forks of xtrack, xfields, xsuite; upstream for the rest):

       mkdir -p ~/cern/xSuite && cd ~/cern/xSuite
       for r in xobjects xdeps xpart xwakes xcoll; do git clone https://github.com/xsuite/$r; done
       for r in xtrack xfields xsuite; do
           git clone git@github.com:piotrskowronski/$r
           git -C $r remote add upstream https://github.com/xsuite/$r
       done
       git clone git@github.com:piotrskowronski/xtravel
       pip3 install --user --no-deps madng-tpsa
       for r in xobjects xdeps xpart xtrack xfields xwakes xcoll xsuite xtravel; do
           pip3 install --user --no-build-isolation --no-deps -e $r
       done

   Never run Python from inside `~/cern/xSuite`: the folders shadow the installed packages.

3. **TRAVEL sources** (reference commits `d501fb6` and `d452ecc` (current; `3c720ad` was the earlier HEAD)):

       git clone ssh://git@gitlab.cern.ch:7999/skowron/travel.git ~/cern/travel

   The Fortran builds are not in git; rebuild them (gfortran, about 1 min each):

       cd ~/cern/xSuite/xtravel/reference
       P=$PWD/patches
       PATCHES=$P/0001-Output_mod-replace-MERGE-of-OPTIONAL-args.patch SUFFIX=+outfix ./build_travel.sh d501fb6
       ./build_travel.sh d452ecc
       PATCHES=$P/0002-xtravel-dump-deck-data.patch SUFFIX=+dump ./build_travel.sh d452ecc

4. **Lattice models** (read-only): LINAC4 in `/box/Public/L4/Repository_al_oct2012`,
   LINAC3 in `~/cern/acc-models-linac3`.

5. **Check:** `cd ~/cern/xSuite/xtravel && python3 -m pytest -q`; optionally
   `python3 tools/m0_reference_identity.py` (about 2 min; must report bit-identical particles).

## Continuing the work

Read in this order: the last entry of `docs/journal.md` (where we are, next step),
`docs/00_PLAN.md` (milestones), `docs/decisions.md`, `docs/travel_quirks.md`,
`docs/presentation_notes.md`. `CLAUDE.md` holds the working rules for Claude Code sessions.
End every session by updating the journal and pushing.
