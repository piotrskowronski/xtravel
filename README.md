# xtravel

xSuite module with TRAVEL physics.

TRAVEL linac physics (RF acceleration with space charge) as an xsuite family package.

The ultimate goal is linac modelling with native xsuite elements only. xtravel reproduces TRAVEL to
numerical precision; it is the reference on the way there and an option for linac users who want
TRAVEL's numbers. Native xsuite is extended where linac physics is missing (opt-in, without changing
the behaviour used for PSB, PS, SPS, LHC, FCC), and must give results very close to xtravel even for
the most complex models and studies.

* `docs/00_PLAN.md` - implementation plan; `docs/decisions.md` - decision log
* `docs/journal.md` - dated work log; `docs/presentation_notes.md` - points for the developers' meeting
* `reference/` - build and run scripts for the Fortran TRAVEL reference
* `xtravel/` - the modelling code (elements, deck reader, lattice builder, native swaps): needs
  only xsuite; `xtravel/reference/` - the comparison with Fortran TRAVEL (running it, reading its
  dumps, the validation harness), never imported by the modelling code (M7, D44)

Install (no venv): `python3 -m pip install --user --no-build-isolation --no-deps -e .`

Throughout this file `python3` means a Python 3.11 to 3.14 interpreter. If the default `python3`
is older (RHEL 9 ships 3.9), use the versioned name, e.g. `python3.11`, in every command,
including `python3.11 -m pip`.

## Requirements

**System tools** (any OS package manager): C compiler (gcc), Fortran compiler (gfortran, for
the TRAVEL reference only), make, git, OpenMP runtime (libgomp), and the Python development
headers for the chosen interpreter.

**Python packages.** Install each one from the OS package manager if it provides it for the
chosen interpreter at the required version, otherwise with `python3 -m pip install --user`.
"-" means no minimum is declared, by xtravel or by the xsuite packages at the versions below.

| package | min version | needed by |
|---|---|---|
| python | 3.11 (< 3.15) | xtravel, xtrack, xsuite |
| numpy | 2.0 | all; madng-tpsa uses `numpy.atan2` (numpy >= 2.0) without declaring it |
| scipy | - (must be built for the numpy in use) | xobjects, xtrack, xfields; `xtravel.reference.rf_gap_reference` |
| pandas | 2.0 | xtrack |
| cffi | - | xobjects, madng-tpsa |
| setuptools | 77 | build of xtravel, xobjects, xtrack, xfields |
| setuptools-scm | 8 | build of xsuite |
| wheel | - | build of xdeps |
| Cython | - | build of xdeps |
| poetry-core | 2.2 | build of xcoll |
| meson | - | xcoll |
| lark | - | xdeps |
| ruamel.yaml | 0.17.31 | xcoll |
| pyyaml | - | xwakes |
| tqdm | - | xtrack |
| requests | - | xtrack |
| rich | - | madng-tpsa |
| madng-tpsa | 1.0.0 | xtrack |
| pip | 22 | editable install of xcoll |
| pytest | - | tests |
| pytest-mock | - | tests (xobjects, xtrack) |
| pytest-xdist | - | tests |
| h5py | - | tests (xfields) |
| matplotlib | - | xtravel validation reports (`xtravel.reference.compare.write_report`, `tools/`) |

The xsuite packages themselves, as pinned by xsuite v0.72.0 (2026-12-20): xobjects 0.8.0,
xdeps 0.11.2, xtrack 0.122.0, xpart 0.23.26, xfields 0.28.2, xcoll 0.13.3; also xwakes 0.2.13.
`docs/INSTALL_xsuite.md` has the notes from the original Fedora 44 install (optional extras,
OpenCL, smoke test).

## Setup

```sh
git clone git@github.com:piotrskowronski/xtravel ~/cern/xSuite/xtravel
git clone ssh://git@gitlab.cern.ch:7999/skowron/travel.git ~/cern/travel   # TRAVEL Fortran sources (reference)
python3 -m pip install --user --no-build-isolation --no-deps -e ~/cern/xSuite/xtravel
~/cern/xSuite/xtravel/reference/build_travel.sh d501fb6     # needs PATCHES=reference/patches/0001-*.patch to run
~/cern/xSuite/xtravel/reference/build_travel.sh d452ecc
```

## Bootstrap on a new machine

Paths assume `~/cern` on every machine; keep them, because docs and scripts use them.

1. **Requirements:** install everything in "Requirements" above (no venv).

2. **Repositories** (forks of xtrack, xfields, xsuite; upstream for the rest):

       mkdir -p ~/cern/xSuite && cd ~/cern/xSuite
       for r in xobjects xdeps xpart xwakes xcoll; do git clone https://github.com/xsuite/$r; done
       for r in xtrack xfields xsuite; do
           git clone git@github.com:piotrskowronski/$r
           git -C $r remote add upstream https://github.com/xsuite/$r
       done
       git clone git@github.com:piotrskowronski/xtravel
       for r in xobjects xdeps xpart xtrack xfields xwakes xcoll xsuite xtravel; do
           python3 -m pip install --user --no-build-isolation --no-deps -e $r
       done

   `--no-deps` keeps pip from replacing the packages installed in step 1;
   `--no-build-isolation` makes the builds use them.

   Never run Python from inside `~/cern/xSuite`: the folders shadow the installed packages.

3. **TRAVEL sources** (reference commits `d501fb6` and `d452ecc` (current; `3c720ad` was the earlier HEAD)):

       git clone ssh://git@gitlab.cern.ch:7999/skowron/travel.git ~/cern/travel

   The Fortran builds are not in git; rebuild them (gfortran, about 1 min each):

       cd ~/cern/xSuite/xtravel/reference
       P=$PWD/patches
       PATCHES=$P/0001-Output_mod-replace-MERGE-of-OPTIONAL-args.patch SUFFIX=+outfix ./build_travel.sh d501fb6
       ./build_travel.sh d452ecc
       PATCHES="$P/0002-xtravel-dump-deck-data.patch $P/0003-xtravel-dump-tracking.patch" SUFFIX=+dump ./build_travel.sh d452ecc

4. **Lattice models** (read-only): LINAC4 in `/box/Public/L4/Model_Repository_al_oct2012` (CERNBox;
   where it is synced to an external disk: `/mnt/boxext/Public/L4/...`; found by
   `xtravel.reference.repos.linac4_repository()`, override with `XTRAVEL_LINAC4_REPO`),
   LINAC3 in `~/cern/acc-models-linac3`.

5. **Check** (from any folder outside `~/cern/xSuite`; `python3.11` where `python3` is older):

       cd ~ && python3 -m pytest -q ~/cern/xSuite/xtravel/tests
       python3 ~/cern/xSuite/xtravel/tools/m0_reference_identity.py

   The second takes about 2 min and must report bit-identical particles. It writes
   `docs/validation/m0_reference_identity/report_<A>_vs_<B>_<host>.md` with sha256 fingerprints
   of the outputs: compare them with the reports from other machines to see whether this
   machine's compiler and libm give the same numbers.

## Continuing the work

Read in this order: the last entry of `docs/journal.md` (where we are, next step),
`docs/00_PLAN.md` (milestones), `docs/decisions.md`, `docs/travel_quirks.md`,
`docs/presentation_notes.md`. `CLAUDE.md` holds the working rules for Claude Code sessions.
End every session by updating the journal and pushing.
