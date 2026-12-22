# Working on xtravel (instructions for Claude Code)

Goal: TRAVEL linac physics (RF acceleration + space charge) in xsuite. First reproduce
Fortran TRAVEL to numerical precision with dedicated `*Trv` elements, then compare with
native xsuite elements and report to the xsuite and TRAVEL developers.

**Ultimate goal (D27): linac modelling with native xsuite elements only.** xtravel is a middle step
(the validated reference) and an option for linac users who want TRAVEL's numbers. xtravel and
native xsuite must give very close results even for the most complex models and studies, with every
remaining difference quantified and explained. xsuite core (xtrack, xfields) may be changed where
linac physics needs it, but never the current behaviour used for the high-energy machines (PSB, PS,
SPS, LHC, FCC): new physics is opt-in, defaults and existing results stay unchanged.

## Start of a session
1. `git pull` here; read the last entry of `docs/journal.md` and the milestone in `docs/00_PLAN.md`.
2. If `reference/build/` is missing, rebuild the Fortran reference (README, "Bootstrap").
3. `cd ~ && python3.11 -m pytest -q ~/cern/xSuite/xtravel/tests` must pass before you change anything.

## Rules
- Python packages (list and minimum versions: README, "Requirements"): OS package manager,
  globally; `pip --user` only for packages the OS does not provide at the required version
  for the chosen interpreter. No venv. Python must be 3.11-3.14: where the default `python3`
  is older (RHEL 9: 3.9), use `python3.11` in every command.
- Never run Python with cwd inside `~/cern/xSuite` (package folders shadow the installs).
- Reproduce TRAVEL behaviour, including quirks; log each quirk in `docs/travel_quirks.md`.
- Every TRAVEL feature left out of scope, and every finding worth presenting (e.g. numerical
  sensitivity such as the 1-ULP study), goes into `docs/presentation_notes.md` (for the talks).
- `docs/element_map.md` maps every TRAVEL element to xtravel and xsuite (one section per element:
  differences, LINAC4 effect, how to make native xsuite equivalent); update the element's section, and
  the "Native xsuite equivalent" section of its `docs/physics` file, with every port and every M4 swap
  (expected -> measured).
- Every decision goes into `docs/decisions.md`; every work step into `docs/journal.md`.
- `~/cern/travel` is the user's tree: never build in it; modify it only when the user asks (they asked
  for the Q22 fix in `src/Bending.f90`, committed by them as `9338fc6`); use `reference/build_travel.sh`
  (a working tree builds from `git stash create`).
- Commit and push xtravel freely. Do not push to the xtrack/xfields/xsuite forks or open
  upstream PRs without asking.
- Changes to xtrack/xfields (D27): opt-in only (new elements, or new fields whose default reproduces
  today's behaviour bit for bit); run the existing xtrack/xfields tests before proposing them; no
  TRAVEL constants or quirks in the core (D1). Prototype in xtravel in xsuite's conventions first.
- Plain ASCII only in Markdown files and in source code, comments included (write ^2, x', deg, mu;
  checked by `tests/test_ascii.py`).
- Licence is Apache-2.0 (D11). Use only the author name "Piotr Skowronski", no email.
- LINAC3 IH tanks and ITL input beam: asked by the user to the expert (2026-12-22); reply expected in
  January 2027. Do not start LINAC3 ITM until it arrives.
- TRAVEL fixes: present the quirks first; open a TRAVEL fork and merge requests only if the TRAVEL
  code owners say they want them. Until then do not push anything to TRAVEL repositories.

## End of a session
Add a journal entry ("done / state / next step"), commit, push.
