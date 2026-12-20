# Working on xtravel (instructions for Claude Code)

Goal: TRAVEL linac physics (RF acceleration + space charge) in xsuite. First reproduce
Fortran TRAVEL to numerical precision with dedicated `*Trv` elements, then compare with
native xsuite elements and report to the xsuite and TRAVEL developers.

## Start of a session
1. `git pull` here; read the last entry of `docs/journal.md` and the milestone in `docs/00_PLAN.md`.
2. If `reference/build/` is missing, rebuild the Fortran reference (README, "Bootstrap").
3. `python3 -m pytest -q` must pass before you change anything.

## Rules
- Python packages: dnf, globally; `pip --user` only for packages not in Fedora. No venv.
- Never run Python with cwd inside `~/cern/xSuite` (package folders shadow the installs).
- Reproduce TRAVEL behaviour, including quirks; log each quirk in `docs/travel_quirks.md`.
- Every TRAVEL feature left out of scope goes into `docs/presentation_notes.md` (for the M5 talk).
- Every decision goes into `docs/decisions.md`; every work step into `docs/journal.md`.
- `~/cern/travel` is the user's tree: never build in it, never modify it; use `reference/build_travel.sh`.
- Commit and push xtravel freely. Do not push to the xtrack/xfields/xsuite forks or open
  upstream PRs without asking.
- Licence is Apache-2.0 (D11). Use only the author name "Piotr Skowronski", no email.
- Parked question for the user: LINAC3 IH tanks and the ITL input beam. Ask only when M3 reaches LINAC3.

## End of a session
Add a journal entry ("done / state / next step"), commit, push.
