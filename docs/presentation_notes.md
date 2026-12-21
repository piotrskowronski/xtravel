# Points to raise with TRAVEL users and developers and the xsuite developers

*Kept up to date during the project; every item must appear in the M5 presentation.*

## Features of TRAVEL left out of the port (scope exclusions)

The port leaves these out because no LINAC4 or LINAC3 deck in the repositories uses them. We need
the users to confirm that they don't need them, today or for future studies.

| # | Feature | TRAVEL code | Evidence it is unused | Question for users / developers |
|---|---|---|---|---|
| X1 | **Coulomb-law space charge** (point-to-point, card 24 with a negative current) | `CLASCH` in `Spacecharges_mod.f90` | All 22 LINAC4 decks and both LINAC3 decks with SC use a positive current, i.e. rings of charge (`linac4_inventory.md`, `linac3_inventory.md`) | Is it used anywhere, for example in benchmark or LEBT studies? Should xsuite offer it? |
| X2 | **Quadrupole fringe fields** (card 5 entry/exit flags, parameters 4-7) | `QUADFRINGE` (`QuadFringe.f90`) | Flags are 0 on every quadrupole in the LINAC4 DTL/CCDTL/PIMS decks and in both LINAC3 decks | Are hard-edge quadrupoles good enough for the linac quads? Are fringes needed in the transfer lines? |
| X3 | **Colton quadrupole model with third-order aberrations** (card 25) | `QUADC` in `Quadrupole.f90` | Card 25 is in no deck. Also, `QUADRUPOLE` sets `COLTON = .FALSE.` on entry (`Quadrupole.f90:34`), so `QUADC` **can never run**: it is dead code. | Is this intended, or a TRAVEL bug? |
| X4 | Field-map tracking (cards 40-69) | `EB2DMap.f90`, `EB3DMap.f90`, ... | Used only in LINAC4 LEBT (card 46), LINAC4 chopper on (cards 50, 54) and LINAC3 ITL (card 46) | Deferred, not dropped: is it needed for the first version? |
| X5 | RFQ | not TRAVEL (PARMTEQ) | both machines | Out of scope; should the RFQ output beam be the start of every comparison? |
| X6 | Filter (82), cards 90/91, acceptance (70), reference output (32) | `Filter.f90`, ... | commissioning, optics studies and diagnostics only | Diagnostics: port only on request |

## Other points

* **TRAVEL version.** The port is validated against our Linux build of `d501fb6` (labelled 4.08),
  which is *not* the production version. The production version still has bugs that break
  compilation and running on Linux, and the stored reference runs used the Windows executables
  `Travel` and `TravelDNoll`. State this in the talk, and propose that the Linux fixes go back to
  the TRAVEL developers.
* **LINAC3 ITM space charge** has the DC-beam flag set right after the RFQ (`linac3_inventory.md`).
* **LINAC3 IH tanks** are not in `acc-models-linac3`.
* TRAVEL quirks found while porting are listed in `travel_quirks.md` (started in M0).
