# LINAC3 model: card inventory

*2026-12-20, source: `/home/skowron/cern/acc-models-linac3` (clone of
`gitlab.cern.ch/acc-models/acc-models-linac3`, HEAD `b913053`)*

## What the repository contains

The repository covers only **the two low-energy transport lines**. The accelerating IH tanks and
everything downstream of them are **not** in it.

| Section | Deck | Input beam | Executable (`*.bat`) | Content |
|---|---|---|---|---|
| ITL: ion source -> RFQ | `sections/ITL/ITL_op_100mm_einzel.in` (all charge states), `ITL29+/ITL_op_100mm_einzel_q29.in` (29+ only, adds a card 82 filter) | `beam_at_0.4137m_shuffled.dat`, **not in the repository** | `TravelDNoll` | solenoids as 2D field maps (card 46, `SOL3cut*.mf2`), a spectrometer with 2 bends (card 4, card 17 second order), a slit (card 6), 6 quadrupoles, multi-charge-state Pb beam, SC 4.69 mA |
| ITM: RFQ -> IH | `sections/ITM/mebt29.in` | `RFQ_out29.dat` (present; Pb29+ from the RFQ code) | `Travel` | 4 quadrupoles, a buncher as 4 thin gaps (card 22: 0.02315 MV, -90 deg), card 20 (90 deg rotation), card 7 (shift), SC 0.2 mA |

Both sections ship the outputs of the original runs: beam files (`.DAT`/`.DST`), `PATHAVG.XLS`, `PATHRMS.XLS`, and the `*.MSG0x.TXT`
beam dumps at the profile monitors.

## Cards

| Card | Meaning | ITL | ITM | Status in plan |
|---|---|---|---|---|
| 3, 5, 13, 15, 23, 24, 33, 34, 37-39 | M1 set + outputs | yes | yes | M1 |
| 22 | buncher gap | | yes (4) | M1 |
| 7 | shift | yes | yes | new (also LINAC4 TL) |
| 20 | beam rotation | yes | yes | new (also LINAC4 MEBT) |
| 4, 17 | bending, second-order flag | yes | | new (also LINAC4 TL) |
| 6 | slit | yes | | **new** |
| 82 | filter (charge-state selection) | 29+ deck | | new |
| 46 | 2D field map (solenoids) | yes (2) | | field maps (also LINAC4 LEBT) |

* Quadrupole fringe fields: not used in any deck.
* Space charge: positive current in both decks, so **rings of charge**. No Coulomb-law SC.
* **ITM card 24** reads `24 0.2 0 0 0 0 5 0 0 1`. With `RdDeck` this means 0.2 mA, mesh 10 x 20
  (defaults), 5 adjacent bunches **and the DC-beam flag set**, which switches off longitudinal
  SC forces. That is odd for a bunched beam after the RFQ -> to be checked with the model owner.

## Consequences for the plan

1. **ITM is a good first LINAC3 target.** It has no field maps, and its input beam is available.
   Beyond M1 it needs only cards 7 and 20, which LINAC4 also needs. It exercises heavy ions
   (Pb29+, A = 208): per-particle mass and charge, a low beta and low current.
2. **ITL** needs field maps (card 46), bends, a slit and multi-charge-state handling, and its
   input beam is missing.
3. **The IH tanks**, where LINAC3 actually accelerates, are not in this repository. Is there a
   TRAVEL model of them, or are they simulated with another code?
