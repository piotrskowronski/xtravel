# Proposal: a native RF gap for xsuite (`RFGap`)

*Status: bootstrap done (2026-12-22), physics to be implemented. Decision D28; goal D27.
Prototype: `xtravel/beam_elements/rf_gap.py`, `elements_src/rf_gap.h`; tests: `tests/test_rf_gap.py`.*

## Why

Linacs need the RF gap's transverse physics: the energy gain depends on the radius, and the gap
(de)focuses the beam (RF defocusing is part of the transverse focusing of every DTL, CCDTL and PIMS
period of LINAC4). `xt.Cavity` gives a longitudinal kick only (`q V sin(phase - 2 pi f tau)`), even in
its thick models, and `xt.RFMultipole` cannot supply the missing part: the gap's focusing is axially
symmetric (dx' proportional to -x and dy' to -y with the same sign), which no normal or skew multipole
gives. TRAVEL's model of the gap (`Cavity.f90`, ported as `CavityTrv`) is the reference.

## Rules (D27)

* New element, opt-in physics: with the new fields at their defaults `RFGap` tracks exactly as
  `xt.Cavity` (bit for bit, `tests/test_rf_gap.py`). `xt.Cavity` itself is not touched, so nothing
  changes for PSB, PS, SPS, LHC, FCC.
* xsuite's conventions: canonical variables (px = P_x/P0, zeta, delta, ptau), xtrack's constants, the
  phase convention of `xt.Cavity` (energy kick `q V sin(phase + 2 pi lag/360 - 2 pi f zeta/(beta0 c))`).
  No TRAVEL constants or quirks (Q24: K with gamma).

## Stage 1 - bootstrap (done)

Same fields as `xt.Cavity` (`length, voltage, frequency, lag, phase, harmonic, lag_taper, phase_taper,
absolute_time, num_kicks, model, integrator`), same kernel call (`track_rf_particles` with the
arguments of `Cavity_track_local_particle`), same Python behaviour (frequency/harmonic exclusivity,
deprecated `lag`, standalone tracking refused with a harmonic). Bit-identical to `xt.Cavity` over:
thin, thick with every model, lag and phase, absolute time, harmonic in a line, backtracking, ions
(charge_ratio, chi), lost particles, `to_dict`/`from_dict` (11 tests).

## Stage 2 - gap physics (opt-in fields)

Thin gap (length 0; a thick gap = drifts around a thin gap, or the existing body integrator with the
gap kick as its kick). New fields, defaults reproduce `xt.Cavity`:

| field | default | meaning |
|---|---|---|
| `radial_model` | 0 | 0: none (`xt.Cavity`); 1: Panofsky thin gap: energy gain and transverse kick with I0, I1 |
| `transit_time_factor` | 1 | T multiplying the voltage (TRAVEL's card gives V T already: 1) |
| `update_p0c` | 0 | 1: after the kick, p0c is increased by the energy gain of the reference particle (zeta = 0, on axis), as TRAVEL's synchronous particle; replaces a hand-set `ReferenceEnergyIncrease` (N3) |

Physics of `radial_model = 1`, per particle (q its charge, beta, gamma before the gap):

* K = 2 pi f / (beta_s gamma_s c), with the reference values (TRAVEL: 2 pi f / (beta0 c), Q24);
* energy gain dW = q V T I0(K r) sin(phase - 2 pi f tau) (the `xt.Cavity` phase convention);
* transverse kick at the mid-gap velocity (beta_m, gamma_m from W + dW/2): d(P_r)/P0 proportional to
  - q V T sin(...) K I1(K r)/(K r) r (1 - beta_m beta_s) / beta_m, as TRAVEL's `DEL` (constants to be
  derived in xsuite's normalisation and checked against `CavityTrv`);
* x', y' change by the momentum change automatically (px, py are normalised to P0);
* particle lost if its kinetic energy becomes <= 0.

Translation of a TRAVEL card 22 (in the native frame): voltage = VOLT, frequency = HARM FREQ,
phase from TRAVEL's `ALPHA` (TRAVEL's gain is `cos(ALPHA)` with ALPHA = HARM phi + RFPHI; xsuite's is
`sin(phase - 2 pi f tau)`; since cos(a) = sin(a + pi/2), phase = RFPHI + pi/2 up to the sign
convention between TRAVEL's phase delay phi and xsuite's tau, to be fixed and tested in stage 2), the
reference RF phase RFPHI from a reference-particle run or from `update_p0c` and the phase bookkeeping
of card 21 (N3).

## Validation

1. Bootstrap: bit-identical to `xt.Cavity` with defaults (done; kept forever).
2. Single gap against `CavityTrv` (native frame through `ToNativeTrv`): with `radial_model = 1` and
   K without gamma (a test-only switch) the two must agree to rounding (~1e-15 relative); with gamma the
   difference must equal Q24's analytic estimate.
3. LINAC4 chain: `CavityTrv` swapped for `RFGap` with the native drift and quadrupole (M4.2, M4.3):
   moments within the agreement level set for the study (target: <= 1e-5, as drift and quadrupole).
4. Ablation, to quantify what `xt.Cavity` lacks (for the xsuite developers): `CavityTrv` with the radial
   dependence and the RF focusing switched off, on the LINAC4 chain.

## Open questions (presentation)

* Should some of the gap physics become the default (see `presentation_notes.md`)?
* Thick gaps and field maps (cards 40-59, N8) later; `transit_time_factor` as a function of beta?
* Placement in xtrack: `xtrack/beam_elements/rf_gap.py`, kernel next to `track_rf.h`; slicing
  (`_thin_slice_class`) not needed for a thin gap.
