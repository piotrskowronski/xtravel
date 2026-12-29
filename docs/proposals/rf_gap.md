# Proposal: a native RF gap for xsuite (`RFGap`)

*Status (2026-12-22): stage 1 (bootstrap) and stage 2 (thin-gap physics) implemented and tested;
LINAC4 chain swap in `validation/m4_4_gap/`. Decision D28; goal D27. Prototype:
`xtravel/beam_elements/rf_gap.py`, `elements_src/rf_gap.h`; independent NumPy model
`xtravel/reference/rf_gap_reference.py`; tests: `tests/test_rf_gap.py` (22).*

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

## Stage 2 - gap physics (opt-in fields; implemented 2026-12-22)

Thin gap only: the Python class refuses `length != 0` with gap physics (a thick gap = drifts around a
thin gap; the kernel kills particles with state -61 if the length is changed afterwards). New fields,
defaults reproduce `xt.Cavity`:

| field | default | meaning |
|---|---|---|
| `radial_model` | 0 | 0: none (`xt.Cavity`); 1: Panofsky thin gap: energy gain and transverse kick with I0, I1 |
| `transit_time_factor` | 1 | T multiplying the voltage (TRAVEL's card gives V T already: 1) |
| `update_p0c` | 0 | 1: after the kick, p0c is increased by the energy gain of the reference particle (zeta = 0, on axis), as TRAVEL's synchronous particle; replaces a hand-set `ReferenceEnergyIncrease` (N3) |

Physics of `radial_model = 1`, per particle (as implemented; q = |q0| charge_ratio, as `xt.Cavity`):

* psi = phase0 + lag (deg) + phase - 2 pi f tau / c, tau = zeta / beta0 (exactly `xt.Cavity`'s
  expression, absolute time and tapers included);
* K = 2 pi f / (beta0 gamma0 c) with the reference values before the gap (TRAVEL omits gamma0: Q24);
  k = 2 pi f / (beta0 c) (the 1/(beta lambda) of the cell, as TRAVEL's E0T);
* energy gain dE = q V T I0(K r) sin(psi), applied with `LocalParticle_add_to_energy(.., pz_only=1)`
  (P_x, P_y kept, as in TRAVEL and `xt.Cavity`);
* transverse kick dP_x c = q V T k cos(psi) [I1(K r)/(K r)] (1 - beta_m beta0)/beta_m x (same for y),
  beta_m the particle's velocity at mid-gap (W + dE/2), i.e. TRAVEL's `DEL` with cos(alpha) ->
  sin(psi); in xtrack's normalisation dpx = |q0| chi V T k cos(psi) [..] x / p0c. At small r it is
  Wangler's Delta(gamma beta x') = -pi q V T sin(phi) x / (m c^2 beta^2 gamma^2 lambda);
* I0 and I1(z)/z by their power series summed to convergence (TRAVEL truncates at a^3 and a^2);
* lost (state -60) if the kinetic energy becomes <= 0; backtracking with gap physics: state -32;
  `XS_FLAG_KILL_CAVITY_KICK` (twiss) switches the whole gap kick off.

`update_p0c = 1`: the reference particle (zeta = 0, on axis, charge q0, mass mass0) gains
|q0| V T sin(phase0 + lag + phase); `LocalParticle_update_p0c` then rescales delta, px, py and zeta
(tau = zeta/beta0 kept, so TRAVEL's phase is unchanged). Kinetic energies are computed without the
cancellation of E - m at low energy (p0c^2/(E0 + m0)).

Translation of a TRAVEL card 22 (checked in stage 2): in the native frame tau = -phi / (2 pi FREQ),
so psi = phase + HARM phi and **phase = ALPHA + pi/2** (ALPHA = DPHI, or RFPHI with card 21),
**frequency = HARM FREQ**, **voltage = VOLT** in the energy unit of p0c (GV inside xtravel's swapped
lines, which keep GeV). `xtravel.native.NativeGap` does this with TRAVEL's own synchronous phase.

## Validation

1. Bootstrap: bit-identical to `xt.Cavity` with defaults (done; kept forever).
2. Single gap (done): `RFGap` = the independent NumPy model `xtravel/reference/rf_gap_reference.py` (physical
   momenta, SciPy Bessel functions) to rounding (px 1e-14 relative; delta within xtrack's own
   `add_to_energy` rounding, 3.5e-14 at 3 MeV); the model with TRAVEL's approximations (K without
   gamma, truncated series) = `CavityTrv` to rounding (x' 2e-15, dp 4e-14, P0 1e-14). No TRAVEL switch
   in the C kernel (D1): the TRAVEL link is made by the model. With gamma the difference is
   energy-independent, as (pi r/lambda)^2 predicts (`validation/m4_4_gap/`).
3. LINAC4 chain (`tools/m4_gap.py`, `validation/m4_4_gap/`): `CavityTrv` -> `NativeGap` (RFGap with
   TRAVEL's synchronous phase and `update_p0c`), alone; then with the native drift and quadrupole.
4. What `xt.Cavity` lacks: the same swap with `radial_model = 0` (variant `gap_cavity`) instead of
   switches in `CavityTrv`.

## Open questions (presentation)

* Should some of the gap physics become the default (see `presentation_notes.md`)?
* Thick gaps and field maps (cards 40-59, N8) later; `transit_time_factor` as a function of beta?
* Placement in xtrack: `xtrack/beam_elements/rf_gap.py`, kernel next to `track_rf.h`; slicing
  (`_thin_slice_class`) not needed for a thin gap.
