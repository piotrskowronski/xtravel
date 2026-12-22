// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// RFGap: native xsuite RF gap, prototype for xtrack (D27, D28, docs/proposals/rf_gap.md).
//
// With radial_model = 0 and update_p0c = 0 (the defaults) the element calls xtrack's
// track_rf_particles with exactly the arguments of Cavity_track_local_particle, so it tracks
// bit for bit as xt.Cavity (tests/test_rf_gap.py).
//
// radial_model = 1: thin gap (length 0) with the Panofsky field of an axially symmetric gap,
// in xtrack's conventions (eV, px = P_x/P0 per unit mass, the phase of xt.Cavity):
//   psi = phase0 + DEG2RAD lag + phase - 2 pi f tau / c,  tau = zeta / beta0
//   K   = 2 pi f / (beta0 gamma0 c)       (reference beta0, gamma0 before the gap)
//   dE  = |q0| charge_ratio V T I0(K r) sin(psi)
//   dpx = |q0| chi V T k cos(psi) [I1(K r)/(K r)] (1 - beta_m beta0) / beta_m x / p0c,
//         k = 2 pi f / (beta0 c), beta_m = particle velocity at mid-gap (W + dE/2); same for y.
// update_p0c = 1: afterwards the reference momentum follows the reference particle (zeta = 0,
// on axis, charge q0, mass mass0): E0 -> E0 + |q0| V T sin(phase0 + DEG2RAD lag + phase), with
// LocalParticle_update_p0c (tau = zeta/beta0 is kept).
// Gap physics needs length = 0 (the Python class refuses other lengths) and no backtracking.

#ifndef XTRAVEL_RF_GAP_H
#define XTRAVEL_RF_GAP_H

#include <math.h>
#include "xtrack/headers/track.h"
#include "xtrack/headers/particle_states.h"
#include "xtrack/beam_elements/elements_src/absolute_rf_phase.h"
#include "xtrack/beam_elements/elements_src/track_rf.h"

#ifndef XT_LOST_STOPPED_IN_RF_GAP
#define XT_LOST_STOPPED_IN_RF_GAP -60      // kinetic energy <= 0 after the gap
#endif
#ifndef XT_INVALID_RF_GAP
#define XT_INVALID_RF_GAP -61              // gap physics requested with length != 0
#endif


// I0(z) and I1(z)/z from their power series in a = (z/2)^2, summed until the terms no longer
// change the sum (|z| of a few units at most in a linac gap).
GPUFUN
void rf_gap_bessel(double const a, double* i0, double* i1_over_z){
    double t0 = 1.0, t1 = 0.5;              // k = 0 terms: 1 and 1/2
    double s0 = 1.0, s1 = 0.5;
    for (int k = 1; k < 60; k++){
        t0 *= a / ((double) k * (double) k);
        t1 *= a / ((double) k * (double) (k + 1));
        double const n0 = s0 + t0, n1 = s1 + t1;
        if (n0 == s0 && n1 == s1) break;
        s0 = n0; s1 = n1;
    }
    *i0 = s0;
    *i1_over_z = s1;
}


GPUFUN
double rf_gap_frequency(LocalParticle* part, double frequency, double harmonic){
    if (harmonic != 0) {                    // as track_rf_kick_single_particle
        double const t_rev0 = part->line_length / (LocalParticle_get_beta0(part) * C_LIGHT);
        frequency += harmonic / t_rev0;
    }
    return frequency;
}


GPUFUN
void rf_gap_thin_kick(LocalParticle* part, double const voltage, double const frequency,
                      double const lag, double const phase, int64_t const absolute_time,
                      double const transit_time_factor, int64_t const radial_model,
                      int64_t const update_p0c){
    double const p0c = LocalParticle_get_p0c(part);
    double const mass0 = LocalParticle_get_mass0(part);
    double const beta0 = LocalParticle_get_beta0(part);
    double const gamma0 = LocalParticle_get_gamma0(part);
    double const absq0 = fabs(LocalParticle_get_q0(part));
    double const charge_ratio = LocalParticle_get_charge_ratio(part);
    double const chi = LocalParticle_get_chi(part);
    double const vt = voltage * transit_time_factor;

    double phase0 = 0;
    if (absolute_time == 1) {
        double const s = LocalParticle_get_s(part);
        phase0 += absolute_rf_phase(part, frequency, s / (beta0 * C_LIGHT));
    }
    double const phase_ref = phase0 + DEG2RAD * lag + phase;
    double const tau = LocalParticle_get_zeta(part) / beta0;
    double const psi = phase_ref - (2.0 * PI) / C_LIGHT * frequency * tau;
    double const sin_psi = sin(psi);

    double i0 = 1.0, i1_over_z = 0.5;
    double const x = LocalParticle_get_x(part);
    double const y = LocalParticle_get_y(part);
    double const k_cell = 2.0 * PI * frequency / (beta0 * C_LIGHT);
    if (radial_model == 1) {
        double const kk = k_cell / gamma0;
        rf_gap_bessel(0.25 * kk * kk * (x * x + y * y), &i0, &i1_over_z);
    }
    double const de = absq0 * charge_ratio * vt * i0 * sin_psi;

    // Kinetic energy of the particle: mass_ratio * (E0 - mass0 + ptau p0c), without the
    // cancellation of E0 - mass0 at low energy.
    double const mass_ratio = charge_ratio / chi;
    double const mass = mass0 * mass_ratio;
    double const e0 = sqrt(p0c * p0c + mass0 * mass0);
    double const ptau = LocalParticle_get_pzeta(part) * beta0;
    double const w1 = mass_ratio * (p0c * p0c / (e0 + mass0) + ptau * p0c);
    double const wf = w1 + de;
    if (!(wf > 0)) {
        LocalParticle_kill_particle(part, XT_LOST_STOPPED_IN_RF_GAP);
        return;
    }

    if (radial_model == 1) {
        double const wm = w1 + 0.5 * de;                               // mid-gap
        double const beta_m = sqrt(wm * (2.0 * mass + wm)) / (mass + wm);
        double const g = absq0 * chi * vt * k_cell * cos(psi) * i1_over_z
                         * (1.0 - beta_m * beta0) / beta_m / p0c;
        LocalParticle_add_to_energy(part, de, 1);   // P_x, P_y kept
        LocalParticle_add_to_px(part, g * x);
        LocalParticle_add_to_py(part, g * y);
    }
    else {
        LocalParticle_add_to_energy(part, de, 1);
    }

    if (update_p0c) {
        double const w0 = p0c * p0c / (e0 + mass0) + absq0 * vt * sin(phase_ref);
        if (!(w0 > 0)) {
            LocalParticle_kill_particle(part, XT_LOST_STOPPED_IN_RF_GAP);
            return;
        }
        LocalParticle_update_p0c(part, sqrt(w0 * (w0 + 2.0 * mass0)));
    }
}


GPUFUN
void RFGap_track_local_particle(RFGapData el, LocalParticle* part0){
    int64_t const radial_model = RFGapData_get_radial_model(el);
    int64_t const update_p0c = RFGapData_get_update_p0c(el);

    if (radial_model == 0 && update_p0c == 0) {
        // xt.Cavity, unchanged: the arguments of Cavity_track_local_particle
        track_rf_particles(
            /*weight*/                1.,
            /*part0*/                 part0,
            /*length*/                RFGapData_get_length(el),
            /*voltage*/               RFGapData_get_voltage(el),
            /*frequency*/             RFGapData_get_frequency(el),
            /*harmonic*/              RFGapData_get_harmonic(el),
            /*lag*/                   RFGapData_get_lag(el),
            /*phase*/                 RFGapData_get_phase(el),
            /*transverse_voltage*/    0.,
            /*transverse_lag*/        0.,
            /*transverse_phase*/      0.,
            /*absolute_time*/         RFGapData_get_absolute_time(el),
            /*order*/                 -1,
            /*knl*/                   NULL,
            /*ksl*/                   NULL,
            /*pn*/                    NULL,
            /*ps*/                    NULL,
            /*phase_n*/               NULL,
            /*phase_s*/               NULL,
            /*num_kicks*/             RFGapData_get_num_kicks(el),
            /*model*/                 RFGapData_get_model(el),
            /*default_model*/         MODEL_DRIFT_KICK_DRIFT_EXPANDED,
            /*integrator*/            RFGapData_get_integrator(el),
            /*default_integrator*/    INTEGRATOR_UNIFORM,
            /*radiation_flag*/        0,
            /*radiation_flag_parent*/ 0,
            /*lag_taper*/             RFGapData_get_lag_taper(el),
            /*phase_taper*/           RFGapData_get_phase_taper(el),
            /*body_active*/           1,
            /*edge_entry_active*/     0,
            /*edge_exit_active*/      0
        );
        return;
    }

    double const length = RFGapData_get_length(el);
    double const voltage = RFGapData_get_voltage(el);
    double lag = RFGapData_get_lag(el);
    double phase = RFGapData_get_phase(el);
    #ifndef XTRACK_MULTIPOLE_NO_SYNRAD           // as track_rf_particles
        lag += RFGapData_get_lag_taper(el);
        phase += RFGapData_get_phase_taper(el);
    #endif
    // XS_FLAG_KILL_CAVITY_KICK (used by twiss to switch cavities off): no gap kick at all
    int64_t const no_kick = LocalParticle_check_track_flag(part0, XS_FLAG_KILL_CAVITY_KICK);
    int64_t const absolute_time = RFGapData_get_absolute_time(el);
    double const ttf = RFGapData_get_transit_time_factor(el);
    double const f_el = RFGapData_get_frequency(el);
    double const harmonic = RFGapData_get_harmonic(el);
    int64_t const backtrack = LocalParticle_check_track_flag(part0, XS_FLAG_BACKTRACK);

    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0) {
            if (length != 0) {
                LocalParticle_kill_particle(part, XT_INVALID_RF_GAP);
            }
            else if (backtrack) {
                LocalParticle_kill_particle(part, XT_BACKTRACK_NOT_SUPPORTED);
            }
            else if (!no_kick) {
                rf_gap_thin_kick(part, voltage, rf_gap_frequency(part, f_el, harmonic), lag,
                                 phase, absolute_time, ttf, radial_model, update_p0c);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_RF_GAP_H */
