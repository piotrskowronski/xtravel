// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// RFGap: native xsuite RF gap (prototype for xtrack, D27, docs/proposals/rf_gap.md).
// Written in xtrack's conventions (canonical variables, xtrack constants), no TRAVEL constants.
//
// Bootstrap stage: identical to xt.Cavity (same kernel function, same arguments), so that with
// the gap physics switched off RFGap tracks bit for bit as xt.Cavity (tests/test_rf_gap.py).

#ifndef XTRAVEL_RF_GAP_H
#define XTRAVEL_RF_GAP_H

#include "xtrack/beam_elements/elements_src/track_rf.h"

GPUFUN
void RFGap_track_local_particle(RFGapData el, LocalParticle* part0)
{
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
}

#endif  // XTRAVEL_RF_GAP_H
