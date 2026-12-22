// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// ToNativeTrv: TRAVEL frame -> native xsuite frame (D12, D25), in place, for alive particles,
// so that a native xsuite element can sit between *Trv elements (M4 swaps).
//
//   px      = x' (1 + delta)                    (D12: x' = P_x / P)
//   zeta    = -beta0 c phi / TWOPIFREQ          (phi: TRAVEL's phase delay)
//   charge_ratio = q / q0,  chi = (q / q0) m0 / m   (TRAVEL frame: q, m absolute)
//   beta0, gamma0 from P0 and MASS; rpp, pzeta as LocalParticle_update_delta; rvv = beta / beta0
//   with the particle's own mass (TRAVEL's BETAP).
//
// p0c and mass0 stay in GeV: the swapped native elements use only ratios (no eV-scaled field).

#ifndef XTRAVEL_TO_NATIVE_TRV_H
#define XTRAVEL_TO_NATIVE_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"


GPUFUN
void ToNativeTrv_track_local_particle(ToNativeTrvData el, LocalParticle* part0){
    double const twopifreq = ToNativeTrvData_get_twopifreq(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double const p0 = LocalParticle_get_p0c(part);
            double const m0 = LocalParticle_get_mass0(part);
            double const e0 = sqrt(p0 * p0 + m0 * m0);
            double const beta0 = p0 / e0;
            LocalParticle_set_beta0(part, beta0);
            LocalParticle_set_gamma0(part, e0 / m0);
            double const delta = LocalParticle_get_delta(part);
            double const opd = 1.0 + delta;
            LocalParticle_set_px(part, LocalParticle_get_px(part) * opd);
            LocalParticle_set_py(part, LocalParticle_get_py(part) * opd);
            LocalParticle_set_zeta(part, -beta0 * TRV_CLIGHT * LocalParticle_get_zeta(part)
                                         / twopifreq);
            double const m = LocalParticle_get_chi(part);
            double const cr = LocalParticle_get_charge_ratio(part) / LocalParticle_get_q0(part);
            LocalParticle_set_charge_ratio(part, cr);
            LocalParticle_set_chi(part, cr * m0 / m);
            LocalParticle_update_delta(part, delta);
            double const p1 = p0 * opd;
            LocalParticle_set_rvv(part, p1 / sqrt(p1 * p1 + m * m) / beta0);
        }
    END_PER_PARTICLE_BLOCK;
}


#endif /* XTRAVEL_TO_NATIVE_TRV_H */
