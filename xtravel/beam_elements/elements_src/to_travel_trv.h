// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// ToTravelTrv: native xsuite frame -> TRAVEL frame, inverse of ToNativeTrv (to_native_trv.h),
// in place, for alive particles: x' = px / (1 + delta), phi = -zeta TWOPIFREQ / (beta0 c),
// charge_ratio = q, chi = m. beta0 is the one ToNativeTrv stored.

#ifndef XTRAVEL_TO_TRAVEL_TRV_H
#define XTRAVEL_TO_TRAVEL_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"


GPUFUN
void ToTravelTrv_track_local_particle(ToTravelTrvData el, LocalParticle* part0){
    double const twopifreq = ToTravelTrvData_get_twopifreq(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double const beta0 = LocalParticle_get_beta0(part);
            double const opd = 1.0 + LocalParticle_get_delta(part);
            LocalParticle_set_px(part, LocalParticle_get_px(part) / opd);
            LocalParticle_set_py(part, LocalParticle_get_py(part) / opd);
            LocalParticle_set_zeta(part, -LocalParticle_get_zeta(part) * twopifreq
                                         / (beta0 * TRV_CLIGHT));
            double const cr = LocalParticle_get_charge_ratio(part);
            LocalParticle_set_charge_ratio(part, cr * LocalParticle_get_q0(part));
            LocalParticle_set_chi(part, cr * LocalParticle_get_mass0(part)
                                        / LocalParticle_get_chi(part));
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_TO_TRAVEL_TRV_H */
