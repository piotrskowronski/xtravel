// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// CentreTrvKick: TRAVEL card 96 (centre the beam), RayRun RAYCALC96 (d452ecc):
//     IF (CORD(7,NR) /= 0.) CYCLE
//     IF (DATA(I+1) /= 0.) CORD(1,NR) = CORD(1,NR) - XC     ! and X' - XPC, Y - YC, Y' - YPC,
//     ...                                                   ! PHASE - DPHIC
// XC ... DPHIC: the means of the last AVGOUTPUT. TRAVEL frame (D12).

#ifndef XTRAVEL_CENTRE_TRV_H
#define XTRAVEL_CENTRE_TRV_H

#include "xtravel/headers/trv_common.h"

GPUFUN
void CentreTrvKick_track_local_particle(CentreTrvKickData el, LocalParticle* part0){
    int64_t const fx = CentreTrvKickData_get_fx(el);
    int64_t const fxp = CentreTrvKickData_get_fxp(el);
    int64_t const fy = CentreTrvKickData_get_fy(el);
    int64_t const fyp = CentreTrvKickData_get_fyp(el);
    int64_t const fphi = CentreTrvKickData_get_fphi(el);
    double const xc = CentreTrvKickData_get_xc(el);
    double const xpc = CentreTrvKickData_get_xpc(el);
    double const yc = CentreTrvKickData_get_yc(el);
    double const ypc = CentreTrvKickData_get_ypc(el);
    double const dphic = CentreTrvKickData_get_dphic(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            if (fx) LocalParticle_set_x(part, LocalParticle_get_x(part) - xc);
            if (fxp) LocalParticle_set_px(part, LocalParticle_get_px(part) - xpc);
            if (fy) LocalParticle_set_y(part, LocalParticle_get_y(part) - yc);
            if (fyp) LocalParticle_set_py(part, LocalParticle_get_py(part) - ypc);
            if (fphi) LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) - dphic);
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_CENTRE_TRV_H */
