// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// ShiftTrv: TRAVEL card 7 (shift), bit-exact port of RayRun card 7 (d452ecc):
//     IF (CORD(7,NR) /= 0.) CYCLE;  CORD(1:6,NR) = CORD(1:6,NR) + DATA(I+1:I+6)
// TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase [rad], delta = CORD(6).

#ifndef XTRAVEL_SHIFT_TRV_H
#define XTRAVEL_SHIFT_TRV_H

#include "xtravel/headers/trv_common.h"

GPUFUN
void ShiftTrv_track_local_particle(ShiftTrvData el, LocalParticle* part0){
    double const dx = ShiftTrvData_get_dx(el);
    double const dxp = ShiftTrvData_get_dxp(el);
    double const dy = ShiftTrvData_get_dy(el);
    double const dyp = ShiftTrvData_get_dyp(el);
    double const dphi = ShiftTrvData_get_dphi(el);
    double const ddp = ShiftTrvData_get_ddp(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            LocalParticle_set_x(part, LocalParticle_get_x(part) + dx);
            LocalParticle_set_px(part, LocalParticle_get_px(part) + dxp);
            LocalParticle_set_y(part, LocalParticle_get_y(part) + dy);
            LocalParticle_set_py(part, LocalParticle_get_py(part) + dyp);
            LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + dphi);
            LocalParticle_set_delta(part, LocalParticle_get_delta(part) + ddp);
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SHIFT_TRV_H */
