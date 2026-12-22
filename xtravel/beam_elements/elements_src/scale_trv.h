// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// ScaleTrv: TRAVEL card 8 (scale), bit-exact port of RayRun card 8 (d452ecc):
//     IF (CORD(7,NR) /= 0.) CYCLE;  CORD(1:6,NR) = CORD(1:6,NR) * DATA(I+1:I+6)
// TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase [rad], delta = CORD(6).

#ifndef XTRAVEL_SCALE_TRV_H
#define XTRAVEL_SCALE_TRV_H

#include "xtravel/headers/trv_common.h"

GPUFUN
void ScaleTrv_track_local_particle(ScaleTrvData el, LocalParticle* part0){
    double const sx = ScaleTrvData_get_sx(el);
    double const sxp = ScaleTrvData_get_sxp(el);
    double const sy = ScaleTrvData_get_sy(el);
    double const syp = ScaleTrvData_get_syp(el);
    double const sphi = ScaleTrvData_get_sphi(el);
    double const sdp = ScaleTrvData_get_sdp(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            LocalParticle_set_x(part, LocalParticle_get_x(part) * sx);
            LocalParticle_set_px(part, LocalParticle_get_px(part) * sxp);
            LocalParticle_set_y(part, LocalParticle_get_y(part) * sy);
            LocalParticle_set_py(part, LocalParticle_get_py(part) * syp);
            LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) * sphi);
            LocalParticle_set_delta(part, LocalParticle_get_delta(part) * sdp);
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SCALE_TRV_H */
