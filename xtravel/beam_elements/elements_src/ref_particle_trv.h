// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// RefParticleTrvKick: the particle loop of TRAVEL card 12 (RayRun RAYCALC12, d452ecc):
//     IF (CORD(7,NR) /= 0.) CYCLE
//     CORD(5,NR) = CORD(5,NR) + DPHI          ! DPHI = PHI0 - NEWPHI0
//     P1 = P0 * (1.D0 + CORD(6,NR))
//     CORD(6,NR) = (P1 - NEWP0) / NEWP0
// with the old P0 still in p0c. TRAVEL frame (D12): zeta = phase [rad], delta = CORD(6).

#ifndef XTRAVEL_REF_PARTICLE_TRV_H
#define XTRAVEL_REF_PARTICLE_TRV_H

#include "xtravel/headers/trv_common.h"

GPUFUN
void RefParticleTrvKick_track_local_particle(RefParticleTrvKickData el, LocalParticle* part0){
    double const dphi = RefParticleTrvKickData_get_dphi(el);
    double const newp0 = RefParticleTrvKickData_get_newp0(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + dphi);
            double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
            LocalParticle_set_delta(part, (p1 - newp0) / newp0);
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_REF_PARTICLE_TRV_H */
