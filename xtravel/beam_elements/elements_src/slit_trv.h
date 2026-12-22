// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// SlitTrv: TRAVEL card 6 (slit), bit-exact port of SUBROUTINE SLIT (Slit.f90, d452ecc) without the
// random addition (SPREAD, PSHIFT = 0; refused by the line builder until card 1 is ported):
//     IF (HOF /= 0 .AND. IFG == 0) SLITEST = (CORD(IFF)/HOF)**2
//     ELSEIF (HOG /= 0 .AND. IFF == 0) SLITEST = (CORD(IFG)/HOG)**2
//     ELSEIF (HOF /= 0 .AND. HOG /= 0) SLITEST = (CORD(IFF)/HOF)**2 + (CORD(IFG)/HOG)**2
//     IF (SLITEST > 1.) CALL KILLPARTICLE(NR, 'OUTSIDE THE SLIT')
// over the alive particles. Coordinate codes 1-6: x, x', y, y', phase, dp (TRAVEL frame, D12).

#ifndef XTRAVEL_SLIT_TRV_H
#define XTRAVEL_SLIT_TRV_H

#include "xtravel/headers/trv_common.h"
#include "xtravel/headers/trv_particles.h"

GPUFUN
double SlitTrv_coord(LocalParticle* part, int64_t code){
    switch (code){
        case 1: return LocalParticle_get_x(part);
        case 2: return LocalParticle_get_px(part);
        case 3: return LocalParticle_get_y(part);
        case 4: return LocalParticle_get_py(part);
        case 5: return LocalParticle_get_zeta(part);
        case 6: return LocalParticle_get_delta(part);
        default: return 0.0;
    }
}

GPUFUN
void SlitTrv_track_local_particle(SlitTrvData el, LocalParticle* part0){
    int64_t const iff = SlitTrvData_get_iff(el);
    double const hof = SlitTrvData_get_hof(el);
    int64_t const ifg = SlitTrvData_get_ifg(el);
    double const hog = SlitTrvData_get_hog(el);
    int64_t const nelm = SlitTrvData_get_nelm(el);
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double slitest = 0.0;
            if (hof != 0 && ifg == 0){
                double const a = SlitTrv_coord(part, iff) / hof;
                slitest = a * a;
            }
            else if (hog != 0 && iff == 0){
                double const b = SlitTrv_coord(part, ifg) / hog;
                slitest = b * b;
            }
            else if (hof != 0 && hog != 0){
                double const a = SlitTrv_coord(part, iff) / hof;
                double const b = SlitTrv_coord(part, ifg) / hog;
                slitest = a * a + b * b;
            }
            if (slitest > 1.0){
                TrvParticle_kill(part, nelm);       // 'OUTSIDE THE SLIT'
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SLIT_TRV_H */
