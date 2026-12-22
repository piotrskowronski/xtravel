// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// FilterTrv: TRAVEL card 82 (FILTER), bit-exact port of SUBROUTINE FILTER (Filter.f90, d452ecc).
// PLANE = ABS(PL): 1-5 CORD(PLANE) (x, x', y, y', phase), 6 ENERGY [GeV], 7 MASSP = CORD(9) [GeV],
// 8 CHARGEP = CORD(8); values in TRAVEL's internal units (no conversion of the card words, Q27).
//     INBIN = -1 if X < XMIN or X > XMAX (XMIN <= XMAX, swapped by the builder), else 1
//     IF (INBIN * SIGN == -1) KILLPARTICLE   ! SIGN = 1 for PL >= 0: lost outside; -1: lost inside
// Dead particles are skipped: TRAVEL's continuous filter (OPTIONS block) loops over the INDX of the
// previous ADJOURNINDX and kills again a particle lost in the current element with the same NELM,
// which leaves it unchanged.

#ifndef XTRAVEL_FILTER_TRV_H
#define XTRAVEL_FILTER_TRV_H

#include "xtravel/headers/trv_common.h"
#include "xtravel/headers/trv_particles.h"

GPUFUN
void FilterTrv_track_local_particle(FilterTrvData el, LocalParticle* part0){
    int64_t const pl = FilterTrvData_get_plane(el);
    double const xmin = FilterTrvData_get_xmin(el);
    double const xmax = FilterTrvData_get_xmax(el);
    int64_t const nelm = FilterTrvData_get_nelm(el);
    int64_t const sign = pl >= 0 ? 1 : -1;
    int64_t const plane = pl >= 0 ? pl : -pl;
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double x;
            switch (plane){
                case 1: x = LocalParticle_get_x(part); break;
                case 2: x = LocalParticle_get_px(part); break;
                case 3: x = LocalParticle_get_y(part); break;
                case 4: x = LocalParticle_get_py(part); break;
                case 5: x = LocalParticle_get_zeta(part); break;
                case 6: {
                    double const m = LocalParticle_get_chi(part);       // CORD(9) [GeV]
                    double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
                    x = sqrt(m * m + p1 * p1) - m;                      // ENERGY(NR)
                    break;
                }
                case 7: x = LocalParticle_get_chi(part); break;         // MASSP
                default: x = LocalParticle_get_charge_ratio(part); break;   // 8: CHARGEP
            }
            int64_t inbin = 1;
            if (x < xmin || x > xmax){
                inbin = -1;
            }
            if (inbin * sign == -1){
                TrvParticle_kill(part, nelm);   // 'OUTSIDE FILTER BOUNDARIES'
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_FILTER_TRV_H */
