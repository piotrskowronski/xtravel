// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// Select2DTrv: TRAVEL card 30 (SELECT 2D), bit-exact port of SUBROUTINE SELECT2D (Select2D.f90,
// d452ecc). PL = +-1 (x, x'), +-2 (y, y'), +-3 (phase, kinetic energy):
//     GAMMA = (1 + ALPHA^2) / BETA
//     TEST = ABS(GAMMA u^2 + 2 ALPHA u v + BETA v^2)
// with (u, v) = (x, x') or (y, y'), or (phase - F0, ENERGY - E0) where F0, E0 are the averages over
// the alive particles (computed by the Python wrapper in TRAVEL's order). Particles with
// TEST > EPSILON are only counted when PL > 0, and lost ('OUTSIDE SELECTION ELLIPSE') when PL < 0.
// plane = 0 encodes TRAVEL's early RETURN (EPSILON < 0 or invalid plane): nothing happens.

#ifndef XTRAVEL_SELECT2D_TRV_H
#define XTRAVEL_SELECT2D_TRV_H

#include "xtravel/headers/trv_common.h"
#include "xtravel/headers/trv_particles.h"

GPUFUN
void Select2DTrv_track_local_particle(Select2DTrvData el, LocalParticle* part0){
    int64_t const pl = Select2DTrvData_get_plane(el);
    double const alpha = Select2DTrvData_get_alpha(el);
    double const beta = Select2DTrvData_get_beta(el);
    double const epsilon = Select2DTrvData_get_epsilon(el);
    double const e0 = Select2DTrvData_get_e0(el);
    double const f0 = Select2DTrvData_get_f0(el);
    int64_t const nelm = Select2DTrvData_get_nelm(el);
    int64_t const plane = pl < 0 ? -pl : pl;
    if (plane < 1 || plane > 3 || pl > 0){
        return;                              // PL > 0: particles outside are only counted
    }
    double const gamma = (1.0 + alpha * alpha) / beta;
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double u, v;
            if (plane == 1){
                u = LocalParticle_get_x(part);
                v = LocalParticle_get_px(part);
            }
            else if (plane == 2){
                u = LocalParticle_get_y(part);
                v = LocalParticle_get_py(part);
            }
            else {
                double const m = LocalParticle_get_chi(part);           // CORD(9) [GeV]
                double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
                double const e = sqrt(m * m + p1 * p1) - m;             // ENERGY(NR)
                u = LocalParticle_get_zeta(part) - f0;                  // dF
                v = e - e0;                                             // dE
            }
            double test = gamma * (u * u) + 2.0 * alpha * u * v + beta * (v * v);
            test = fabs(test);
            if (test > epsilon){
                TrvParticle_kill(part, nelm);   // 'OUTSIDE SELECTION ELLIPSE'
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SELECT2D_TRV_H */
