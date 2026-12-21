// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// ApertureTrv: one call of TRAVEL's APPLYAPERTURE (Aperture_mod.f90:131-230, commit d452ecc)
// with KILLPARTICLE (Beam_mod.f90:35-100). Shapes as card 15 sets QAP (RayRun card 15):
// a shape is active if its parameter is > 0 (ellipse: both). Aperture from file
// (APERFROMFILE) is not ported.
//
// TRAVEL frame (D12). KILLPARTICLE keeps x, y and sets x' = y' = phase = 0, dp = -1,
// CORD(7) = NELM (number of the physical element, ADDPHYSICAL): here state = LOST_TRV,
// at_element = nelm. Raw setters: no derived quantity is recomputed for a lost particle.

#ifndef XTRAVEL_APERTURE_TRV_H
#define XTRAVEL_APERTURE_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

#define XTRAVEL_LOST_TRV (-380)   // xtravel.coords.LOST_TRV


GPUFUN
void ApertureTrv_kill(LocalParticle* part, int64_t const nelm){
    LocalParticle_set_px(part, 0.0);       // CORD(2,NR) = 0.0D0
    LocalParticle_set_py(part, 0.0);       // CORD(4,NR) = 0.0D0
    LocalParticle_set_zeta(part, 0.0);     // CORD(5,NR) = 0.0D0
    LocalParticle_set_delta(part, -1.0);   // CORD(6,NR) = -1.0D0
    LocalParticle_set_state(part, XTRAVEL_LOST_TRV);   // CORD(7,NR) = NELM
    LocalParticle_set_at_element(part, nelm);
}


GPUFUN
void ApertureTrv_track_local_particle(ApertureTrvData el, LocalParticle* part0){
    double const r2 = ApertureTrvData_get_circ_r2(el);     // QAP(0) = r**2
    double const a2 = ApertureTrvData_get_ellips_a2(el);   // QAP(1) = a**2
    double const b2 = ApertureTrvData_get_ellips_b2(el);   // QAP(2) = b**2
    double const k = ApertureTrvData_get_hyper_k(el);      // QAP(3) = c**2 / 2
    double const w = ApertureTrvData_get_slit_w(el);       // QAP(4) = |w|
    double const h = ApertureTrvData_get_slit_h(el);       // QAP(5) = |h|
    int64_t const nelm = ApertureTrvData_get_nelm(el);

    // Shapes are applied one after the other to the particles still alive; the result for
    // one particle does not depend on the order of particles, so one pass per particle is the
    // same as TRAVEL's one loop per shape.
    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){          // IF (CORD(7,NR) /= 0) CYCLE
            double const x = LocalParticle_get_x(part);
            double const y = LocalParticle_get_y(part);
            int lost = 0;
            // circular: CORD(1,NR)**2 + CORD(3,NR)**2 > R2
            if (r2 > 0 && x * x + y * y > r2) lost = 1;
            // elliptic: CORD(1,NR)**2/A2 + CORD(3,NR)**2/B2 > 1
            if (!lost && a2 > 0 && b2 > 0 && (x * x) / a2 + (y * y) / b2 > 1) lost = 1;
            // hyperbolic: ABS(CORD(1,NR)*CORD(3,NR)) > K
            if (!lost && k > 0 && fabs(x * y) > k) lost = 1;
            // vertical slit: ABS(CORD(1,NR)) > W
            if (!lost && w > 0 && fabs(x) > w) lost = 1;
            // horizontal slit: ABS(CORD(3,NR)) > H
            if (!lost && h > 0 && fabs(y) > h) lost = 1;
            if (lost) ApertureTrv_kill(part, nelm);
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_APERTURE_TRV_H */
