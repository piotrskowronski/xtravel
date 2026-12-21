// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// DriftTrv: TRAVEL card 3 (drift), bit-exact port of SUBROUTINE DRIFT (Drift.f90, d452ecc)
// as called by RayRun (card 3: D2 = FLL / NS, CALL DRIFT(D2) NS times).
//
// Works in the TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase [rad],
// delta = CORD(6), chi = particle mass CORD(9) [GeV], p0c = P0 [GeV/c], mass0 = MASS [GeV].
// Every expression keeps Fortran's operation order; comments give the Fortran line.
//
// Not here (handled outside, or not yet ported): space charge, decay and RFPHASE between the
// two half steps (Drift.f90:139-153), TOTLEN/TIME bookkeeping, ONETRACK output, apertures,
// quadrupole-fringe length corrections (scope exclusion X2).

#ifndef XTRAVEL_DRIFT_TRV_H
#define XTRAVEL_DRIFT_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"


// One half section of DRIFT for one particle (Drift.f90:90-107, identical to 181-192).
GPUFUN
void DriftTrv_half_step(LocalParticle* part, double const halfdlen, double const dt0,
                        double const twopifreq){
    double const xp = LocalParticle_get_px(part);
    double const yp = LocalParticle_get_py(part);

    // CORD(1,NR) = CORD(1,NR) + HALFDLEN * CORD(2,NR)
    LocalParticle_set_x(part, LocalParticle_get_x(part) + halfdlen * xp);
    // CORD(3,NR) = CORD(3,NR) + HALFDLEN * CORD(4,NR)
    LocalParticle_set_y(part, LocalParticle_get_y(part) + halfdlen * yp);

    // BETAP(NR) (Beam_mod.f90:184-185): P1 = P0 * (1.D0 + CORD(6,IRUN))
    //                                   BETAP = P1 / SQRT(P1**2 + MASSP(IRUN)**2)
    double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
    double const massp = LocalParticle_get_chi(part);
    double const betap = p1 / sqrt(p1 * p1 + massp * massp);

    // VZ = BETAP(NR) * CLIGHT / SQRT(1.D0+TAN(CORD(2,NR))**2+TAN(CORD(4,NR))**2)
    double const tanxp = tan(xp);
    double const tanyp = tan(yp);
    double const vz = betap * TRV_CLIGHT / sqrt(1.0 + tanxp * tanxp + tanyp * tanyp);

    // DT = HALFDLEN / VZ
    double const dt = halfdlen / vz;

    // CORD(5,NR) = CORD(5,NR) + TWOPIFREQ * ( DT - DT0 )
    LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + twopifreq * (dt - dt0));
}


GPUFUN
void DriftTrv_track_local_particle(DriftTrvData el, LocalParticle* part0){
    double const length = DriftTrvData_get_length(el);
    int64_t const ns = DriftTrvData_get_ns(el);
    int64_t const n_half_steps = DriftTrvData_get_n_half_steps(el);
    double const twopifreq = DriftTrvData_get_twopifreq(el);

    // RayRun.f90 card 3: D2 = FLL / NS (NS integer, converted to REAL)
    double const dlen = length / (double) ns;
    // Drift.f90:53: HALFDLEN = 0.5D0 * DLEN
    double const halfdlen = 0.5 * dlen;

    START_PER_PARTICLE_BLOCK(part0, part);
        // TRAVEL skips particles with CORD(7) /= 0 (lost); the serial block does not test state
        if (LocalParticle_get_state(part) > 0){
            // Drift.f90:48-56: reference quantities, from the shared P0 and MASS
            double const p0 = LocalParticle_get_p0c(part);
            double const mass = LocalParticle_get_mass0(part);
            double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);   // P0 / SQRT(P0**2 + MASS**2)
            double const v0 = beta0 * TRV_CLIGHT;                      // BETA0 * CLIGHT
            double const dt0 = halfdlen / v0;                          // HALFDLEN / V0
            // Without SC, decay or RFPHASE between the halves, the NS sections are
            // 2*NS identical half steps per particle (particles are independent).
            for (int64_t i = 0; i < n_half_steps; i++){
                DriftTrv_half_step(part, halfdlen, dt0, twopifreq);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_DRIFT_TRV_H */
