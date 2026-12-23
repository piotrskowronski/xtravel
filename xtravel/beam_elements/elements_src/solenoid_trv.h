// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// SolenoidTrv: TRAVEL card 19 (solenoid), bit-exact port of SUBROUTINE SOLO (Solenoid.f90,
// d452ecc) as called by SOLENOID(D2) (two half steps SOLO(HALFDLEN)) and RayRun card 19
// (D2 = FLL / NS, NS sections).
//
// Works in the TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase [rad],
// delta = CORD(6), charge_ratio = charge state CORD(8), chi = mass CORD(9) [GeV],
// p0c = P0 [GeV/c], mass0 = MASS [GeV]. Every expression keeps Fortran's operation order.
//
// Quirks reproduced (docs/travel_quirks.md):
//   Q30: the small-angle branch tests KHL < 0.01 with its sign, so for KHL < 0 (negative charge
//        or field) the two-term series SOK = DLEN * (1 - KHL^2/6) is used at any |KHL|.
//   Q31: if VZB == VZA the time of flight DT1 is set to 0 instead of DLEN / VZA.
//
// Not here (handled outside): space charge, decay and RFPHASE between the two half steps,
// TOTLEN bookkeeping, ONETRACK output, apertures.

#ifndef XTRAVEL_SOLENOID_TRV_H
#define XTRAVEL_SOLENOID_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"


// SOLO(DLEN, BSTRENGTH) for one particle (Solenoid.f90, loop RAYCALC19); dlen = HALFDLEN.
GPUFUN
void SolenoidTrv_solo(LocalParticle* part, double const dlen, double const bstrength,
                      double const dt0, double const twopifreq){
    // BETAP(NR) (Beam_mod.f90): P1 = P0 * (1.D0 + CORD(6)); BETAP = P1 / SQRT(P1**2 + MASSP**2)
    double const p0 = LocalParticle_get_p0c(part);
    double const p1b = p0 * (1.0 + LocalParticle_get_delta(part));
    double const massp = LocalParticle_get_chi(part);
    double const betap = p1b / sqrt(p1b * p1b + massp * massp);

    if (bstrength != 0){
        double const x = LocalParticle_get_x(part);
        double const xp = LocalParticle_get_px(part);
        double const y = LocalParticle_get_y(part);
        double const yp = LocalParticle_get_py(part);

        // P1 = P0 * (1.D0 + CORD(6,NR))
        double const p1 = p0 * (1.0 + LocalParticle_get_delta(part));
        // VV = BETAP(NR) * CLIGHT
        double const vv = betap * TRV_CLIGHT;
        // VZA = VV / SQRT( 1.D0 + TAN(CORD(2,NR))**2 + TAN(CORD(4,NR))**2 )
        double const tax = tan(xp);
        double const tay = tan(yp);
        double const vza = vv / sqrt(1.0 + tax * tax + tay * tay);
        // KH = 0.5D0 * BSTRENGTH * (CHARGEP(NR)*Q0) / (P1 * GEVC)
        double const kh = 0.5 * bstrength * (LocalParticle_get_charge_ratio(part) * TRV_Q0)
                          / (p1 * TRV_GEVC);
        // KHL = DLEN * KH
        double const khl = dlen * kh;
        double const c = cos(khl);
        double const s = sin(khl);
        double sok;
        if (khl < 0.01){                                  // signed test (Q30)
            sok = dlen * (1.0 - khl * khl / 6.0);         // DLEN * (1.D0 - KHL**2 / 6.D0)
        }
        else {
            sok = s / kh;
        }
        double const sk = s * kh;

        double const r1 =    c * x  +  sok * xp;
        double const r2 = - sk * x  +    c * xp;
        double const r3 =    c * y  +  sok * yp;
        double const r4 = - sk * y  +    c * yp;
        double const xn  =   c * r1  +  s * r3;
        double const yn  = - s * r1  +  c * r3;
        double const xpn =   c * r2  +  s * r4;
        double const ypn = - s * r2  +  c * r4;
        LocalParticle_set_x(part, xn);
        LocalParticle_set_y(part, yn);
        LocalParticle_set_px(part, xpn);
        LocalParticle_set_py(part, ypn);

        // VZB = VV / SQRT( 1.D0 + TAN(CORD(2,NR))**2 + TAN(CORD(4,NR))**2 )
        double const tbx = tan(xpn);
        double const tby = tan(ypn);
        double const vzb = vv / sqrt(1.0 + tbx * tbx + tby * tby);
        double dt1;
        if (vzb == vza){                                  // "JUST IN CASE, SHOULD NOT OCCUR" (Q31)
            dt1 = 0;
        }
        else {
            dt1 = dlen * log(vzb / vza) / (vzb - vza);
        }
        // CORD(5,NR) = CORD(5,NR) + TWOPIFREQ * ( DT1 - DT0 )
        LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + twopifreq * (dt1 - dt0));
    }
    else {
        double const xp = LocalParticle_get_px(part);
        double const yp = LocalParticle_get_py(part);
        LocalParticle_set_x(part, LocalParticle_get_x(part) + dlen * xp);
        LocalParticle_set_y(part, LocalParticle_get_y(part) + dlen * yp);
        double const vv = betap * TRV_CLIGHT;
        double const tax = tan(xp);
        double const tay = tan(yp);
        double const vza = vv / sqrt(1.0 + tax * tax + tay * tay);
        double const dt1 = dlen / vza;
        LocalParticle_set_zeta(part, LocalParticle_get_zeta(part) + twopifreq * (dt1 - dt0));
    }
}


GPUFUN
void SolenoidTrv_track_local_particle(SolenoidTrvData el, LocalParticle* part0){
    double const length = SolenoidTrvData_get_length(el);
    double const bstrength = SolenoidTrvData_get_bstrength(el);
    int64_t const ns = SolenoidTrvData_get_ns(el);
    int64_t const n_half_steps = SolenoidTrvData_get_n_half_steps(el);
    double const twopifreq = SolenoidTrvData_get_twopifreq(el);

    // RayRun.f90 card 19: D2 = FLL / NS; SOLENOID: HALFDLEN = 0.5D0 * DLEN
    double const d2 = length / (double) ns;
    double const halfdlen = 0.5 * d2;

    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            // SOLO: BETA0 = P0 / SQRT( P0**2 + MASS**2 ); V0 = BETA0 * CLIGHT; DT0 = DLEN / V0
            double const p0 = LocalParticle_get_p0c(part);
            double const mass = LocalParticle_get_mass0(part);
            double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
            double const v0 = beta0 * TRV_CLIGHT;
            double const dt0 = halfdlen / v0;
            for (int64_t i = 0; i < n_half_steps; i++){
                SolenoidTrv_solo(part, halfdlen, bstrength, dt0, twopifreq);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_SOLENOID_TRV_H */
