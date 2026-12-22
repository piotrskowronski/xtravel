// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// BendTrv: TRAVEL card 4 (bending magnet) body, bit-exact port of SUBROUTINE BEND (Bending.f90,
// branch N = 0 and BDB = 0: exact circular-arc geometry) as called by BENDINGMAGNET (two half
// steps per section), d452ecc. Fringe fields: bend_fringe_trv.h.
//
// TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase [rad], delta = CORD(6),
// charge_ratio = CORD(8), chi = CORD(9) = MASSP, p0c = P0 [GeV/c], mass0 = MASS, q0 = CHARGE.
// Every expression keeps Fortran's operation order (left to right); comments give the Fortran.
//
// Not here: the matrix branch of BEND (N /= 0 or BDB /= 0; refused by xtravel.lattice), space
// charge, decay and RFPHASE between the half steps (separate elements), RMSOUTPUT, apertures,
// ONETRACK output.

#ifndef XTRAVEL_BEND_TRV_H
#define XTRAVEL_BEND_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"
#include "xtravel/headers/trv_particles.h"


// SUBROUTINE BEND(DLEN, BSTRENGTH, N = 0, BDB0 = 0) for one alive particle, BSTRENGTH /= 0.
GPUFUN
void BendTrv_half_step(LocalParticle* part, double const dlen, double const bstrength,
                       double const he1, int64_t const nelm){
    double const p0 = LocalParticle_get_p0c(part);
    double const mass = LocalParticle_get_mass0(part);
    double const charge = LocalParticle_get_q0(part);
    // BETA0 = P0 / SQRT( P0**2 + MASS**2 )
    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    // RHO0 = (P0*GEVC) / (BSTRENGTH*CHARGE*Q0)
    double const rho0 = (p0 * TRV_GEVC) / (bstrength * charge * TRV_Q0);

    double const chargestate = LocalParticle_get_charge_ratio(part);    // CORD(8,NR)
    // IF (CORD(8,NR) == 0) CALL KILLPARTICLE(NR, 'NEUTRAL PARTICLE IN BEND')
    if (chargestate == 0.0){
        TrvParticle_kill(part, nelm);
        return;
    }
    double const x = LocalParticle_get_x(part);        // RAY1(1:6) = CORD(1:6,NR)
    double const xp = LocalParticle_get_px(part);
    double const y = LocalParticle_get_y(part);
    double const yp = LocalParticle_get_py(part);
    double const phi = LocalParticle_get_zeta(part);
    double const dp = LocalParticle_get_delta(part);

    // H = BSTRENGTH * CORD(8,NR) * Q0
    double const h = bstrength * chargestate * TRV_Q0;
    // P1 = P0 * (1.D0 + RAY1(6)); BETA = P1 / SQRT(P1**2 + MASSP(NR)**2)
    double const p1 = p0 * (1.0 + dp);
    double const massp = LocalParticle_get_chi(part);
    double const beta = p1 / sqrt(p1 * p1 + massp * massp);

    // R = RHO0*(1.D0+RAY1(6))*(SQRT(1.D0+RAY1(2)**2))/(SQRT(1.D0+(RAY1(2)**2)+(RAY1(4)**2)))
    double const r = rho0 * (1.0 + dp) * sqrt(1.0 + xp * xp) / sqrt(1.0 + xp * xp + yp * yp);
    double const hx = 1.0 / r;                         // HX = 1 / R
    double const kx = sqrt(hx * hx * (1.0 - 0.0));     // KX = SQRT (HX*HX*(1-N)), N = 0
    double const ds = dlen * (r / rho0);               // DS = DLEN * (R/RHO0)
    double c = 0.0, s = 0.0;
    if (hx != 0.0){
        c = cos(kx * ds);                              // C = COS(KX*DS)
        s = sin(kx * ds);                              // S = SIN(KX*DS)
    }
    double const r51 = hx * s / kx;                    // R51 = HX*S/KX
    double const r52 = hx * (1.0 - c) / (kx * kx);     // R52 = HX*(1-C)/(KX*KX)
    double const r56 = (ds * beta * beta - s / kx) / (1.0 - 0.0);   // (DS*BETA*BETA-S/KX)/(1-N)
    double const dell = r51 * x + r52 * xp + r56 * dp; // DELL = R51*RAY1(1)+R52*RAY1(2)+R56*RAY1(6)

    // CORD(5,NR) = RAY1(5) - HE1* ((DELL+DLEN)/BETA-DLEN/BETA0)
    LocalParticle_set_zeta(part, phi - he1 * ((dell + dlen) / beta - dlen / beta0));

    // N == 0 and BDB1 == 0, BSTRENGTH /= 0: exact geometry
    double const invrho = h / (p1 * TRV_GEVC);         // INVRHO = H / (P1*GEVC)
    double const alfa = dlen * invrho;                 // ALFA = DLEN * INVRHO
    double const rho = 1.0 / invrho;                   // RHO = 1.D0 / INVRHO
    double const theta1 = atan(xp);                    // THETA1 = ATAN(RAY1(2))
    double const cost1 = cos(theta1);                  // COST1 = COS(THETA1)
    // SINT2 = SIN(THETA1+ALFA) - ((RAY1(1)+RHO0) * SIN(ALFA) * INVRHO)
    double const sint2 = sin(theta1 + alfa) - ((x + rho0) * sin(alfa) * invrho);
    if (fabs(sint2) >= 1.0){                           // KILLPARTICLE(NR, 'KSTOP /= 0')
        TrvParticle_kill(part, nelm);
        return;
    }
    double const cost2 = sqrt(1.0 - sint2 * sint2);    // COST2 = SQRT(1.D0 - SINT2**2)
    // CORD(1,NR) = (RAY1(1) + RHO0) * COS(ALFA) + RHO * (COST2 - COS(THETA1+ALFA))-RHO0
    LocalParticle_set_x(part, (x + rho0) * cos(alfa) + rho * (cost2 - cos(theta1 + alfa)) - rho0);
    LocalParticle_set_px(part, sint2 / cost2);         // CORD(2,NR) = SINT2 / COST2
    // CORD(3,NR) = RAY1(3) + RAY1(4) * RHO * COST1 * (THETA1+ALFA - ASIN(SINT2))
    LocalParticle_set_y(part, y + yp * rho * cost1 * (theta1 + alfa - asin(sint2)));
    LocalParticle_set_py(part, yp * cost1 / cost2);    // CORD(4,NR) = RAY1(4) * COST1 / COST2
}


GPUFUN
void BendTrv_track_local_particle(BendTrvData el, LocalParticle* part0){
    double const length = BendTrvData_get_length(el);
    int64_t const ns = BendTrvData_get_ns(el);
    int64_t const n_half_steps = BendTrvData_get_n_half_steps(el);
    double const bstrength = BendTrvData_get_bstrength(el);
    double const he1 = BendTrvData_get_he1(el);
    int64_t const nelm = BendTrvData_get_nelm(el);

    // RayRun card 4: D2 = FLL / NS; BENDINGMAGNET: HALFDLEN = 0.5D0 * DLEN
    double const dlen = length / (double) ns;
    double const halfdlen = 0.5 * dlen;

    START_PER_PARTICLE_BLOCK(part0, part);
        for (int64_t i = 0; i < n_half_steps; i++){
            if (LocalParticle_get_state(part) > 0){   // IF (CORD(7,NR) /= 0) CYCLE
                BendTrv_half_step(part, halfdlen, bstrength, he1, nelm);
            }
        }
    END_PER_PARTICLE_BLOCK;
}


#endif /* XTRAVEL_BEND_TRV_H */
