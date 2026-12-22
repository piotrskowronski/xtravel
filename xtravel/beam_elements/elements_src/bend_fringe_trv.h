// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// BendFringeTrv: TRAVEL card 4 fringe fields, bit-exact port of SUBROUTINE BENDFRINGE
// (BendFringe.f90, d452ecc), first order and, with card 17 (SEC), second order.
// TRAVEL frame (D12): x, px = x', y, py = y', delta = CORD(6), charge_ratio = CORD(8),
// p0c = P0 [GeV/c]. Every expression keeps Fortran's operation order.

#ifndef XTRAVEL_BEND_FRINGE_TRV_H
#define XTRAVEL_BEND_FRINGE_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

// SUBROUTINE BENDFRINGE(BSTRENGTH, N, BENDGAP, LAY, RAB, FACE, ENTRANCE).
// Without second order (SEC false) TRAVEL computes the first-order kick into RAY2 and never copies
// it to CORD: the fringe leaves the beam unchanged (quirk Q21). Reproduced: sec = 0 returns.
GPUFUN
void BendFringeTrv_track_local_particle(BendFringeTrvData el, LocalParticle* part0){
    double const bstrength = BendFringeTrvData_get_bstrength(el);
    double const n = BendFringeTrvData_get_n(el);
    double const bendgap = BendFringeTrvData_get_bendgap(el);
    double const lay1 = BendFringeTrvData_get_lay1(el);
    double const lay2 = BendFringeTrvData_get_lay2(el);
    double const rab = BendFringeTrvData_get_rab(el);
    double const face = BendFringeTrvData_get_face(el);
    int64_t const entrance = BendFringeTrvData_get_entrance(el);
    int64_t const sec = BendFringeTrvData_get_sec(el);
    if (!sec){
        return;            // IF (.NOT. SEC): RAY2(1:4) computed and discarded (Q21)
    }

    double const h0 = entrance ? +bstrength : -bstrength;    // H0 = +/- BSTRENGTH
    double const bta = entrance ? +face : -face;             // BTA = +/- FACE
    double const tanb = tan(bta);                            // TANB = TAN(BTA)
    double secb = 0.0, sinb = 0.0, tanb2 = 0.0, secb2 = 0.0, tanb3 = 0.0, secb3 = 0.0;
    double sinb2 = 0.0, tcor = 0.0, data6 = 0.0, data7 = 0.0, data8 = 0.0;
    if (sec){
        secb = 1.0 / cos(bta);                               // SECB = 1.D0 / COS(BTA)
        sinb = sin(bta);                                     // SINB = SIN(BTA)
        tanb2 = tanb * tanb;                                 // TANB2 = TANB**2
        secb2 = secb * secb;                                 // SECB2 = SECB**2
        tanb3 = tanb * tanb * tanb;                          // TANB3 = TANB**3
        secb3 = secb * secb * secb;                          // SECB3 = SECB**3
        sinb2 = sinb * sinb;                                 // SINB2 = SINB**2
        tcor = bendgap * lay2;                               // TCOR = BENDGAP * LAY(2)
        if (entrance){
            data6 = 0.0;
            data7 = tanb * secb2 / 2;                        // DATA7 = TANB * SECB2 / 2
            data8 = 0.0;
        } else {
            data6 = -tanb3 / 2;                              // DATA6 = - TANB3 / 2
            data7 = -tanb3 / 2;                              // DATA7 = - TANB3 / 2
            data8 = -tanb * secb2;                           // DATA8 = - TANB * SECB2
        }
    }

    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){             // IF (CORD(7,NR) /= 0.) CYCLE
            double const x = LocalParticle_get_x(part);      // RAY(1:4) = CORD(1:4,NR)
            double const xp = LocalParticle_get_px(part);
            double const y = LocalParticle_get_y(part);
            double const yp = LocalParticle_get_py(part);
            // P1 = P0 * (1.D0 + CORD(6,NR))
            double const p1 = LocalParticle_get_p0c(part) * (1.0 + LocalParticle_get_delta(part));
            // H1 = H0 * (CORD(8,NR)*Q0) / (P1*GEVC)
            double const h1 = h0 * (LocalParticle_get_charge_ratio(part) * TRV_Q0)
                              / (p1 * TRV_GEVC);
            // PSI = H1 * TCOR * SECB * (1.D0 - H1*LAY(1)*TCOR*TANB) * (1.D0 + SINB2)
            double const psi = h1 * tcor * secb * (1.0 - h1 * lay1 * tcor * tanb) * (1.0 + sinb2);
            double const x2 = x;                             // RAY2(1) = RAY(1)
            double const xp2 = xp + h1 * x * tanb;           // RAY2(2) = RAY(2) + H1*RAY(1)*TANB
            double const y2 = y;                             // RAY2(3) = RAY(3)
            double const yp2 = yp - h1 * y * tan(bta - psi); // RAY2(4) = RAY(4)-H1*RAY(3)*TAN(BTA-PSI)
            {   // ELSEIF (SEC)
                // SEX = 0.5D0 * RAB * SECB3 -/+ N * H1 * TANB
                double const sex = entrance ? 0.5 * rab * secb3 - n * h1 * tanb
                                            : 0.5 * rab * secb3 + n * h1 * tanb;
                // CORD(1,NR) = RAY2(1) + 0.5D0 * H1 * (SECB2*RAY(3)**2 - TANB2*RAY(1)**2)
                LocalParticle_set_x(part, x2 + 0.5 * h1 * (secb2 * (y * y) - tanb2 * (x * x)));
                // CORD(2,NR) = RAY2(2) + H1 * ( TANB2 * (RAY(1)*RAY(2) - RAY(3)*RAY(4))
                //              + (H1 * DATA6 + SEX) * RAY(1)**2 + (H1 * DATA7 - SEX) * RAY(3)**2 )
                LocalParticle_set_px(part, xp2 + h1 * (tanb2 * (x * xp - y * yp)
                                                       + (h1 * data6 + sex) * (x * x)
                                                       + (h1 * data7 - sex) * (y * y)));
                // CORD(3,NR) = RAY2(3) + H1 * TANB2 * RAY(1) * RAY(3)
                LocalParticle_set_y(part, y2 + h1 * tanb2 * x * y);
                // CORD(4,NR) = RAY2(4) - H1 * ( TANB2 * RAY(1) * RAY(4)
                //              + (H1 * DATA8 + 2.D0 * SEX) * RAY(1) * RAY(3) + SECB2 * RAY(2) * RAY(3) )
                LocalParticle_set_py(part, yp2 - h1 * (tanb2 * x * yp
                                                       + (h1 * data8 + 2.0 * sex) * x * y
                                                       + secb2 * xp * y));
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_BEND_FRINGE_TRV_H */
