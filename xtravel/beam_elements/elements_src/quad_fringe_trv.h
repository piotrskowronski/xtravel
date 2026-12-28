// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// QuadFringeTrv: TRAVEL card 5 fringe field, bit-exact port of SUBROUTINE QUADFRINGE
// (QuadFringe.f90, d452ecc): CALL QUADFRINGE(N2, BSTRENGTH/PAPER, 2*PAPER, ENTRANCE).
// Section coefficients are recomputed per particle (same values: per-particle independence).
// gfortran: EL**2 = EL*EL, EL**3 = (EL*EL)*EL, XP**3 = (XP*XP)*XP, DZX**2 = DZX*DZX,
// ABS(AP)**(1/3) = pow. Quirks Q39: CAYSQ0 from the reference CHARGE and P0 (achromatic), the
// THIRD-order "last section" test is IS == N2 of 2*N2 sections, B = 0 gives 0/0 (NaN).

#ifndef XTRAVEL_QUAD_FRINGE_TRV_H
#define XTRAVEL_QUAD_FRINGE_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"


GPUFUN
void QuadFringeTrv_track_local_particle(QuadFringeTrvData el, LocalParticle* part0){
    double const dlen = QuadFringeTrvData_get_length(el);
    int64_t const n2 = QuadFringeTrvData_get_n2(el);
    double const h1 = QuadFringeTrvData_get_h1(el);
    int64_t const entrance = QuadFringeTrvData_get_entrance(el);
    int64_t const third = QuadFringeTrvData_get_third(el);
    double const he1 = QuadFringeTrvData_get_he1(el);

    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){
            double const p0 = LocalParticle_get_p0c(part);
            double const mass = LocalParticle_get_mass0(part);
            double const charge = LocalParticle_get_q0(part);
            double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
            double const caysq0 = h1 * (charge * TRV_Q0) / (p0 * TRV_GEVC);
            double const el = dlen / (double)(2 * n2);          // EL = DLEN / (2*N2)
            double const el2 = el * el;
            double const el3 = (el * el) * el;
            double ap, ast;
            if (entrance){ ap = caysq0 / dlen; ast = 0.0; }
            else         { ap = -caysq0 / dlen; ast = caysq0; }
            double const apl = ap * el;
            double csn;
            if (caysq0 == 0) csn = -1.0;
            else csn = -ap / pow(fabs(ap), 1.0 / 3.0);
            // BETAP(NR): CORD(6), CORD(9) do not change in QUADFRINGE
            double const p1 = p0 * (1.0 + LocalParticle_get_delta(part));
            double const massp = LocalParticle_get_chi(part);
            double const betap = p1 / sqrt(p1 * p1 + massp * massp);

            for (int64_t is = 1; is <= 2 * n2; is++){
                double const bc = ast + apl * (double)(is - 1);
                double const zax = csn * bc / ap;
                double const zbx = csn * (el + bc / ap);
                double const dzx = zbx - zax;
                double const fac1 = (dzx * dzx) * (2.0 * zax + zbx) / 6.0;
                double const fac2 = (dzx * dzx) * (zax + 2.0 * zbx) / 6.0;
                double const tx = 1.0 + fac1;
                double const vpx = 1.0 + fac2;
                double const ty = 1.0 - fac1;
                double const vpy = 1.0 - fac2;
                double const vnx = dzx / csn;
                double const tpx = 0.5 * csn * dzx * (zax + zbx);

                double const x = LocalParticle_get_x(part);
                double const xp = LocalParticle_get_px(part);
                double const y = LocalParticle_get_y(part);
                double const yp = LocalParticle_get_py(part);
                double xn = tx * x + vnx * xp;
                double xpn = tpx * x + vpx * xp;
                double yn = ty * y + vnx * yp;
                double ypn = -tpx * y + vpy * yp;

                if (third){
                    double const ba = (is == 1) ? 0.0 : ap;
                    double const bal = ba * el;
                    double bb, bdf;
                    if (is == n2){ bb = 0.0; bdf = -ap; }
                    else { bb = ap; bdf = 0.0; }
                    double const bbl = bb * el;
                    double const bce = (ast + apl * (double) is) * el2;
                    double const s1p = 1.0 + bce;
                    double const s1m = 1.0 - bce;
                    double const s2p = 1.0 + 0.5 * bce;
                    double const s2m = 1.0 - 0.5 * bce;
                    double const x01 = (apl - bal) / 12.0;
                    double const x03 = -0.25 * el2 * (3.0 * bc + apl);
                    double const x04 = -0.125 * el3 * (apl + 2.0 * bc);
                    double const x05 = 0.25 * (apl - bbl);
                    double const x06 = 0.50 * apl * el;
                    double const x09 = el2 * (3.0 * bc + 2.0 * apl) / 6.0;
                    double const x10 = el3 * (3.0 * apl + 2.0 * bc) / 24.0;
                    double const xp1 = (bb - ba + bce * bdf) / 12.0;
                    double const yp1 = (ba - bb + bce * bdf) / 12.0;
                    double const xp2 = el * bdf * s1p / 4.0;
                    double const yp2 = el * bdf * s1m / 4.0;
                    double const xp3 = el * 0.25 *
                        (bbl * s1p - 4.0 * apl * (1.0 + 0.75 * bce) - 6.0 * bc * (1.0 + 1.5 * bce));
                    double const yp3 = el * 0.25 *
                        (bbl * s1m - 4.0 * apl * (1.0 - 0.75 * bce) - 6.0 * bc * (1.0 - 1.5 * bce));
                    double const xp4 = el2 * (bbl * s1p - 9.0 * bc * s2p
                                              - 7.0 * apl * (1.0 + 11.0 * bce / 14.0)) / 12.0;
                    double const yp4 = el2 * (bbl * s1m - 9.0 * bc * s2m
                                              - 7.0 * apl * (1.0 - 11.0 * bce / 14.0)) / 12.0;
                    double const xp6 = 0.5 * el * (ap + bb) * s1p;
                    double const yp6 = 0.5 * el * (ap + bb) * s1m;
                    double const xp7 = 0.5 * el * (apl * bce / 6.0 + 0.5 * s1p * bbl - bc * s2p);
                    double const yp7 = 0.5 * el * (-(apl * bce / 6.0) + 0.5 * s1m * bbl - bc * s2m);
                    double const xp9 = 0.5 * el * (2.0 * bc * s2p + bbl * s1p + apl * (1.0 + bce / 3.0));
                    double const yp9 = 0.5 * el * (2.0 * bc * s2m + bbl * s1m + apl * (1.0 - bce / 3.0));
                    double const xp10 = 0.25 * el2 * (apl * s2p + bbl * s1p + bc * (1.0 + 2.0 * bce / 3.0));
                    double const yp10 = 0.25 * el2 * (apl * s2m + bbl * s1m + bc * (1.0 - 2.0 * bce / 3.0));

                    double const xs = x * x;
                    double const xps = xp * xp;
                    double const xcube = (xp * xp) * xp;
                    double const ys = y * y;
                    double const yps = yp * yp;
                    double const ycube = (yp * yp) * yp;
                    double const sx = (x01 * xcube + xps * (x03 * x + x04 * xp)
                                       + x05 * ycube + yps * (x03 * x / 3.0 + x10 * xp)
                                       + y * yp * (x06 * x + x09 * xp));
                    double const sy = -(x01 * ycube + yps * (x03 * y + x04 * yp)
                                        + x05 * xcube + xps * (x03 * y / 3.0 + x10 * yp)
                                        + x * xp * (x06 * y + x09 * yp));
                    double const sxp = (xs * (xp1 * x + xp2 * xp)
                                        + xps * (xp3 * x + xp4 * xp)
                                        + ys * (3.0 * xp1 * x + xp2 * xp)
                                        + yps * (xp7 * x + xp10 * xp)
                                        + y * yp * (xp6 * x + xp9 * xp));
                    double const syp = -(ys * (yp1 * y + yp2 * yp)
                                         + yps * (yp3 * y + yp4 * yp)
                                         + xs * (3.0 * yp1 * y + yp2 * yp)
                                         + xps * (yp7 * y + yp10 * yp)
                                         + x * xp * (yp6 * y + yp9 * yp));
                    xn = xn + sx;
                    xpn = xpn + sxp;
                    yn = yn + sy;
                    ypn = ypn + syp;
                }
                LocalParticle_set_x(part, xn);
                LocalParticle_set_px(part, xpn);
                LocalParticle_set_y(part, yn);
                LocalParticle_set_py(part, ypn);
                // CORD(5,NR) = CORD(5,NR) + HE1 * EL * (1.D0/BETA0 - 1.D0/BETAP(NR))
                LocalParticle_set_zeta(part, LocalParticle_get_zeta(part)
                                       + he1 * el * (1.0 / beta0 - 1.0 / betap));
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_QUAD_FRINGE_TRV_H */
