// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
// SUBROUTINE ACCL(ISI, NSI, COLUMNLENGTH, ACCVOLT, RAPER) (AccColumn.f90, d452ecc): one half
// section of the electrostatic accelerator column (card 27), El-Kareh potential of two apertures,
// third-order paraxial kick. Ported as it is (D40), with Q41: the reference potential PHISHIFT(0)
// is in GeV but used with potentials in V, so the reference energy collapses.
#ifndef XTRAVEL_ACCCOLUMN_TRV_H
#define XTRAVEL_ACCCOLUMN_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

#ifndef XTRAVEL_SC_LOST
#define XTRAVEL_SC_LOST (-380)   // xtravel.coords.LOST_TRV
#endif

// rows: all particles in TRAVEL order (CORD columns 1..NORAYS); phishift: PHISHIFT(0:NORAYS)
// (SAVE pointer, kept by the caller from ISI = 1 to ISI = NSI); io[0]: P0 (in/out).
int64_t trv_accl(ParticlesData part, int64_t const* rows, int64_t const npart,
                 int64_t const isi, int64_t const nsi, double const columnlength,
                 double const accvolt, double const raper, double const twopifreq,
                 double const mass, double const charge, int64_t const nelm, double* io,
                 double* phishift, int64_t* nkilled){
    nkilled[0] = 0;
    double const p0 = io[0];
    // ---- SETUP
    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    double const bg0 = p0 / mass;
    double const gamma0 = sqrt(bg0 * bg0 + 1.0);
    double const wsync = mass * (gamma0 - 1.0);
    double const v0 = beta0 * TRV_CLIGHT;
    double const r = raper;
    double const r2 = r * r;
    double const corrl = 2.0 * raper;
    double const efflen = columnlength + 2.0 * corrl;
    double const dlen = efflen / (double)nsi;
    double const estrength = accvolt / columnlength;
    // ---- COEFFICIENTS
    double const c0 = estrength * r / TRV_PI;
    double const z = (dlen * (double)isi) - corrl;
    double const z2 = z * z;
    double const t = z / r;
    double const t2 = t * t;
    double const zl = z - columnlength;
    double const zl2 = zl * zl;
    double const tl = zl / r;
    double const tl2 = tl * tl;
    double const phio = tl * atan(tl) - t * atan(t);
    double const phi1 = 0.5 * ((atan(tl) - atan(t)) / r + zl / (r2 + zl2) - z / (r2 + z2));
    double const azl = r2 + zl2, az = r2 + z2;
    double const phi2 = 0.5 * (r2 / (azl * azl) - r2 / (az * az));
    double const phi3 = r2 * (zl / (azl * azl * azl) - z / (az * az * az));
    double const btl = tl2 + 1.0, bt = t2 + 1.0;
    double const btl2 = btl * btl, bt2 = bt * bt;
    double const phi4 = (-0.25 / (r2 * r2))
                        * ((5.0 * tl2 - 1.0) / (btl2 * btl2) - (5.0 * t2 - 1.0) / (bt2 * bt2));
    // ---- REFERENCE PARTICLE
    if (isi == 1) phishift[0] = wsync - 0.5 * charge * accvolt * 1.e-9;
    double phi = 0.0;
    if (isi < nsi){
        double const c1 = c0 * charge;
        phi = c1 * phio + phishift[0];
    }
    else if (isi == nsi){
        phi = phishift[0] - 0.5 * charge * accvolt;
    }
    double const newsync = phi * 1e-9;
    double const dw0 = newsync - wsync;
    double const dp0 = (wsync + mass) * dw0 / p0;
    double const newp0 = p0 + dp0;
    double const newbeta0 = newp0 / sqrt(newp0 * newp0 + mass * mass);
    double const newv0 = newbeta0 * TRV_CLIGHT;
    double dt0;
    if (dw0 == 0) dt0 = dlen / v0;
    else dt0 = dlen * log(newv0 / v0) / (newv0 - v0);
    // ---- PROPAGATE RAYS
    for (int64_t k = 0; k < npart; k++){
        int64_t const nr = rows[k];
        if (ParticlesData_get_state(part, nr) <= 0) continue;
        double const c9 = ParticlesData_get_chi(part, nr);          // MASSP(NR) = CORD(9,NR)
        double const c8 = ParticlesData_get_charge_ratio(part, nr);
        double p1 = p0 * (1.0 + ParticlesData_get_delta(part, nr));
        double w1 = sqrt(c9 * c9 + p1 * p1) - c9;                   // ENERGY(NR)
        double const mp1 = c9 / p1;
        double const vva = TRV_CLIGHT / sqrt(1.0 + mp1 * mp1);
        double const xp = ParticlesData_get_px(part, nr);
        double const yp = ParticlesData_get_py(part, nr);
        double const ta = tan(xp), tb = tan(yp);
        double zproj = 1.0 / sqrt(1.0 + ta * ta + tb * tb);
        double const vza = vva * zproj;
        double const c1 = c0 * c8;
        if (isi == 1) phishift[k + 1] = w1 * 1e9 - 0.5 * c8 * accvolt;
        double phip = 0.0;   // PHI keeps the reference value if NSI < ISI (never: ISI <= NSI)
        if (isi < nsi) phip = c1 * phio + phishift[k + 1];
        else if (isi == nsi) phip = -0.5 * c8 * accvolt + phishift[k + 1];
        else phip = phi;
        double const x = ParticlesData_get_x(part, nr);
        double const y = ParticlesData_get_y(part, nr);
        double const x2 = x * x, xp2 = xp * xp, y2 = y * y, yp2 = yp * yp;
        double const cx = (1.0 + xp2) / (phip - c1 * phi2 * x2);
        double const cy = (1.0 + yp2) / (phip - c1 * phi2 * y2);
        double const nxp = xp - c1 * dlen * cx * (phi1 * xp + phi2 * x + phi3 * xp * x2 + phi4 * x * x2);
        double const nyp = yp - c1 * dlen * cy * (phi1 * yp + phi2 * y + phi3 * yp * y2 + phi4 * y * y2);
        ParticlesData_set_px(part, nr, nxp);
        ParticlesData_set_py(part, nr, nyp);
        ParticlesData_set_x(part, nr, x + 0.5 * dlen * (xp + nxp));
        ParticlesData_set_y(part, nr, y + 0.5 * dlen * (yp + nyp));
        double const dw = (phip * 1e-9) - w1;
        double const dp = (w1 + mass) * dw / p0;
        w1 = phip * 1e-9;
        p1 = p1 + dp;
        ParticlesData_set_delta(part, nr, (p1 - newp0) / newp0);
        if (p1 <= 0){                      // KILLPARTICLE: STOPPED IN ACCELERATOR COLUMN
            ParticlesData_set_px(part, nr, 0.0);
            ParticlesData_set_py(part, nr, 0.0);
            ParticlesData_set_zeta(part, nr, 0.0);
            ParticlesData_set_delta(part, nr, -1.0);
            ParticlesData_set_state(part, nr, XTRAVEL_SC_LOST);
            ParticlesData_set_at_element(part, nr, nelm);
            nkilled[0]++;
            continue;
        }
        double const mp2 = c9 / p1;
        double const vvb = TRV_CLIGHT / sqrt(1.0 + mp2 * mp2);
        double const tc = tan(nxp), td = tan(nyp);
        zproj = 1.0 / sqrt(1.0 + tc * tc + td * td);
        double const vzb = vvb * zproj;
        double dt;
        if (dw == 0) dt = dlen / vza;
        else dt = dlen * log(vzb / vza) / (vzb - vza);
        ParticlesData_set_zeta(part, nr, ParticlesData_get_zeta(part, nr) - twopifreq * (dt0 - dt));
    }
    io[0] = newp0;
    return 0;
}

#endif /* XTRAVEL_ACCCOLUMN_TRV_H */
