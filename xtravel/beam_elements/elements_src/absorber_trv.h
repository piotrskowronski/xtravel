// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
// Card 10 (Absorber.f90, d452ecc): SUBROUTINE ENERGYLOSS (Bethe-Bloch with the density effect)
// and the deterministic part of MULTISCAT (the Gaussian deviates come from the caller, D39).
#ifndef XTRAVEL_ABSORBER_TRV_H
#define XTRAVEL_ABSORBER_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

#ifndef XTRAVEL_SC_LOST
#define XTRAVEL_SC_LOST (-380)   // xtravel.coords.LOST_TRV
#endif

// io[0]: P0 (in/out); io[1]: DW of the reference (TRAVEL prints it). Returns 0.
int64_t trv_energyloss(ParticlesData part, int64_t const* rows, int64_t const npart,
                       double const dlen, int64_t const znumber, double const a,
                       double const density, double const excitw, double const epsi,
                       double const twopifreq, double const mass, int64_t const nelm,
                       double* io, int64_t* nkilled){
    nkilled[0] = 0;
    if (dlen == 0) return 0;
    double const p0 = io[0];
    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    double const bg0 = p0 / mass;
    double const gamma0 = sqrt(bg0 * bg0 + 1.0);
    double const wsync = mass * (gamma0 - 1.0);
    double const v0 = beta0 * TRV_CLIGHT;
    double const cst3 = 0.3 * TRV_MASSEL * (double)znumber / a;
    double const cst2 = 2.0 * TRV_MASSEL / excitw;
    // ---- REFERENCE PARTICLE
    double const b02 = beta0 * beta0;
    double delta;
    if (beta0 <= epsi){
        delta = (cst3 / b02) * log(epsi);
    }
    else {
        double const arg1 = (epsi - 1.0) / (1.0 - b02);
        double const arg2 = (1.0 + epsi * b02) / (epsi - 1.0);
        delta = (cst3 / b02) * log(arg1 + arg2);
    }
    double t = cst2 * (gamma0 * gamma0) * b02;
    double arg = t * t;
    double dedth = (cst3 / b02) * (log(arg) - 2.0 * b02 - delta);
    double dw = dedth * (dlen * 100.0) * density;
    io[1] = dw;
    double const newsync = wsync - dw;
    double const newp0 = sqrt(newsync * (2.0 * mass + newsync));     // AMOMENT
    double const newbeta0 = newp0 / sqrt(newp0 * newp0 + mass * mass);
    double const newv0 = newbeta0 * TRV_CLIGHT;
    double dt0;
    if (dw == 0) dt0 = dlen / v0;
    else dt0 = dlen * log(newv0 / v0) / (newv0 - v0);
    // ---- PARTICLES
    for (int64_t k = 0; k < npart; k++){
        int64_t const nr = rows[k];
        if (ParticlesData_get_state(part, nr) <= 0) continue;
        double const m1 = ParticlesData_get_chi(part, nr);          // MASSP(NR)
        double const p1a = p0 * (1.0 + ParticlesData_get_delta(part, nr));
        double const beta = p1a / sqrt(p1a * p1a + m1 * m1);          // BETAP(NR)
        double const beta2 = beta * beta;
        double const xp = ParticlesData_get_px(part, nr);
        double const yp = ParticlesData_get_py(part, nr);
        double const ta = tan(xp), tb = tan(yp);
        double const zproj = 1.0 / sqrt(1.0 + ta * ta + tb * tb);
        double const vva = beta * TRV_CLIGHT;
        double const vza = vva * zproj;
        if (beta <= epsi){
            delta = (cst3 / beta2) * log(epsi);
        }
        else {
            double const arg1 = (epsi - 1.0) / (1.0 - beta2);
            double const arg2 = (1.0 + epsi * beta2) / (epsi - 1.0);
            delta = (cst3 / beta2) * log(arg1 + arg2);
        }
        double const pm = p1a / m1;
        double const gam = sqrt(1.0 + pm * pm);                       // GAMMAP(NR)
        t = cst2 * (gam * gam) * beta2;
        arg = t * t;
        dedth = (cst3 / beta2) * (log(arg) - 2.0 * beta2 - delta);
        double const sa = sin(xp), sb = sin(yp);
        double const ds = dlen * sqrt(sa * sa + sb * sb + 1.0);
        double const dscm = ds * 100.0;
        dw = dedth * dscm * density;
        double const w = (sqrt(m1 * m1 + p1a * p1a) - m1) - dw;       // ENERGY(NR) - DW
        if (w <= 0.){                    // KILLPARTICLE: STOPPED IN ABSORBER
            ParticlesData_set_px(part, nr, 0.0);
            ParticlesData_set_py(part, nr, 0.0);
            ParticlesData_set_zeta(part, nr, 0.0);
            ParticlesData_set_delta(part, nr, -1.0);
            ParticlesData_set_state(part, nr, XTRAVEL_SC_LOST);
            ParticlesData_set_at_element(part, nr, nelm);
            nkilled[0]++;
            continue;
        }
        double const p1 = sqrt(w * (2.0 * m1 + w));                    // AMOMENT(W, M1)
        ParticlesData_set_delta(part, nr, (p1 - newp0) / newp0);
        double const vvb = TRV_CLIGHT * p1 / sqrt(p1 * p1 + m1 * m1);
        double const vzb = vvb * zproj;
        double dt;
        if (dw == 0) dt = dlen / vza;
        else dt = dlen * log(vzb / vza) / (vzb - vza);
        ParticlesData_set_zeta(part, nr, ParticlesData_get_zeta(part, nr) + twopifreq * (dt - dt0));
    }
    io[0] = newp0;
    return 0;
}

// MULTISCAT(DZ, MOLIERPAR, DENSITY, RADLEN) with z[4 k .. 4 k + 3] = Z1..Z4 of the k-th alive
// particle (GAUSSDEV, drawn by the caller in TRAVEL's order).
int64_t trv_multiscat(ParticlesData part, int64_t const* rows, int64_t const npart,
                      double const dz, double const molierpar, double const density,
                      double const radlen, double const p0, double const* z){
    double const dzcm = dz * 100.0;
    double const xo = radlen / density;
    double const radthick = dzcm / xo;
    double const invsqrt12 = 1.0 / sqrt(12.0);
    double const const1 = 13.6 * 1.0 * sqrt(radthick) * (1.0 + 0.038 * log(radthick)) * molierpar;
    int64_t j = 0;
    for (int64_t k = 0; k < npart; k++){
        int64_t const nr = rows[k];
        if (ParticlesData_get_state(part, nr) <= 0) continue;
        double const m1 = ParticlesData_get_chi(part, nr);
        double const p1 = p0 * (1.0 + ParticlesData_get_delta(part, nr));
        double const p1mev = p1 * 1000.0;
        double const beta = p1 / sqrt(p1 * p1 + m1 * m1);            // BETAP(NR)
        double const theta0 = const1 / (beta * p1mev);
        double const z1 = z[j], z2 = z[j + 1], z3 = z[j + 2], z4 = z[j + 3];
        j += 4;
        double const dztheta0 = dz * theta0;
        double const deltax = (z1 * dztheta0 * invsqrt12) + (z2 * dztheta0 * 0.5);
        double const deltaxprime = z2 * theta0;
        double const deltay = (z3 * dztheta0 * invsqrt12) + (z4 * dztheta0 * 0.5);
        double const deltayprime = z4 * theta0;
        ParticlesData_set_x(part, nr, ParticlesData_get_x(part, nr) + deltax);
        ParticlesData_set_px(part, nr, ParticlesData_get_px(part, nr) + deltaxprime);
        ParticlesData_set_y(part, nr, ParticlesData_get_y(part, nr) + deltay);
        ParticlesData_set_py(part, nr, ParticlesData_get_py(part, nr) + deltayprime);
    }
    return j;
}

#endif /* XTRAVEL_ABSORBER_TRV_H */
