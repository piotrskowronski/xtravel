// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
// SUBROUTINE EBMAP3D(DLEN, TYPEFIELD) (EB3DMap.f90, d452ecc): one half step through an
// (x, y, z) field map (cards 50-59). QUAF is kept in Fortran (column-major) order and indexed
// with TRAVEL's 1-based indices through one flat offset, so that TRAVEL's reads past an array
// dimension (PT5 = QUAF(NMAXZ + 1, ...) in TRACK0; IX = NMAXX for a particle on the last x line)
// land on the same element as in TRAVEL (Q48).
#ifndef XTRAVEL_FIELDMAP3D_TRV_H
#define XTRAVEL_FIELDMAP3D_TRV_H

#include "xtravel/beam_elements/elements_src/fieldmap2d_trv.h"

// QUAF(IZ, IX, IY, K), 1-based; *bad set if the flat offset leaves the whole array
static inline double trv_quaf(double const* quaf, int64_t const nz, int64_t const nx,
                              int64_t const ny, int64_t const iz, int64_t const ix,
                              int64_t const iy, int64_t const k, int* bad){
    int64_t const off = (iz - 1) + nz * ((ix - 1) + nx * ((iy - 1) + ny * (k - 1)));
    if (off < 0 || off >= nz * nx * ny * 9){ *bad = 1; return 0.0; }
    return quaf[off];
}

#define TRV_Q(iz, ix, iy, k) trv_quaf(quaf, nz, nx, ny, (iz), (ix), (iy), (k), &bad)

// EBMAP3D(DLEN, TYPEFIELD). io[0..4]: ZSTART, ZEND, TSTART, TEND, P0 (in/out). rows: all rows in
// TRAVEL's order. refval: scratch, 2 * (nz + 1). Returns 0, -1 (reference stopped: TRAVEL STOP),
// -2 (reference V >= c: STOP), -5 (a read outside the whole QUAF array).
int64_t trv_ebmap3d(ParticlesData part, int64_t const* rows, int64_t const npart,
                    double const* quaf, int64_t const nz, int64_t const nx, int64_t const ny,
                    int64_t const typefield, double const dlen, double const escale,
                    double const bscale, double const twopifreq, double const mass,
                    double const charge, int64_t const nelm, double* io, double* refval,
                    int64_t* nkilled){
    nkilled[0] = 0;
    int bad = 0;
    int efield = 0, bfield = 0, rfefield = 0, rfbfield = 0;
    if ((typefield >= 0 && typefield <= 5) && escale != 0.) efield = 1;
    if (((typefield >= 0 && typefield <= 3) || typefield == 6 || typefield == 7) && bscale != 0.)
        bfield = 1;
    if (typefield == 1 || typefield == 5){ if (escale != 0. && efield) rfefield = 1; }
    else if (typefield == 2 || typefield == 7){ if (bscale != 0. && bfield) rfbfield = 1; }
    else if (typefield == 3){
        if (escale != 0. && efield) rfefield = 1;
        if (bscale != 0. && bfield) rfbfield = 1;
    }
    int const rffield = rfefield || rfbfield;      // a plain local here (zeroed at entry)
    int const kind = (efield && bfield) ? 0 : (bfield ? 1 : (efield ? 2 : 3));

    double p0 = io[4];
    double beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    double v0 = beta0 * TRV_CLIGHT;
    double const zstart = io[1];
    double const zend = zstart + dlen;
    io[0] = zstart;
    io[1] = zend;
    double const tstart = io[2];
    double x[3] = {0.0, 0.0, zstart}, v[3] = {0.0, 0.0, v0};
    double t0 = tstart;
    double f[7] = {0, 0, 0, 0, 0, 0, 0};
    double pt[9][10];                               // pt[1..8][1..9]
    int64_t iz;
    for (iz = 1; iz <= nz; iz++){ if (TRV_Q(iz, 1, 1, 1) > zstart) break; }
    int64_t const jz1 = iz - 1;
    for (iz = nz; iz >= jz1; iz--){ if (TRV_Q(iz, 1, 1, 1) <= zend) break; }
    int64_t const jz2 = iz;
    if (jz1 < 1 || jz2 < jz1 || bad) return -5;
    double alpha = 0.0;
    int64_t const ixc = (int64_t) floor((double) (nx - 1) / 2.0);
    int64_t const iyc = (int64_t) floor((double) (ny - 1) / 2.0);
    for (iz = jz1; iz <= jz2; iz++){
        refval[2 * iz] = v0;
        refval[2 * iz + 1] = p0;
        f[0] = charge * 1.e-9 * TRV_CLIGHT2 / sqrt(mass * mass + p0 * p0);
        for (int k = 1; k <= 9; k++){
            pt[1][k] = TRV_Q(iz, ixc + 1, iyc + 1, k);
            pt[5][k] = TRV_Q(iz + 1, ixc + 1, iyc + 1, k);   // no IZ < NMAXZ guard (Q48)
        }
        if (bad) return -5;
        double const l = (iz == jz2) ? zend - x[2] : pt[5][1] - x[2];
        double dt0 = l / v0;
        if (efield){
            f[1] = 0.5 * (pt[1][5] + pt[5][5]) * escale;
            f[2] = 0.5 * (pt[1][6] + pt[5][6]) * escale;
            f[3] = 0.5 * (pt[1][4] + pt[5][4]) * escale;
        }
        if (bfield){
            f[4] = 0.5 * (pt[1][8] + pt[5][8]) * bscale;
            f[5] = 0.5 * (pt[1][9] + pt[5][9]) * bscale;
            f[6] = 0.5 * (pt[1][7] + pt[5][7]) * bscale;
        }
        if (rffield) alpha = twopifreq * t0;
        if (rfefield){
            double const cosa1 = cos(alpha);
            f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
        }
        if (rfbfield){
            double const sina1 = sin(alpha);
            f[4] = f[4] * sina1; f[5] = f[5] * sina1; f[6] = f[6] * sina1;
        }
        if (efield){
            double const v1 = v0;
            double const betai = v1 / TRV_CLIGHT;
            double const gamma1 = 1 / sqrt(1 - betai * betai);
            double const e1 = mass * gamma1;
            double const de = 1.e-9 * f[3] * l * charge;
            double const e2 = e1 + de;
            double const gamma2 = e2 / mass;
            double const betaf = sqrt(gamma2 * gamma2 - 1) / gamma2;
            double const v2 = betaf * TRV_CLIGHT;
            double const vav = 0.5 * (v1 + v2);
            dt0 = l / vav;
        }
        double const idt0 = dt0;
        if (kind < 3){
            trv_fm_drknys(idt0, &t0, x, v, kind, f);
        } else {
            t0 = t0 + idt0;
            x[2] = x[2] + l / 1;
        }
        if (v[2] <= 0.) return -1;
        else if (v[2] >= TRV_CLIGHT) return -2;
        v0 = v[2];
        beta0 = v0 / TRV_CLIGHT;
        p0 = mass * sqrt(beta0 * beta0 / (1.0 - beta0 * beta0));
    }
    refval[2 * jz2] = v0;
    refval[2 * jz2 + 1] = p0;
    double const tend = t0;
    io[3] = tend;

    for (int64_t kk = 0; kk < npart; kk++){
        int64_t const nr = rows[kk];
        if (ParticlesData_get_state(part, nr) <= 0) continue;
        v0 = refval[2 * jz1];
        p0 = refval[2 * jz1 + 1];
        double const c6 = ParticlesData_get_delta(part, nr);
        double const c8 = ParticlesData_get_charge_ratio(part, nr);
        double const c9 = ParticlesData_get_chi(part, nr);
        double p1 = p0 * (c6 + 1.0);
        double const pb = p0 * (1.0 + c6);
        double const vv = pb / sqrt(pb * pb + c9 * c9) * TRV_CLIGHT;
        double const xp0 = ParticlesData_get_px(part, nr), yp0 = ParticlesData_get_py(part, nr);
        x[0] = ParticlesData_get_x(part, nr);
        x[1] = ParticlesData_get_y(part, nr);
        x[2] = zstart;
        v[2] = vv / sqrt(1.0 + xp0 * xp0 + yp0 * yp0);
        v[0] = xp0 * v[2];
        v[1] = yp0 * v[2];
        double dphi = ParticlesData_get_zeta(part, nr);
        double t = tstart + dphi / twopifreq;
        int killed = 0;
        for (iz = jz1; iz <= jz2; iz++){
            double const xmin = TRV_Q(iz, 1, 1, 2);
            double const ymin = TRV_Q(iz, 1, 1, 3);
            double const xmax = TRV_Q(iz, nx, 1, 2);
            double const ymax = TRV_Q(iz, 1, ny, 3);
            if ((x[0] < xmin) || (x[0] > xmax) || (x[1] < ymin) || (x[1] > ymax)){
                killed = 1; break;                                // PARTICLE OUTSIDE MESH
            }
            v0 = refval[2 * iz];
            p0 = refval[2 * iz + 1];
            f[0] = c8 * 1.e-9 * TRV_CLIGHT2 / sqrt(c9 * c9 + p1 * p1);
            int64_t ix, iy;
            for (ix = 1; ix <= nx - 1; ix++){ if (TRV_Q(iz, ix + 1, 1, 2) > x[0]) break; }
            for (iy = 1; iy <= ny - 1; iy++){ if (TRV_Q(iz, 1, iy + 1, 3) > x[1]) break; }
            int64_t const zz = (iz < nz) ? iz + 1 : iz;
            for (int k = 1; k <= 9; k++){
                pt[5][k] = TRV_Q(zz, ix, iy, k);
                pt[6][k] = TRV_Q(zz, ix + 1, iy, k);
                pt[7][k] = TRV_Q(zz, ix, iy + 1, k);
                pt[8][k] = TRV_Q(zz, ix + 1, iy + 1, k);
                pt[1][k] = TRV_Q(iz, ix, iy, k);
                pt[2][k] = TRV_Q(iz, ix + 1, iy, k);
                pt[3][k] = TRV_Q(iz, ix, iy + 1, k);
                pt[4][k] = TRV_Q(iz, ix + 1, iy + 1, k);
            }
            if (bad){
                // a NaN coordinate: never lost, IX / IY run to the last line and TRAVEL reads past
                // QUAF (heap contents); those values only meet NaN weights, so the result is NaN
                // whatever they are. A finite particle reading past the array: not reproducible.
                if (isnan(x[0]) || isnan(x[1])) bad = 0;
                else return -5;
            }
            double const l = (iz == jz2) ? zend - x[2] : pt[5][1] - x[2];
            double const dt0 = l / v0;
            double dt = l / v[2];
            double const yra = (x[1] - pt[1][3]) / (pt[3][3] - pt[1][3]);
            double const yrb = (x[1] - pt[2][3]) / (pt[4][3] - pt[2][3]);
            double const xr = (x[0] - pt[1][2]) / (pt[2][2] - pt[1][2]);
            // component k: ((1 - a) P1 + a P3 + (1 - a) P5 + a P7) * 0.5, the same with b on
            // P2 P4 P6 P8, then ((1 - xr) A + xr B) * scale
#define TRV_FM3_A(k) ((((1.0 - yra) * pt[1][k] + yra * pt[3][k]) + (1.0 - yra) * pt[5][k] + yra * pt[7][k]) * 0.5)
#define TRV_FM3_B(k) ((((1.0 - yrb) * pt[2][k] + yrb * pt[4][k]) + (1.0 - yrb) * pt[6][k] + yrb * pt[8][k]) * 0.5)
            if (efield){
                double const exa = TRV_FM3_A(5), eya = TRV_FM3_A(6), eza = TRV_FM3_A(4);
                double const exb = TRV_FM3_B(5), eyb = TRV_FM3_B(6), ezb = TRV_FM3_B(4);
                f[1] = ((1.0 - xr) * exa + xr * exb) * escale;
                f[2] = ((1.0 - xr) * eya + xr * eyb) * escale;
                f[3] = ((1.0 - xr) * eza + xr * ezb) * escale;
            }
            if (bfield){
                double const bxa = TRV_FM3_A(8), bya = TRV_FM3_A(9), bza = TRV_FM3_A(7);
                double const bxb = TRV_FM3_B(8), byb = TRV_FM3_B(9), bzb = TRV_FM3_B(7);
                f[4] = ((1.0 - xr) * bxa + xr * bxb) * bscale;
                f[5] = ((1.0 - xr) * bya + xr * byb) * bscale;
                f[6] = ((1.0 - xr) * bza + xr * bzb) * bscale;
            }
#undef TRV_FM3_A
#undef TRV_FM3_B
            if (rffield) alpha = twopifreq * t;
            if (rfefield){
                double const cosa1 = cos(alpha);
                f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
            }
            if (rfbfield){
                double const sina1 = sin(alpha);
                f[4] = f[4] * sina1; f[5] = f[5] * sina1; f[6] = f[6] * sina1;
            }
            if (efield){
                double const v1 = v[2];
                double const betai = v1 / TRV_CLIGHT;
                double const gamma1 = 1 / sqrt(1 - betai * betai);
                double const e1 = c9 * gamma1;
                double const de = 1.e-9 * f[3] * l * c8;
                double const e2 = e1 + de;
                double gamma2 = e2 / c9;
                double betaf;
                if (gamma2 > 1){
                    betaf = sqrt(gamma2 * gamma2 - 1) / gamma2;
                } else {
                    gamma2 = e1 / c9;
                    betaf = sqrt(gamma2 * gamma2 - 1) / gamma2;
                }
                double const v2 = betaf * TRV_CLIGHT;
                double const vav = 0.5 * (v1 + v2);
                dt = l / vav;
            }
            dphi = dphi + twopifreq * (dt - dt0);
            double const idt = dt / 1;
            if (kind < 3){
                trv_fm_drknys(idt, &t, x, v, kind, f);
            } else {
                t = t + idt;
                x[0] = x[0] + v[0] * idt;
                x[1] = x[1] + v[1] * idt;
                x[2] = x[2] + l / 1;
            }
            double const vv2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            if (v[2] <= 0.){ killed = 1; break; }                 // PARTICLE GOING BACKWARDS
            else if (vv2 >= TRV_CLIGHT2){ killed = 1; break; }    // INTEGRATION STEP TOO LARGE
            ParticlesData_set_x(part, nr, x[0]);
            ParticlesData_set_y(part, nr, x[1]);
            ParticlesData_set_px(part, nr, v[0] / v[2]);
            ParticlesData_set_py(part, nr, v[1] / v[2]);
            ParticlesData_set_zeta(part, nr, dphi);
            double const beta2 = vv2 / TRV_CLIGHT2;
            p1 = c9 * sqrt(beta2 / (1.0 - beta2));
            ParticlesData_set_delta(part, nr, (p1 - p0) / p0);
        }
        if (killed){
            ParticlesData_set_px(part, nr, 0.0);
            ParticlesData_set_py(part, nr, 0.0);
            ParticlesData_set_zeta(part, nr, 0.0);
            ParticlesData_set_delta(part, nr, -1.0);
            ParticlesData_set_state(part, nr, XTRAVEL_SC_LOST);
            ParticlesData_set_at_element(part, nr, nelm);
            nkilled[0]++;
        }
    }
    io[4] = refval[2 * jz2 + 1];
    io[2] = tend;
    return 0;
}
#undef TRV_Q

#endif /* XTRAVEL_FIELDMAP3D_TRV_H */
