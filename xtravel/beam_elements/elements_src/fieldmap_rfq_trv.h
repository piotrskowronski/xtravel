// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
// SUBROUTINE EBMAP3DRFQ(DLEN, TYPEFIELD) (EB3DMapRFQ.f90, d452ecc): one half step through an RFQ
// quadrant map (card 71: RF E field, x, y >= 0, mirrored with the signs of x and y). QUAF in
// Fortran order (EZ, EX, EY[, Z]) and read through one flat offset with its allocated shape, as
// TRAVEL does (reads past a dimension land on the same element); the mesh sizes the loops use
// come from POSS (EBFIELDS_MOD), as in TRAVEL.
#ifndef XTRAVEL_FIELDMAP_RFQ_TRV_H
#define XTRAVEL_FIELDMAP_RFQ_TRV_H

#include "xtravel/beam_elements/elements_src/fieldmap2d_trv.h"

static inline double trv_quafr(double const* quaf, int64_t const az, int64_t const ax,
                               int64_t const ay, int64_t const ak, int64_t const iz,
                               int64_t const ix, int64_t const iy, int64_t const k, int* bad){
    int64_t const off = (iz - 1) + az * ((ix - 1) + ax * ((iy - 1) + ay * (k - 1)));
    if (off < 0 || off >= az * ax * ay * ak){ *bad = 1; return 0.0; }
    return quaf[off];
}

#define TRV_QR(iz, ix, iy, k) trv_quafr(quaf, az, ax, ay, ak, (iz), (ix), (iy), (k), &bad)

// io[0..4]: ZSTART, ZEND, TSTART, TEND, P0 (in/out). poss: POSS(2,1), POSS(2,2), POSS(2,3), DX, DY,
// DZ (POSS(3,1:3)). eoru: 0 even z step, 1 z read from the map (QUAF(:,:,:,4)). Returns 0, -1/-2
// (reference stopped / v >= c: TRAVEL STOP), -5 (a read outside the whole array).
int64_t trv_ebmap3drfq(ParticlesData part, int64_t const* rows, int64_t const npart,
                       double const* quaf, int64_t const az, int64_t const ax, int64_t const ay,
                       int64_t const ak, double const* poss, int64_t const eoru,
                       int64_t const typefield, double const dlen, double const escale,
                       double const twopifreq, double const mass, double const charge,
                       int64_t const nelm, double* io, double* refval, int64_t const nref,
                       int64_t* nkilled){
    nkilled[0] = 0;
    int bad = 0;
    int efield = 0, rfefield = 0;
    if ((typefield >= 0 && typefield <= 5) && escale != 0.) efield = 1;
    if ((typefield == 1 || typefield == 5) && escale != 0. && efield) rfefield = 1;
    int const rffield = rfefield;
    double p0 = io[4];
    double beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    double v0 = beta0 * TRV_CLIGHT;
    double const dx = poss[3], dy = poss[4];
    int64_t nnmaxz;
    double dz = 0.0;
    if (eoru == 0){
        dz = poss[5];
        double const q = (poss[2] - 0.0) / dz;
        nnmaxz = (int64_t) (q < 0 ? ceil(q - 0.5) : floor(q + 0.5)) + 1;   // NINT(...) + 1
    } else {
        nnmaxz = az;                                                     // SIZE(QUAF, 1)
    }
    double const zstart = io[1];
    double const zend = zstart + dlen;
    io[0] = zstart;
    io[1] = zend;
    double const tstart = io[2];
    double x[3] = {0.0, 0.0, zstart}, v[3] = {0.0, 0.0, v0};
    double t0 = tstart;
    double f[7] = {0, 0, 0, 0, 0, 0, 0};
    double pt[9][7];
    int64_t iz, jz1, jz2;
    if (eoru == 0){
        jz1 = (int64_t) (zstart / dz) + 1;                          // INT(ZSTART / DZ) + 1
        jz2 = (int64_t) (zend / dz) + 1;
    } else {
        for (iz = 1; iz <= nnmaxz; iz++){ if (TRV_QR(iz, 1, 1, 4) > zstart) break; }
        jz1 = iz - 1;
        for (iz = nnmaxz; iz >= jz1; iz--){ if (TRV_QR(iz, 1, 1, 4) <= zend) break; }
        jz2 = iz;
    }
    if (jz1 < 0 || jz2 < jz1 || jz2 + 1 > nref || bad) return -5;
    double alpha = 0.0;
    for (iz = jz1; iz <= jz2; iz++){
        refval[2 * iz] = v0;
        refval[2 * iz + 1] = p0;
        f[0] = charge * 1.e-9 * TRV_CLIGHT2 / sqrt(mass * mass + p0 * p0);
        pt[1][1] = (eoru == 0) ? (double) (iz - 1) * dz : TRV_QR(iz, 1, 1, 4);
        pt[5][1] = (eoru == 0) ? (double) iz * dz : TRV_QR(iz + 1, 1, 1, 4);
        for (int k = 1; k <= 3; k++){
            pt[1][3 + k] = TRV_QR(iz, 1, 1, k);
            pt[5][3 + k] = TRV_QR(iz + 1, 1, 1, k);       // no IZ < NNMAXZ guard
        }
        if (bad) return -5;
        double const l = (iz == jz2) ? zend - x[2] : pt[5][1] - x[2];
        double dt0 = l / v0;
        if (efield){
            f[1] = 0.5 * (pt[1][5] + pt[5][5]) * escale;
            f[2] = 0.5 * (pt[1][6] + pt[5][6]) * escale;
            f[3] = 0.5 * (pt[1][4] + pt[5][4]) * escale;
        }
        f[4] = 0.0; f[5] = 0.0; f[6] = 0.0;
        if (rffield) alpha = twopifreq * t0;
        if (rfefield){
            double const cosa1 = cos(alpha);
            f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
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
        if (efield){
            trv_fm_drknys(idt0, &t0, x, v, 2, f);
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
            double const xmin = -poss[0], ymin = -poss[1], xmax = poss[0], ymax = poss[1];
            if ((x[0] < xmin) || (x[0] > xmax) || (x[1] < ymin) || (x[1] > ymax)){
                killed = 1; break;                                // PARTICLE OUTSIDE MESH
            }
            v0 = refval[2 * iz];
            p0 = refval[2 * iz + 1];
            f[0] = c8 * 1.e-9 * TRV_CLIGHT2 / sqrt(c9 * c9 + p1 * p1);
            int64_t const ix = (int64_t) floor(fabs(x[0]) / dx) + 1;
            int64_t const iy = (int64_t) floor(fabs(x[1]) / dy) + 1;
            int64_t const zz = (iz < nnmaxz) ? iz + 1 : iz;
            double const zc = (iz < nnmaxz) ? (double) iz * dz : (double) (iz - 1) * dz;
            if (eoru == 0){
                pt[5][1] = zc; pt[6][1] = zc; pt[7][1] = zc; pt[8][1] = zc;
            } else {
                pt[5][1] = TRV_QR(zz, ix, iy, 4);
                pt[6][1] = TRV_QR(zz, ix + 1, iy, 4);
                pt[7][1] = TRV_QR(zz, ix, iy + 1, 4);
                pt[8][1] = TRV_QR(zz, ix + 1, iy + 1, 4);
            }
            for (int k = 1; k <= 3; k++){
                pt[5][3 + k] = TRV_QR(zz, ix, iy, k);
                pt[6][3 + k] = TRV_QR(zz, ix + 1, iy, k);
                pt[7][3 + k] = TRV_QR(zz, ix, iy + 1, k);
                pt[8][3 + k] = TRV_QR(zz, ix + 1, iy + 1, k);
                pt[1][3 + k] = TRV_QR(iz, ix, iy, k);
                pt[2][3 + k] = TRV_QR(iz, ix + 1, iy, k);
                pt[3][3 + k] = TRV_QR(iz, ix, iy + 1, k);
                pt[4][3 + k] = TRV_QR(iz, ix + 1, iy + 1, k);
            }
            if (eoru == 0){
                double const z1 = (double) (iz - 1) * dz;
                pt[1][1] = z1; pt[2][1] = z1; pt[3][1] = z1; pt[4][1] = z1;
            } else {
                pt[1][1] = TRV_QR(iz, ix, iy, 4);
                pt[2][1] = TRV_QR(iz, ix + 1, iy, 4);
                pt[3][1] = TRV_QR(iz, ix, iy + 1, 4);
                pt[4][1] = TRV_QR(iz, ix + 1, iy + 1, 4);
            }
            if (bad) return -5;
            double const xl = (double) (ix - 1) * dx, xh = (double) ix * dx;
            double const yl = (double) (iy - 1) * dy, yh = (double) iy * dy;
            // PT1 (xl, yl), PT2 (xh, yl), PT3 (xl, yh), PT4 (xh, yh); the same for PT5-PT8
            double const l = (iz == jz2) ? zend - x[2] : pt[5][1] - x[2];
            double const dt0 = l / v0;
            double dt = l / v[2];
            double const yra = (fabs(x[1]) - yl) / (yh - yl);
            double const yrb = (fabs(x[1]) - yl) / (yh - yl);
            double const xr = (fabs(x[0]) - xl) / (xh - xl);
            double const sgnx = (x[0] == 0) ? 1.0 : x[0] / fabs(x[0]);
            double const sgny = (x[1] == 0) ? 1.0 : x[1] / fabs(x[1]);
#define TRV_RFQ_A(k) ((((1.0 - yra) * pt[1][k] + yra * pt[3][k]) + (1.0 - yra) * pt[5][k] + yra * pt[7][k]) * 0.5)
#define TRV_RFQ_B(k) ((((1.0 - yrb) * pt[2][k] + yrb * pt[4][k]) + (1.0 - yrb) * pt[6][k] + yrb * pt[8][k]) * 0.5)
            if (efield){
                double const exa = TRV_RFQ_A(5), eya = TRV_RFQ_A(6), eza = TRV_RFQ_A(4);
                double const exb = TRV_RFQ_B(5), eyb = TRV_RFQ_B(6), ezb = TRV_RFQ_B(4);
                f[1] = ((1.0 - xr) * exa + xr * exb) * escale * sgnx;
                f[2] = ((1.0 - xr) * eya + xr * eyb) * escale * sgny;
                f[3] = ((1.0 - xr) * eza + xr * ezb) * escale;
            }
#undef TRV_RFQ_A
#undef TRV_RFQ_B
            f[4] = 0.0; f[5] = 0.0; f[6] = 0.0;
            if (rffield) alpha = twopifreq * t;
            if (rfefield){
                double const cosa1 = cos(alpha);
                f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
            }
            if (efield){
                double const v1 = v[2];
                double const betai = v1 / TRV_CLIGHT;
                double const gamma1 = 1 / sqrt(1 - betai * betai);
                double const e1 = c9 * gamma1;
                double const de = 1.e-9 * f[3] * l * c8;
                double const e2 = e1 + de;
                double const gamma2 = e2 / c9;
                double const betaf = sqrt(gamma2 * gamma2 - 1) / gamma2;   // no gamma2 > 1 test
                double const v2 = betaf * TRV_CLIGHT;
                double const vav = 0.5 * (v1 + v2);
                dt = l / vav;
            }
            dphi = dphi + twopifreq * (dt - dt0);
            double const idt = dt / 1;
            if (efield){
                trv_fm_drknys(idt, &t, x, v, 2, f);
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
#undef TRV_QR

#endif /* XTRAVEL_FIELDMAP_RFQ_TRV_H */
