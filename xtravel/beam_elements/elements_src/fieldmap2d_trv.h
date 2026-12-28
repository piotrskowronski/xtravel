// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
// SUBROUTINE EBMAP2D(DLEN, TYPEFIELD) (EB2DMap.f90, d452ecc): one half step through an (r, z)
// field map (cards 40-49), with DRKNYS (DRKNys.f90) and DIFFEQEB / DIFFEQB / DIFFEQE. Bit-exact:
// gfortran -O3 without FMA keeps every expression in source order.
#ifndef XTRAVEL_FIELDMAP2D_TRV_H
#define XTRAVEL_FIELDMAP2D_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

#ifndef XTRAVEL_SC_LOST
#define XTRAVEL_SC_LOST (-380)   // xtravel.coords.LOST_TRV
#endif

// f[0..6]: Q/m, Ex, Ey, Ez, Bx, By, Bz; kind 0: E and B (DIFFEQEB), 1: B (DIFFEQB), 2: E (DIFFEQE)
static inline void trv_fm_diffeq(int const kind, double const* xp, double* xpp, double const* f){
    double fx, fy, fz;
    if (kind == 0){
        fx = f[0] * (f[1] + xp[1] * f[6] - xp[2] * f[5]);
        fy = f[0] * (f[2] + xp[2] * f[4] - xp[0] * f[6]);
        fz = f[0] * (f[3] + xp[0] * f[5] - xp[1] * f[4]);
    } else if (kind == 1){
        fx = f[0] * (xp[1] * f[6] - xp[2] * f[5]);
        fy = f[0] * (xp[2] * f[4] - xp[0] * f[6]);
        fz = f[0] * (xp[0] * f[5] - xp[1] * f[4]);
    } else {
        fx = f[0] * f[1];
        fy = f[0] * f[2];
        fz = f[0] * f[3];
    }
    double const vx = xp[0], vy = xp[1], vz = xp[2];
    double const vv2 = xp[0] * xp[0] + xp[1] * xp[1] + xp[2] * xp[2];
    double const gamma2 = 1. / (1.0 - (vv2 / TRV_CLIGHT2));
    double const d = 1. / (TRV_CLIGHT2 * gamma2);
    xpp[0] = (TRV_CLIGHT2 * fx + gamma2 * (fx * (vz * vz + vy * vy) - fy * vx * vy - fz * vx * vz)) * d;
    xpp[1] = (TRV_CLIGHT2 * fy + gamma2 * (fy * (vz * vz + vx * vx) - fz * vy * vz - fx * vx * vy)) * d;
    xpp[2] = (TRV_CLIGHT2 * fz + gamma2 * (fz * (vy * vy + vx * vx) - fx * vx * vz - fy * vy * vz)) * d;
}

// SUBROUTINE DRKNYS(H, X, Y, YP, SUB, F): Runge-Kutta-Nystroem step of length h in t
static inline void trv_fm_drknys(double const h, double* t, double* y, double* yp, int const kind,
                                 double const* f){
    if (h == 0) return;
    double w1[3], w2[3], w3[3], w4[3], w5[3], w6[3];
    double const h2 = h / 2;
    double const h6 = h / 6.0;
    double const hh2 = h * h2;
    double const hh6 = h * h6;
    double const hh8 = h * h / 8;
    double const xh = *t + h;
    trv_fm_diffeq(kind, yp, w1, f);
    for (int j = 0; j < 3; j++){
        w4[j] = y[j] + h2 * yp[j];
        w5[j] = w4[j] + hh8 * w1[j];
        w6[j] = yp[j] + h2 * w1[j];
    }
    trv_fm_diffeq(kind, w6, w2, f);
    for (int j = 0; j < 3; j++){
        w6[j] = yp[j] + h2 * w2[j];
        w1[j] = w1[j] + w2[j];
        w2[j] = w1[j] + w2[j];
    }
    trv_fm_diffeq(kind, w6, w3, f);
    for (int j = 0; j < 3; j++){
        w4[j] = w4[j] + h2 * yp[j];
        w5[j] = w4[j] + hh2 * w3[j];
        w6[j] = yp[j] + h * w3[j];
        w1[j] = w1[j] + w3[j];
        w2[j] = w2[j] + 2.0 * w3[j];
    }
    trv_fm_diffeq(kind, w6, w3, f);
    for (int j = 0; j < 3; j++){
        y[j] = w4[j] + hh6 * w1[j];
        yp[j] = yp[j] + h6 * (w2[j] + w3[j]);
    }
    *t = xh;
    (void) w5;
}

#define TRV_SOLF(iz, ir, k) solf[((iz) * nmaxr + (ir)) * 8 + (k)]   // 0-based SOLF(IZ+1, IR+1, K+1)

// EBMAP2D(DLEN, TYPEFIELD). solf: (nmaxz, nmaxr, 8) C order. io[0..4]: ZSTART, ZEND, TSTART,
// TEND, P0 (in/out: EBFIELDS_MOD and REFVALUES_MOD); iio[0..3]: IR, IR1, RFFIELD, RFBPHI (SAVEd
// locals of EBMAP2D, in/out). rows: all rows in TRAVEL's order. refval: scratch, 2 * nmaxz. Particles: delta is CORD(6) (raw),
// zeta is the phase. Returns 0, or -1 (reference stopped), -2 (reference V >= c), -3 (stale IR = 0
// at the last mesh line), -4 (IR = 0: R on the first mesh line > 0): TRAVEL returns early or reads
// out of bounds there.
int64_t trv_ebmap2d(ParticlesData part, int64_t const* rows, int64_t const npart,
                    double const* solf,
                    int64_t const nmaxz, int64_t const nmaxr, int64_t const typefield,
                    double const dlen, double const escale, double const bscale,
                    double const twopifreq, double const mass, double const charge,
                    int64_t const nelm, double* io, int64_t* iio, double* refval,
                    int64_t* nkilled){
    nkilled[0] = 0;
    if (dlen == 0) return 0;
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
    if (rfefield || rfbfield) iio[2] = 1;                         // RFFIELD (SAVE, never reset)
    if (rfbfield && (typefield == 8 || typefield == 9)) iio[3] = 1;   // RFBPHI (never reached)
    int const rffield = (int) iio[2], rfbphi = (int) iio[3];
    int const kind = (efield && bfield) ? 0 : (bfield ? 1 : (efield ? 2 : 3));

    double p0 = io[4];
    double beta0 = p0 / sqrt(p0 * p0 + mass * mass);
    double v0 = beta0 * TRV_CLIGHT;
    double const zstart = io[1];                                  // ZSTART = ZEND
    double const zend = zstart + dlen;
    io[0] = zstart;
    io[1] = zend;
    double const tstart = io[2];
    double x[3] = {0.0, 0.0, zstart}, v[3] = {0.0, 0.0, v0};
    double t0 = tstart;
    double f[7] = {0, 0, 0, 0, 0, 0, 0};
    double pt1[8], pt2[8], pt3[8], pt4[8];
    int64_t iz;
    for (iz = 0; iz < nmaxz; iz++){ if (TRV_SOLF(iz, 0, 0) > zstart) break; }
    int64_t const jz1 = iz - 1;                                   // 0-based (JZ1 - 1)
    for (iz = nmaxz - 1; iz >= jz1; iz--){ if (TRV_SOLF(iz, 0, 0) <= zend) break; }
    int64_t const jz2 = iz;
    if (jz1 < 0 || jz2 < jz1) return -4;
    double alpha = 0.0;
    // TRACK0: the reference particle
    for (iz = jz1; iz <= jz2; iz++){
        refval[2 * iz] = v0;
        refval[2 * iz + 1] = p0;
        f[0] = charge * 1.e-9 * TRV_CLIGHT2 / sqrt(mass * mass + p0 * p0);
        for (int k = 0; k < 8; k++){ pt1[k] = TRV_SOLF(iz, 0, k); pt2[k] = TRV_SOLF(iz, 1, k); }
        if (iz < nmaxz - 1){
            for (int k = 0; k < 8; k++){ pt3[k] = TRV_SOLF(iz + 1, 0, k); pt4[k] = TRV_SOLF(iz + 1, 1, k); }
        } else {                                                  // SOLF(IZ, IR, :), IR SAVEd
            if (iio[0] < 1 || iio[1] < 1) return -3;
            for (int k = 0; k < 8; k++){
                pt3[k] = TRV_SOLF(iz, iio[0] - 1, k); pt4[k] = TRV_SOLF(iz, iio[1] - 1, k);
            }
        }
        double const l = (iz == jz2) ? zend - x[2] : pt3[0] - x[2];
        double dt0 = l / v0;
        if (efield){                       // PT(1:3) = Z, R, EZ: Ex = z, Ey = r (Q44)
            f[1] = (pt1[0] + pt3[0]) * 0.5 * escale;
            f[2] = (pt1[1] + pt3[1]) * 0.5 * escale;
            f[3] = (pt1[2] + pt3[2]) * 0.5 * escale;
        }
        if (bfield){                       // PT(4:6) = ER, EPHI, BZ
            f[4] = (pt1[3] + pt3[3]) * 0.5 * bscale;
            f[5] = (pt1[4] + pt3[4]) * 0.5 * bscale;
            f[6] = (pt1[5] + pt3[5]) * 0.5 * bscale;
        }
        if (rffield) alpha = twopifreq * t0;
        if (rfefield){
            double const cosa1 = cos(alpha);
            f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
        }
        if (rfbfield){
            double const sina1 = sin(alpha);
            if (!rfbphi){ f[4] = f[4] * sina1; f[5] = f[5] * sina1; }
            f[6] = f[6] * sina1;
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
        double const idt0 = dt0 / 1;                              // NIS = 1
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
        double const beta02 = beta0 * beta0;
        p0 = mass * sqrt(beta02 / (1.0 - beta02));
    }
    refval[2 * jz2] = v0;
    refval[2 * jz2 + 1] = p0;
    double const tend = t0;
    io[3] = tend;

    // RAYCALC: the particles (independent of each other)
    for (int64_t k = 0; k < npart; k++){              // NR = 1, NORAYS (IR, IR1 SAVEd: order)
        int64_t const nr = rows[k];
        if (ParticlesData_get_state(part, nr) <= 0) continue;
        int64_t ir = iio[0], ir1 = iio[1];
        v0 = refval[2 * jz1];
        p0 = refval[2 * jz1 + 1];
        double const c6 = ParticlesData_get_delta(part, nr);
        double const c8 = ParticlesData_get_charge_ratio(part, nr);
        double const c9 = ParticlesData_get_chi(part, nr);
        double p1 = p0 * (c6 + 1.0);
        double const pb = p0 * (1.0 + c6);                        // BETAP(NR)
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
            double const rmin0 = TRV_SOLF(iz, 0, 1);
            double rmax = TRV_SOLF(iz, nmaxr - 1, 1);
            double const rr = sqrt((x[0] * x[0]) + (x[1] * x[1]));
            if (rr < rmin0 || rr > rmax){ killed = 1; break; }    // PARTICLE OUTSIDE MESH
            v0 = refval[2 * iz];
            p0 = refval[2 * iz + 1];
            f[0] = c8 * 1.e-9 * TRV_CLIGHT2 / sqrt(c9 * c9 + p1 * p1);
            rmax = TRV_SOLF(iz, nmaxr - 1, 1);
            double const r = sqrt(x[0] * x[0] + x[1] * x[1]);
            if (r == 0){
                ir = 1; ir1 = 2;
            } else if (r < rmax){
                // MAXLOC(SOLF(IZ, 1:NMAXR-1, 2), MASK = SOLF(IZ, 1:NMAXR-1, 2) < R)
                ir = 0;
                double best = 0.0;
                for (int64_t j = 0; j < nmaxr - 1; j++){
                    double const rj = TRV_SOLF(iz, j, 1);
                    if (rj < r && (ir == 0 || rj > best)){ ir = j + 1; best = rj; }
                }
                if (ir == 0){ iio[0] = ir; return -4; }
                ir1 = ir + 1;
            } else {
                ir = nmaxr; ir1 = nmaxr;
            }
            iio[0] = ir; iio[1] = ir1;
            for (int k = 0; k < 8; k++){
                pt1[k] = TRV_SOLF(iz, ir - 1, k); pt2[k] = TRV_SOLF(iz, ir1 - 1, k);
            }
            if (iz < nmaxz - 1){
                for (int k = 0; k < 8; k++){
                    pt3[k] = TRV_SOLF(iz + 1, ir - 1, k); pt4[k] = TRV_SOLF(iz + 1, ir1 - 1, k);
                }
            } else {
                for (int k = 0; k < 8; k++){ pt3[k] = pt1[k]; pt4[k] = pt2[k]; }
            }
            double const l = (iz == jz2) ? zend - x[2] : pt3[0] - x[2];
            double const dt0 = l / v0;
            double dt = l / v[2];
            double cs, sn;
            if (r != 0.){ cs = x[0] / r; sn = x[1] / r; }
            else { cs = 0.0; sn = 0.0; }
            double ratio1, ratio2;
            if (r < rmax){
                ratio2 = (r - pt1[1]) / (pt2[1] - pt1[1]);
                ratio1 = 1.0 - ratio2;
            } else {
                ratio2 = 1.0; ratio1 = 0.0;
            }
            if (efield){
                double const ez = (ratio1 * pt1[2] + ratio2 * pt2[2] + ratio1 * pt3[2] + ratio2 * pt4[2]) / 2;
                double const er = (ratio1 * pt1[3] + ratio2 * pt2[3] + ratio1 * pt3[3] + ratio2 * pt4[3]) / 2;
                double const ephi = (ratio1 * pt1[4] + ratio2 * pt2[4] + ratio1 * pt3[4] + ratio2 * pt4[4]) / 2;
                f[1] = er * cs * escale - ephi * sn * escale;
                f[2] = er * sn * escale + ephi * cs * escale;
                f[3] = ez * escale;
            }
            if (bfield){
                double const bz = (ratio1 * pt1[5] + ratio2 * pt2[5] + ratio1 * pt3[5] + ratio2 * pt4[5]) / 2;
                double const br = (ratio1 * pt1[6] + ratio2 * pt2[6] + ratio1 * pt3[6] + ratio2 * pt4[6]) / 2;
                double const bphi = (ratio1 * pt1[7] + ratio2 * pt2[7] + ratio1 * pt3[7] + ratio2 * pt4[7]) / 2;
                f[4] = br * cs * bscale - bphi * sn * bscale;
                f[5] = br * sn * bscale + bphi * cs * bscale;
                f[6] = bz * bscale;
            }
            if (rffield) alpha = twopifreq * t;
            if (rfefield){
                double const cosa1 = cos(alpha);
                f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
            }
            if (rfbfield){
                double const sina1 = sin(alpha);
                if (!rfbphi){ f[4] = f[4] * sina1; f[5] = f[5] * sina1; }
                f[6] = f[6] * sina1;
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
                } else {                   // 'failed new stepsize calculation'
                    gamma2 = e1 / c9;
                    betaf = sqrt(gamma2 * gamma2 - 1) / gamma2;
                }
                double const v2 = betaf * TRV_CLIGHT;
                double const vav = 0.5 * (v1 + v2);
                dt = l / vav;
            }
            dphi = dphi + twopifreq * (dt - dt0);
            double const idt = dt / 1;                            // NIS = 1
            if (kind < 3){
                trv_fm_drknys(idt, &t, x, v, kind, f);
            } else {
                t = t + idt;
                x[0] = x[0] + v[0] * idt;
                x[1] = x[1] + v[1] * idt;
                x[2] = x[2] + l / 1;
            }
            double const vv2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            if (v[2] <= 0.){ killed = 1; break; }                 // STOPPED IN FIELD MAP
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
        if (killed){                                              // KILLPARTICLE
            ParticlesData_set_px(part, nr, 0.0);
            ParticlesData_set_py(part, nr, 0.0);
            ParticlesData_set_zeta(part, nr, 0.0);
            ParticlesData_set_delta(part, nr, -1.0);
            ParticlesData_set_state(part, nr, XTRAVEL_SC_LOST);
            ParticlesData_set_at_element(part, nr, nelm);
            nkilled[0]++;
        }
    }
    io[4] = refval[2 * jz2 + 1];                                  // P0 = REFVAL0(2, JZ2)
    io[2] = tend;                                                 // TSTART = TEND
    return 0;
}
#undef TRV_SOLF

#endif /* XTRAVEL_FIELDMAP2D_TRV_H */
