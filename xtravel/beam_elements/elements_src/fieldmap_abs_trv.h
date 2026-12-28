// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
// SUBROUTINE EBABS2D(DLEN, TYPEFIELD, ZNUMBER, A, DENSITY, EXCITW, EPSI) (EB2DAbs.f90, d452ecc):
// one half step through an (r, z) field map filled with an absorber (cards 60-69), with DRKNYS
// and DIFABSEB / DIFABSB / DIFABSE (the stopping power F(7) as a drag term). An older copy of
// EBMAP2D: fields from one z line, linear in r; no step-size correction. SOLF in Fortran order,
// read through one flat offset as TRAVEL does (Q52).
#ifndef XTRAVEL_FIELDMAP_ABS_TRV_H
#define XTRAVEL_FIELDMAP_ABS_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"

#ifndef XTRAVEL_SC_LOST
#define XTRAVEL_SC_LOST (-380)   // xtravel.coords.LOST_TRV
#endif

// f[0..7]: Q/m, Ex, Ey, Ez, Bx, By, Bz, absorber coefficient. kind 0, 1: DIFABSEB / DIFABSB
// (the same body), 2: DIFABSE
static inline void trv_abs_diffeq(int const kind, double const* xp, double* xpp, double const* f){
    double const vv2 = xp[0] * xp[0] + xp[1] * xp[1] + xp[2] * xp[2];
    if (kind == 2){
        double const beta2 = vv2 / TRV_CLIGHT2;
        double const invgamma2 = 1.0 - beta2;
        double const cabs = f[7] / sqrt(beta2);
        xpp[0] = f[0] * f[1] + cabs * xp[0];
        xpp[1] = f[0] * f[2] + cabs * xp[1];
        xpp[2] = f[0] * f[3] * invgamma2 + cabs * xp[2];
        return;
    }
    double const fx = f[0] * (f[1] + xp[1] * f[6] - xp[2] * f[5]);
    double const fy = f[0] * (f[2] + xp[2] * f[4] - xp[0] * f[6]);
    double const fz = f[0] * (f[3] + xp[0] * f[5] - xp[1] * f[4]);
    double const vx = xp[0], vy = xp[1], vz = xp[2];
    double const gamma2 = 1. / (1.0 - (vv2 / TRV_CLIGHT2));
    double const beta2 = vv2 / TRV_CLIGHT2;
    double const d = 1. / (TRV_CLIGHT2 * gamma2);
    double const cabs = f[7] * (100. / (TRV_EV * beta2 * gamma2)) / (sqrt(beta2));
    xpp[0] = (TRV_CLIGHT2 * fx + gamma2 * (fx * (vz * vz + vy * vy) - fy * vx * vy - fz * vx * vz)) * d - cabs * xp[0];
    xpp[1] = (TRV_CLIGHT2 * fy + gamma2 * (fy * (vz * vz + vx * vx) - fz * vy * vz - fx * vx * vy)) * d - cabs * xp[1];
    xpp[2] = (TRV_CLIGHT2 * fz + gamma2 * (fz * (vy * vy + vx * vx) - fx * vx * vz - fy * vy * vz)) * d - cabs * xp[2];
}

// SUBROUTINE DRKNYS(H, X, Y, YP, SUB, F) with SUB = DIFABS*
static inline void trv_abs_drknys(double const h, double* t, double* y, double* yp, int const kind,
                                  double const* f){
    if (h == 0) return;
    double w1[3], w2[3], w3[3], w4[3], w5[3], w6[3];
    double const h2 = h / 2;
    double const h6 = h / 6.0;
    double const hh2 = h * h2;
    double const hh6 = h * h6;
    double const hh8 = h * h / 8;
    double const xh = *t + h;
    trv_abs_diffeq(kind, yp, w1, f);
    for (int j = 0; j < 3; j++){
        w4[j] = y[j] + h2 * yp[j];
        w5[j] = w4[j] + hh8 * w1[j];
        w6[j] = yp[j] + h2 * w1[j];
    }
    trv_abs_diffeq(kind, w6, w2, f);
    for (int j = 0; j < 3; j++){
        w6[j] = yp[j] + h2 * w2[j];
        w1[j] = w1[j] + w2[j];
        w2[j] = w1[j] + w2[j];
    }
    trv_abs_diffeq(kind, w6, w3, f);
    for (int j = 0; j < 3; j++){
        w4[j] = w4[j] + h2 * yp[j];
        w5[j] = w4[j] + hh2 * w3[j];
        w6[j] = yp[j] + h * w3[j];
        w1[j] = w1[j] + w3[j];
        w2[j] = w2[j] + 2.0 * w3[j];
    }
    trv_abs_diffeq(kind, w6, w3, f);
    for (int j = 0; j < 3; j++){
        y[j] = w4[j] + hh6 * w1[j];
        yp[j] = yp[j] + h6 * (w2[j] + w3[j]);
    }
    *t = xh;
    (void) w5;
}

// SOLF(IZ, IR, K), 1-based, through the flat Fortran offset; outside the whole array: *bad = 1
static inline double trv_solf_f(double const* solf, int64_t const nmaxz, int64_t const nmaxr,
                                int64_t const iz, int64_t const ir, int64_t const k, int* bad){
    int64_t const off = (iz - 1) + nmaxz * ((ir - 1) + nmaxr * (k - 1));
    if (off < 0 || off >= nmaxz * nmaxr * 8){ *bad = 1; return 0.0; }
    return solf[off];
}
#define TRV_SF(iz, ir, k) trv_solf_f(solf, nmaxz, nmaxr, (iz), (ir), (k), &bad)

static inline double trv_abs_coef(double const beta2, double const epsi, double const epsi2,
                                  double const cst2, double const cst3, double const density){
    double delta;
    if (beta2 <= epsi2){
        delta = (cst3 / beta2) * log(epsi);
    } else {
        double const arg1 = (epsi - 1.0) / (1.0 - beta2);
        double const arg2 = (1.0 + epsi * beta2) / (epsi - 1.0);
        delta = (cst3 / beta2) * log(arg1 + arg2);
    }
    double const t = cst2 * beta2 / (1.0 - beta2);
    double const arg = t * t;
    double const dedth = (cst3 / beta2) * (log(arg) - 2.0 * beta2 - delta);
    return density * dedth * TRV_GEV;                              // F(7)
}

// io[0..4]: ZSTART, ZEND, TSTART, TEND, P0 (in/out). refval: scratch, >= 2 (NMAXZ + 2). Returns 0,
// -1 / -2 (reference stopped / V >= c: TRAVEL returns early), -4 (no mesh line: JZ2 < JZ1),
// -5 (a read outside the whole SOLF array).
int64_t trv_ebabs2d(ParticlesData part, int64_t const* rows, int64_t const npart,
                    double const* solf, int64_t const nmaxz, int64_t const nmaxr,
                    int64_t const typefield, double const dlen, double const escale,
                    double const bscale, double const twopifreq, double const mass,
                    double const charge, int64_t const nelm, int64_t const znumber,
                    double const a, double const density, double const excitw,
                    double const epsi, double* io, double* refval, int64_t* nkilled){
    nkilled[0] = 0;
    if (dlen == 0) return 0;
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
    int const rffield = rfefield || rfbfield;      // RFFIELD: a local, zero on entry
    int const kind = (efield && bfield) ? 0 : (bfield ? 1 : (efield ? 2 : 3));

    double const cst3 = 0.3 * TRV_MASSEL * (double)znumber / a;
    double const cst2 = 2.0 * TRV_MASSEL / excitw;
    double const epsi2 = epsi * epsi;
    double p0 = io[4];
    double const mp = mass / p0;
    double beta0 = 1.0 / sqrt(1.0 + mp * mp);
    double beta02 = beta0 * beta0;
    double v0 = beta0 * TRV_CLIGHT;
    double const zstart = io[1];                                  // ZSTART = ZEND
    double const zend = zstart + dlen;
    io[0] = zstart;
    io[1] = zend;
    double const tstart = io[2];
    double x[3] = {0.0, 0.0, zstart}, v[3] = {0.0, 0.0, v0};
    double t0 = tstart;
    double f[8] = {0, 0, 0, 0, 0, 0, 0, 0};                       // F: a local, zero on entry
    int64_t iz;
    for (iz = 1; iz <= nmaxz; iz++){ if (TRV_SF(iz, 1, 1) > zstart) break; }
    int64_t const jz1 = iz - 1;
    for (iz = nmaxz; iz >= jz1; iz--){ if (TRV_SF(iz, 1, 1) < zend) break; }
    int64_t const jz2 = iz;
    if (bad) return -5;
    if (jz2 < jz1) return -4;
#define REFV(iz) refval[2 * ((iz) - jz1)]
#define REFP(iz) refval[2 * ((iz) - jz1) + 1]
    double alpha = 0.0;
    // TRACK0: the reference particle
    for (iz = jz1; iz <= jz2; iz++){
        REFV(iz) = v0;
        REFP(iz) = p0;
        f[7] = trv_abs_coef(beta02, epsi, epsi2, cst2, cst3, density);
        f[0] = charge * 1.e-9 * TRV_CLIGHT2 / sqrt(mass * mass + p0 * p0);
        double pt1[6], pt3[6];
        for (int k = 0; k < 6; k++){
            pt1[k] = TRV_SF(iz, 1, k + 1);
            pt3[k] = TRV_SF(iz + 1, 1, k + 1);                     // past NMAXZ: SOLF(1, 2, K)
        }
        double const l = (iz == jz2) ? zend - x[2] : pt3[0] - x[2];
        if (bad) return -5;
        double const dt0 = l / v0;
        if (efield){                       // PT(1:3) = Z, R, EZ: Ex = z, Ey = r (Q44)
            f[1] = pt1[0] * escale; f[2] = pt1[1] * escale; f[3] = pt1[2] * escale;
        }
        if (bfield){
            f[4] = pt1[3] * bscale; f[5] = pt1[4] * bscale; f[6] = pt1[5] * bscale;
        }
        if (rfefield || rfbfield) alpha = twopifreq * t0;
        if (rfefield){
            double const cosa1 = cos(alpha);
            f[1] = f[1] * cosa1; f[2] = f[2] * cosa1; f[3] = f[3] * cosa1;
        }
        if (rfbfield){
            double const sina1 = sin(alpha);
            f[4] = f[4] * sina1; f[5] = f[5] * sina1; f[6] = f[6] * sina1;
        }
        double const idt0 = dt0 / 1;                              // NIS = 1
        if (kind < 3){
            trv_abs_drknys(idt0, &t0, x, v, kind, f);
        } else {
            t0 = t0 + idt0;
            x[2] = x[2] + l / 1;
        }
        if (v[2] <= 0.) return -1;
        else if (v[2] >= TRV_CLIGHT) return -2;
        v0 = v[2];
        beta0 = v0 / TRV_CLIGHT;
        beta02 = beta0 * beta0;
        p0 = mass * sqrt(beta02 / (1.0 - beta02));
    }
    REFV(jz2) = v0;
    REFP(jz2) = p0;
    double const tend = t0;
    io[3] = tend;

    // RAYCALC
    for (int64_t k = 0; k < npart; k++){
        int64_t const nr = rows[k];
        if (ParticlesData_get_state(part, nr) <= 0) continue;
        v0 = REFV(jz1);
        p0 = REFP(jz1);
        double const c6 = ParticlesData_get_delta(part, nr);
        double const c8 = ParticlesData_get_charge_ratio(part, nr);
        double const c9 = ParticlesData_get_chi(part, nr);
        double p1 = p0 * (c6 + 1.0);
        double const pb = p0 * (1.0 + c6);                        // BETAP(NR)
        double const betap = pb / sqrt(pb * pb + c9 * c9);
        double beta2 = betap * betap;
        double const vv = betap * TRV_CLIGHT;
        double const xp0 = ParticlesData_get_px(part, nr), yp0 = ParticlesData_get_py(part, nr);
        x[0] = ParticlesData_get_x(part, nr);
        x[1] = ParticlesData_get_y(part, nr);
        x[2] = zstart;
        v[2] = vv / sqrt(1.0 + xp0 * xp0 + yp0 * yp0);
        v[0] = xp0 * v[2];
        v[1] = yp0 * v[2];
        double dphi = ParticlesData_get_zeta(part, nr);
        double t = tstart + dphi / (twopifreq);
        int killed = 0;
        for (iz = jz1; iz <= jz2; iz++){
            double const rmax = TRV_SF(iz, nmaxr, 2);
            double const r = sqrt(x[0] * x[0] + x[1] * x[1]);
            if (bad) return -5;
            if (r >= rmax){ killed = 1; break; }                  // R PARTICLE >= RADIUS
            v0 = REFV(iz);
            p0 = REFP(iz);
            f[7] = trv_abs_coef(beta2, epsi, epsi2, cst2, cst3, density);
            f[0] = c8 * 1.e-9 * TRV_CLIGHT2 / sqrt(c9 * c9 + p1 * p1);
            // MAXLOC(SOLF(IZ, 1:NMAXR-1, 2), MASK = SOLF(IZ, 1:NMAXR-1, 2) < R): 0 if none (R on
            // or below the first mesh line, e.g. on axis): then PT1 = SOLF(IZ, 0, :) (Q52)
            int64_t ir = 0;
            double best = 0.0;
            for (int64_t j = 1; j <= nmaxr - 1; j++){
                double const rj = TRV_SF(iz, j, 2);
                if (rj < r && (ir == 0 || rj > best)){ ir = j; best = rj; }
            }
            int64_t const ir1 = ir + 1;
            double pt1[8], pt2[8];
            for (int kk = 1; kk < 8; kk++){                       // PT1(1), PT2(1) never used
                pt1[kk] = TRV_SF(iz, ir, kk + 1);
                pt2[kk] = TRV_SF(iz, ir1, kk + 1);
            }
            double l;
            if (iz == jz2) l = zend - x[2];
            else l = ((iz < nmaxz) ? TRV_SF(iz + 1, ir, 1) : TRV_SF(iz, ir, 1)) - x[2];
            if (bad){
                // R = NaN: IR = 0 and TRAVEL reads PT3(1) before SOLF (heap contents); with a field
                // the particle's coordinates are NaN whatever that value is. Otherwise (R = 0 on the
                // axis, or no field) the result depends on it: not reproducible (Q52).
                if (isnan(r) && kind < 3){ bad = 0; l = 0.0; }
                else return -5;
            }
            double const dt0 = l / v0;
            double const dt = l / v[2];
            double cs, sn;
            if (r != 0.){ cs = x[0] / r; sn = x[1] / r; }
            else { cs = 0.0; sn = 0.0; }
            double const ratio2 = (r - pt1[1]) / (pt2[1] - pt1[1]);   // R < RMAX here
            double const ratio1 = 1.0 - ratio2;
            if (efield){
                double const ez = ratio1 * pt1[2] + ratio2 * pt2[2];
                double const er = ratio1 * pt1[3] + ratio2 * pt2[3];
                double const ephi = ratio1 * pt1[4] + ratio2 * pt2[4];
                f[1] = er * cs * escale - ephi * sn * escale;
                f[2] = er * sn * escale + ephi * cs * escale;
                f[3] = ez * escale;
            }
            if (bfield){
                double const bz = ratio1 * pt1[5] + ratio2 * pt2[5];
                double const br = ratio1 * pt1[6] + ratio2 * pt2[6];
                double const bphi = ratio1 * pt1[7] + ratio2 * pt2[7];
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
                f[4] = f[4] * sina1; f[5] = f[5] * sina1; f[6] = f[6] * sina1;
            }
            dphi = dphi + twopifreq * (dt - dt0);
            double const idt = dt / 1;                            // NIS = 1
            if (kind < 3){
                trv_abs_drknys(idt, &t, x, v, kind, f);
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
            beta2 = vv2 / TRV_CLIGHT2;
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
    io[4] = REFP(jz2);
    io[2] = tend;                                                 // TSTART = TEND
    return 0;
#undef REFV
#undef REFP
}
#undef TRV_SF

#endif /* XTRAVEL_FIELDMAP_ABS_TRV_H */
