// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// TRAVEL's rings-of-charge space charge (Spacecharges_mod.f90, commit d452ecc): SCHEFFINIT
// (field table), GAUS, FLDS, EINT and SCHEFF (deposition, field sum, kick). Bit-exact port:
// TRAVEL's order of operations, 1-based Fortran indices kept as (i - 1) offsets.
// The per-step averages, CHECKMESH and card 24 are in Python (xtravel.beam_elements.scheff_trv).
//
// Particles are accessed through ParticlesData in TRAVEL's row order INDX (alive particles in
// ascending particle_id), passed by the caller. TRAVEL frame (D12).

#ifndef XTRAVEL_SCHEFF_TRV_H
#define XTRAVEL_SCHEFF_TRV_H

#include <math.h>
#include <stdlib.h>
#include "xtravel/headers/trv_common.h"

#define XTRAVEL_SC_LOST (-380)   // xtravel.coords.LOST_TRV


// SUBROUTINE EINT(M, EE, EK): complete elliptic integrals, Cody's Chebyshev approximation
static void trv_eint(double const m, double* ee, double* ek){
    double const b = 1.0 - m;                    // B = 1.D0 - M
    double const c = log(b);                     // C = LOG(B)
    // EE = 1 + B*(0.4630106 - 0.2452740*C + B*(0.1077857 - C*0.04125321))
    *ee = 1.0 + b * (0.4630106 - 0.2452740 * c + b * (0.1077857 - c * 0.04125321));
    // EK = 1.38629436 - C*0.5 + B*(0.1119697 - C*0.1213486 + B*(0.07253230 - C*0.02887472))
    *ek = 1.38629436 - c * 0.5
          + b * (0.1119697 - c * 0.1213486 + b * (0.07253230 - c * 0.02887472));
}


// SUBROUTINE FLDS(R, Z, R0, Z0, ER, EZ): field at (r, z) of a ring at (r0, z0), plus
// NBUNCHES adjacent bunches on each side at DISTADJBEAM
static void trv_flds(double const r, double const z, double const r0, double const z0,
                     int64_t const nbunches, double const distadjbeam,
                     double* er, double* ez){
    double ee, ek;
    double const dz = z - z0;                    // DZ = Z - Z0
    double const c = (r - r0) * (r - r0);        // C = (R - R0)**2
    double const b = (r + r0) * (r + r0);        // B = (R + R0)**2
    double d = dz;                               // D = DZ
    double d2 = d * d;                           // D2 = D**2
    double a = 4.0 * r * r0 / (b + d2);          // A = 4.D0 * R * R0 / (B + D2)
    trv_eint(a, &ee, &ek);
    a = sqrt(b + d2);                            // A = SQRT(B + D2)
    if (r != 0){
        // ER = (EK - EE * (R0**2 - R**2 + D2) / (C + D2)) / (R * A)
        *er = (ek - ee * (r0 * r0 - r * r + d2) / (c + d2)) / (r * a);
    } else {
        *er = 0.0;
    }
    *ez = 2.0 * d * ee / (a * (c + d2));         // EZ = 2.D0 * D * EE / (A * (C + D2))
    for (int64_t nb = 1; nb <= nbunches; nb++){
        double const distbunch = (double) nb * distadjbeam;   // NB * DISTADJBEAM
        for (int ij = 1; ij <= 2; ij++){
            d = (ij == 1) ? dz - distbunch : dz + distbunch;
            d2 = d * d;
            a = 4.0 * r * r0 / (b + d2);
            trv_eint(a, &ee, &ek);
            a = sqrt(b + d2);
            if (r != 0){
                *er = *er + (ek - ee * (r0 * r0 - r * r + d2) / (c + d2)) / (r * a);
            }
            *ez = *ez + 2.0 * d * ee / (a * (c + d2));
        }
    }
}


// SUBROUTINE GAUS(NR, NZ, R0, Z0, R1, R2, Z1, Z2, ER, EZ): Legendre-Gauss quadrature of FLDS
// over the toroid [R1,R2]x[Z1,Z2]
static void trv_gaus(int const nr, int const nz, double const r0, double const z0,
                     double const r1, double const r2, double const z1, double const z2,
                     int64_t const nbunches, double const distadjbeam,
                     double* er, double* ez){
    // XX(I,N), WX(I,N): Fortran RESHAPE, column N = order 2N
    static const double xx[3][3] = {{0.2113248654, 0.,           0.},
                                    {0.0694318442, 0.3300094782, 0.},
                                    {0.0337652429, 0.1693953068, 0.380690407}};
    static const double wx[3][3] = {{0.5,           0.,           0.},
                                    {0.1739274226,  0.3260725774, 0.},
                                    {0.08566224619, 0.1803807865, 0.2339569673}};
    double r[6], z[6], wr[6], wz[6];
    double const cr = r2 - r1;                   // CR = R2 - R1
    double const cz = z2 - z1;                   // CZ = Z2 - Z1
    for (int i = 1; i <= nr; i++){
        double const crx = cr * xx[nr - 1][i - 1];   // CRX = CR * XX(I,NR)
        int const k = 2 * i - 1;
        r[k - 1] = r1 + crx;
        r[k] = r2 - crx;
        wr[k - 1] = wx[nr - 1][i - 1];
        wr[k] = wx[nr - 1][i - 1];
    }
    for (int j = 1; j <= nz; j++){
        double const czx = cz * xx[nz - 1][j - 1];
        int const k = 2 * j - 1;
        z[k - 1] = z1 + czx;
        z[k] = z2 - czx;
        wz[k - 1] = wx[nz - 1][j - 1];
        wz[k] = wx[nz - 1][j - 1];
    }
    double ser = 0.0, sez = 0.0;
    for (int i = 0; i < 2 * nr; i++){
        double const wriri = wr[i] * r[i];       // WRIRI = WR(I) * R(I)
        for (int j = 0; j < 2 * nz; j++){
            double er1, ez1;
            trv_flds(r0, z0, r[i], z[j], nbunches, distadjbeam, &er1, &ez1);
            double const fact = wriri * wz[j];   // FACT = WRIRI * WZ(J)
            ser = ser + fact * er1;
            sez = sez + fact * ez1;
        }
    }
    *er = cr * cz * ser;                         // ER = CR * CZ * SER
    *ez = cr * cz * sez;
}


// SUBROUTINE SCHEFFINIT: mesh and field tables. rssq[nmaxr], zzs[nmaxz],
// ers/ezs[nmaxr*(nmaxr+1)*nmaxz]
void trv_scheffinit(int64_t const nmaxr, int64_t const nmaxz, double const dr,
                    double const dz, double const p0, double const mass, double const wavel,
                    double const rq, int64_t const box, int64_t const nbunches,
                    double const distadjbeam,
                    double* rssq, double* zzs, double* ers, double* ezs){
    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);   // BETA0
    double const gamma0 = p0 / (mass * beta0);                // GAMMA0 = P0 / (MASS * BETA0)
    double const bl0 = beta0 * wavel;                         // BL0
    double const dzdphi = -(bl0 / TRV_TWOPI);                 // DZDPHI = - BL0 / TWOPI
    int64_t const nmaxr1 = nmaxr + 1;
    int64_t const nmaxz1 = nmaxz + 1;
    double const dzbeam = gamma0 * dz;                        // DZBEAM = GAMMA0 * DZ
    double const halfdzbeam = 0.5 * dzbeam;

    double* rm = (double*) malloc(sizeof(double) * nmaxr1);
    double* zm = (double*) malloc(sizeof(double) * nmaxz1);
    for (int64_t ir = 1; ir <= nmaxr1; ir++) rm[ir - 1] = (double)(ir - 1) * dr;
    double const dr2 = dr * dr;                               // DR2 = DR**2
    for (int64_t ir = 1; ir <= nmaxr; ir++){
        // RSSQ(IR) = DR2 * (IR**2 - IR + 0.5D0): integer IR**2 - IR, then + 0.5
        rssq[ir - 1] = dr2 * ((double)(ir * ir - ir) + 0.5);
    }
    for (int64_t jz = 1; jz <= nmaxz1; jz++) zm[jz - 1] = (double)(jz - 1) * dzbeam;
    double const dphi = dz / dzdphi;                          // DPHI = DZ / DZDPHI
    for (int64_t jz = 1; jz <= nmaxz; jz++) zzs[jz - 1] = dphi * ((double) jz - 0.5);

    // C0 = 1D-16 * CLIGHT**2 / Q0 (CLIGHT**2 computed here; SCHEFF uses the CLIGHT2 literal)
    double const c0 = 1e-16 * (TRV_CLIGHT * TRV_CLIGHT) / TRV_Q0;
    double c1;
    if (box) c1 = rq * TRV_Q0 * c0 * 2.0 / (TRV_PI * dzbeam);   // RQ*Q0*C0*2/(PI*DZBEAM)
    else     c1 = rq * TRV_Q0 * c0 / TRV_PI;                    // RQ*Q0*C0/PI

    int64_t l = 0;
    if (box){
        double const ratio = fabs(dzbeam / dr);
        int nr, nz;
        if      (ratio > 4.00) { nr = 1; nz = 3; }
        else if (ratio > 2.00) { nr = 1; nz = 2; }
        else if (ratio > 0.50) { nr = 1; nz = 1; }
        else if (ratio > 0.25) { nr = 2; nz = 1; }
        else                   { nr = 3; nz = 1; }
        for (int64_t k = 1; k <= nmaxr; k++){
            // C1URFAC = C1 / (RM(K+1)**2 - RM(K)**2)
            double const c1urfac = c1 / (rm[k] * rm[k] - rm[k - 1] * rm[k - 1]);
            for (int64_t jz = 1; jz <= nmaxz; jz++){
                double const z0 = zm[jz];            // ZM(JZ+1)
                for (int64_t ir = 1; ir <= nmaxr1; ir++){
                    double er1, ez1;
                    l = l + 1;
                    trv_gaus(nr, nz, rm[ir - 1], z0, rm[k - 1], rm[k], zm[0], zm[1],
                             nbunches, distadjbeam, &er1, &ez1);
                    ers[l - 1] = c1urfac * er1;
                    ezs[l - 1] = c1urfac * ez1;
                }
            }
        }
    } else {
        for (int64_t k = 1; k <= nmaxr; k++){
            double const rsk = sqrt(rssq[k - 1]);   // RSK = SQRT(RSSQ(K))
            for (int64_t jz = 1; jz <= nmaxz; jz++){
                double const z0 = zm[jz];
                for (int64_t ir = 1; ir <= nmaxr1; ir++){
                    double er1, ez1;
                    l = l + 1;
                    trv_flds(rm[ir - 1], z0, rsk, halfdzbeam, nbunches, distadjbeam, &er1, &ez1);
                    ers[l - 1] = c1 * er1;
                    ezs[l - 1] = c1 * ez1;
                }
            }
        }
    }
    free(rm);
    free(zm);
}


// SUBROUTINE SCHEFF(DLEN). indx[ngood]: particle rows in TRAVEL order. Returns 0, or a
// negative code if a mesh index left its array (TRAVEL would read out of bounds there).
// nkilled[0] counts particles stopped by the longitudinal impulse.
int64_t trv_scheff(ParticlesData part, int64_t const* indx, int64_t const ngood,
                   double const dlen, double const p0, double const mass, double const wavel,
                   int64_t const nmaxr, int64_t const nmaxz, double const dr, double const dz,
                   double const* rssq, double const* zzs, double const* ers, double const* ezs,
                   double const xc, double const yc, double const dphic,
                   double const x2c, double const y2c, double const rq,
                   int64_t const nbunches, double const distadjbeam, int64_t const dcbeam,
                   int64_t const nelm, int64_t* nkilled){
    nkilled[0] = 0;
    if ((dlen <= 0) || (ngood <= 1)) return 0;

    double const beta0 = p0 / sqrt(p0 * p0 + mass * mass);   // BETA0
    double const bg0 = p0 / mass;                             // BG0
    double const gamma0 = bg0 / beta0;                        // GAMMA0 = BG0 / BETA0
    double const bl0 = beta0 * wavel;
    double const dzdphi = -(bl0 / TRV_TWOPI);
    int64_t const nmaxr1 = nmaxr + 1;
    int64_t const nmaxz1 = nmaxz + 1;
    double const zmax = (double) nmaxz * dz;                  // ZMAX = NMAXZ * DZ
    double const zoffset = zmax / 2.0;                        // ZOFFSET = ZMAX / 2
    double const dphi = dz / dzdphi;
    double const phioffset = zoffset / dzdphi;
    double const rmax = (double) nmaxr * dr;
    double const c0 = 1e-16 * TRV_CLIGHT2 / TRV_Q0;           // C0 = 1D-16 * CLIGHT2 / Q0

    double const varx = x2c - xc * xc;                        // VARX = X2C - XC**2
    double const vary = y2c - yc * yc;
    double epsq;
    if ((varx != 0) && (vary != 0)) epsq = sqrt(varx / vary);
    else epsq = 1.0;
    double const epsqi = 1.0 / epsq;
    double const xfac = 2.0 / (epsq + 1.0);
    double const yfac = epsq * xfac;

    int64_t const naa = nmaxr * nmaxz, ne = nmaxr1 * nmaxz1;
    double* aa = (double*) calloc(naa, sizeof(double));
    double* er = (double*) calloc(ne, sizeof(double));
    double* ez = (double*) calloc(ne, sizeof(double));
    int64_t* ismax = (int64_t*) calloc(nmaxz, sizeof(int64_t));
    int64_t* iemax = (int64_t*) calloc(nmaxz1, sizeof(int64_t));
    double* radius = (double*) malloc(sizeof(double) * ngood);
    int64_t status = 0;

    // ---- RAYCALC24B: charge deposition
    int32_t totcharge = 0;                                    // INTEGER TOTCHARGE
    for (int64_t ng = 1; ng <= ngood; ng++){
        int64_t const nr = indx[ng - 1];
        double const chargestate = ParticlesData_get_charge_ratio(part, nr);
        totcharge = (int32_t)((double) totcharge + chargestate);   // INTEGER = INTEGER + REAL
        double const x = ParticlesData_get_x(part, nr);
        double const y = ParticlesData_get_y(part, nr);
        double const phi = ParticlesData_get_zeta(part, nr);
        // RSQ1 = (CORD(1,NR) - XC)**2 * EPSQI + (CORD(3,NR) - YC)**2 * EPSQ
        double const rsq1 = (x - xc) * (x - xc) * epsqi + (y - yc) * (y - yc) * epsq;
        double const r1 = sqrt(rsq1);
        radius[ng - 1] = r1;
        if ((r1 >= rmax) || (fabs(dphic - phi) >= fabs(phioffset))) continue;
        // NaN passes the test above (Q16): TRAVEL then reads RSSQ(-2**31+1) and crashes
        if (!(r1 / dr < (double) nmaxr)){ status = -1; continue; }
        int64_t const ir = (int64_t)(r1 / dr) + 1;           // IR = INT(R1/DR) + 1
        int64_t i1;
        if (rsq1 < rssq[ir - 1]){ i1 = ir - 1; if (i1 == 0) i1 = ir; }
        else                    { i1 = ir + 1; if (i1 == nmaxr1) i1 = ir; }
        double const dphi1 = phi - dphic + phioffset;        // DPHI1
        if (!(dphi1 / dphi >= 0.0 && dphi1 / dphi < (double) nmaxz)){ status = -1; continue; }
        int64_t const jz = (int64_t)(dphi1 / dphi) + 1;      // JZ = INT(DPHI1/DPHI) + 1
        int64_t j1;
        if (dphi1 > zzs[jz - 1]){ j1 = jz - 1; if (j1 == 0) j1 = jz; }
        else                    { j1 = jz + 1; if (j1 == nmaxz1) j1 = jz; }
        double a, b, c, d;
        if (i1 != ir){ a = (rsq1 - rssq[i1 - 1]) / (rssq[ir - 1] - rssq[i1 - 1]); b = 1.0 - a; }
        else         { a = 1.0; b = 0.0; }
        if (j1 != jz){ c = (dphi1 - zzs[j1 - 1]) / (zzs[jz - 1] - zzs[j1 - 1]); d = 1.0 - c; }
        else         { c = 1.0; d = 0.0; }
        int64_t shiftk = (jz - 1) * nmaxr;
        aa[shiftk + ir - 1] = aa[shiftk + ir - 1] + a * c * chargestate;
        aa[shiftk + i1 - 1] = aa[shiftk + i1 - 1] + b * c * chargestate;
        shiftk = (j1 - 1) * nmaxr;
        aa[shiftk + ir - 1] = aa[shiftk + ir - 1] + a * d * chargestate;
        aa[shiftk + i1 - 1] = aa[shiftk + i1 - 1] + b * d * chargestate;
    }

    // ---- ISMAX, IEMAX
    for (int64_t jz = 1; jz <= nmaxz; jz++){
        int64_t const l = (jz - 1) * nmaxr;
        ismax[jz - 1] = 0;
        for (int64_t k = nmaxr; k >= 1; k--){
            if (aa[l + k - 1] != 0){ ismax[jz - 1] = k; break; }
        }
    }
    iemax[0] = ismax[0] + 1;
    for (int64_t jz = 2; jz <= nmaxz; jz++){
        iemax[jz - 1] = (ismax[jz - 2] > ismax[jz - 1] ? ismax[jz - 2] : ismax[jz - 1]) + 1;
    }
    iemax[nmaxz1 - 1] = ismax[nmaxz - 1] + 1;

    // ---- field at the mesh nodes: superposition of the tabulated ring fields
    for (int64_t js = 1; js <= nmaxz; js++){
        for (int64_t is = 1; is <= ismax[js - 1]; is++){
            double const a1 = aa[(js - 1) * nmaxr + is - 1];
            if (a1 == 0) continue;
            int64_t const l = (is - 1) * nmaxr1 * nmaxz;
            for (int64_t je = 1; je <= js; je++){
                int64_t const k1 = l + (js - je) * nmaxr1;
                int64_t const n1 = (je - 1) * nmaxr1;
                int64_t const iem = iemax[je - 1];
                if (iem > 1){
                    for (int64_t ie = 1; ie <= iem; ie++){
                        int64_t const n = n1 + ie, k = k1 + ie;
                        er[n - 1] = er[n - 1] + a1 * ers[k - 1];
                        ez[n - 1] = ez[n - 1] - a1 * ezs[k - 1];
                    }
                }
            }
            for (int64_t je = js + 1; je <= nmaxz1; je++){
                int64_t const k1 = l + (je - (js + 1)) * nmaxr1;
                int64_t const n1 = (je - 1) * nmaxr1;
                int64_t const iem = iemax[je - 1];
                if (iem > 1){
                    for (int64_t ie = 1; ie <= iem; ie++){
                        int64_t const n = n1 + ie, k = k1 + ie;
                        er[n - 1] = er[n - 1] + a1 * ers[k - 1];
                        ez[n - 1] = ez[n - 1] + a1 * ezs[k - 1];
                    }
                }
            }
        }
    }

    // ---- RAYCALC24C: kicks
    double const c3 = dlen / (bg0 * bg0);                     // C3 = DLEN / BG0**2
    double const c5 = 1.0 / (gamma0 * (gamma0 + 1.0));        // C5
    for (int64_t ng = 1; ng <= ngood; ng++){
        int64_t const nr = indx[ng - 1];
        double r1 = radius[ng - 1];
        double const x = ParticlesData_get_x(part, nr);
        double const y = ParticlesData_get_y(part, nr);
        double const phi = ParticlesData_get_zeta(part, nr);
        double const z1 = dzdphi * (phi - dphic);             // Z1 = DZDPHI * (CORD(5,NR) - DPHIC)
        double const z1beam = gamma0 * z1;
        if (r1 < 1e-10) r1 = 1e-10;
        double const xor_ = (x - xc) * xfac / r1;             // XOR
        double const yor_ = (y - yc) * yfac / r1;
        double const chargestate = ParticlesData_get_charge_ratio(part, nr);
        double const m1 = ParticlesData_get_chi(part, nr);
        double const c4 = dlen * (chargestate * TRV_Q0);      // C4 = DLEN * (CHARGESTATE * Q0)
        double const val = (chargestate * TRV_Q0) / m1;       // VAL
        double crp, cen = 0.0;
        if ((r1 < rmax) && (fabs(z1) < zoffset)){
            double const rb = r1 / dr;
            if (!(rb >= 0.0 && (z1 + zoffset) / dz >= 0.0)){ status = -2; continue; }
            double const a = fmod(rb, 1.0);                   // MOD(RB, 1.D0)
            double const b = 1.0 - a;
            double const zb = (z1 + zoffset) / dz;
            double const c = fmod(zb, 1.0);
            double const d = 1.0 - c;
            int64_t const ii = (int64_t) rb + 1;
            int64_t const ij = (int64_t) zb;
            int64_t const l = ii + ij * nmaxr1;
            int64_t const m = l + nmaxr1;
            if (l < 1 || m + 1 > ne){ status = -2; continue; }
            // CRP = C3 * VAL * (D*(A*ER(L+1)+B*ER(L)) + C*(A*ER(M+1)+B*ER(M)))
            crp = c3 * val * (d * (a * er[l] + b * er[l - 1]) + c * (a * er[m] + b * er[m - 1]));
            if (!dcbeam){
                cen = c4 * (d * (a * ez[l] + b * ez[l - 1]) + c * (a * ez[m] + b * ez[m - 1]));
            }
        } else {
            double const rsq1 = r1 * r1;
            double dist = sqrt(z1beam * z1beam + rsq1);
            double dist3 = dist * dist * dist;
            double rod3 = r1 / dist3;
            double zod3 = 0.0;
            if (!dcbeam) zod3 = z1beam / dist3;
            for (int64_t nb = 1; nb <= nbunches; nb++){
                double const distbunch = (double) nb * distadjbeam;
                double s = z1beam + distbunch;
                dist = sqrt(s * s + rsq1);
                dist3 = dist * dist * dist;
                rod3 = rod3 + r1 / dist3;
                if (!dcbeam) zod3 = zod3 + s / dist3;
                s = z1beam - distbunch;
                dist = sqrt(s * s + rsq1);
                dist3 = dist * dist * dist;
                rod3 = rod3 + r1 / dist3;
                if (!dcbeam) zod3 = zod3 + s / dist3;
            }
            // CRP = C3 * VAL * RQ * (Q0 * TOTCHARGE) * C0 * ROD3
            crp = c3 * val * rq * (TRV_Q0 * (double) totcharge) * c0 * rod3;
            if (!dcbeam) cen = c4 * rq * (TRV_Q0 * (double) totcharge) * c0 * zod3;
        }
        if (!dcbeam){
            double const p1 = p0 * (1.0 + ParticlesData_get_delta(part, nr));
            double const w1 = sqrt(m1 * m1 + p1 * p1) - m1;   // W1 = ENERGY(NR)
            if (w1 + cen <= 0){                               // KILLPARTICLE
                ParticlesData_set_px(part, nr, 0.0);
                ParticlesData_set_py(part, nr, 0.0);
                ParticlesData_set_zeta(part, nr, 0.0);
                ParticlesData_set_delta(part, nr, -1.0);
                ParticlesData_set_state(part, nr, XTRAVEL_SC_LOST);
                ParticlesData_set_at_element(part, nr, nelm);
                nkilled[0] = nkilled[0] + 1;
                continue;
            }
            double const devn = 1.0 - c5 * cen / w1;          // DEVN = 1.D0 - C5*CEN/W1
            ParticlesData_set_px(part, nr, ParticlesData_get_px(part, nr) * devn + crp * xor_);
            ParticlesData_set_py(part, nr, ParticlesData_get_py(part, nr) * devn + crp * yor_);
            double const wn = w1 + cen;
            double const pn = sqrt(wn * (2.0 * m1 + wn));     // AMOMENT(W1 + CEN, CORD(9,NR))
            ParticlesData_set_delta(part, nr, (pn - p0) / p0);   // CORD(6,NR) = (P1 - P0) / P0
        } else {
            ParticlesData_set_px(part, nr, ParticlesData_get_px(part, nr) + crp * xor_);
            ParticlesData_set_py(part, nr, ParticlesData_get_py(part, nr) + crp * yor_);
        }
    }

    free(aa); free(er); free(ez); free(ismax); free(iemax); free(radius);
    return status;
}


// SUBROUTINE CLASCH(DLEN) (Spacecharges_mod.f90, d452ecc): point-to-point Coulomb's law (card 24
// with a negative current). rows: all NORAYS rows in TRAVEL's order (dead ones included: Z is
// computed for every row); fx, fy, fz, z: scratch arrays of length norays. Sequential, in TRAVEL's
// order (the pair loop accumulates FX(IJ) in II order). Returns the number of particles killed.
int64_t trv_clasch(ParticlesData part, int64_t const* rows, int64_t const norays,
                   double const dlen, double const p0, double const mass,
                   double const twopifreq, double const freq, double const xc, double const yc,
                   double const dphic, int64_t const ngood, double const dschmin,
                   double const ibeam, int64_t const nelm,
                   double* fx, double* fy, double* fz, double* z){
    if (dlen <= 0) return 0;
    double const beta = p0 / sqrt(p0 * p0 + mass * mass);    // BETA = P0 / SQRT(P0**2 + MASS**2)
    double const gamma2 = 1.0 / (1.0 - beta * beta);         // GAMMA2 = 1. / (1. - BETA**2)
    double const vz = beta * TRV_CLIGHT;
    double const dt = dlen / vz;
    double const dzdphi = -vz / twopifreq;
    for (int64_t ii = 0; ii < norays; ii++){
        z[ii] = ParticlesData_get_zeta(part, rows[ii]) * dzdphi;   // Z(II) = CORD(5,II) * DZDPHI
    }
    double const zc = dphic * dzdphi;
    double dmin;
    if (dschmin <= 0){
        double xmax = -1.e10, ymax = -1.e10, zmax = -1.e10;
        for (int64_t ii = 0; ii < norays; ii++){
            int64_t const r = rows[ii];
            if (ParticlesData_get_state(part, r) > 0){
                if (fabs(ParticlesData_get_x(part, r) - xc) > xmax)
                    xmax = fabs(ParticlesData_get_x(part, r) - xc);
                if (fabs(ParticlesData_get_y(part, r) - yc) > ymax)
                    ymax = fabs(ParticlesData_get_y(part, r) - yc);
                if (fabs(z[ii] - zc) > zmax) zmax = fabs(z[ii] - zc);
            }
        }
        dmin = xmax;
        if (ymax < dmin) dmin = ymax;
        if (zmax < dmin) dmin = zmax;
        dmin = 2.0 * dmin / pow((double) ngood, 0.3333333);    // 2.*DMIN/((REAL(NGOOD))**0.3333333)
    } else {
        dmin = dschmin;
    }
    for (int64_t ii = 0; ii < norays; ii++){ fx[ii] = 0.0; fy[ii] = 0.0; fz[ii] = 0.0; }
    double const beta2 = beta * beta;
    for (int64_t ii = 0; ii < norays - 1; ii++){
        int64_t const ri = rows[ii];
        if (ParticlesData_get_state(part, ri) <= 0) continue;
        double const xi = ParticlesData_get_x(part, ri);
        double const yi = ParticlesData_get_y(part, ri);
        for (int64_t ij = ii + 1; ij < norays; ij++){
            int64_t const rj = rows[ij];
            if (ParticlesData_get_state(part, rj) <= 0) continue;
            double const dx = ParticlesData_get_x(part, rj) - xi;
            double const dy = ParticlesData_get_y(part, rj) - yi;
            double const dz = z[ij] - z[ii];
            double const dist2 = dx * dx + dy * dy + dz * dz;
            double dist = sqrt(dist2);
            if (dist < dmin) dist = dmin;
            double const q = dz / dist;
            double const s2psi = 1.0 - q * q;                 // 1. - (DZ / DIST)**2
            double const paren = 1.0 - (beta2 * s2psi);       // 1. - (BETA**2 * S2PSI)
            double const qsp = sqrt(paren);
            double const qsp3 = qsp * qsp * qsp;
            double const invdist3 = 1.0 / (dist * dist2 * qsp3);
            fx[ij] = fx[ij] + invdist3 * dx;
            fx[ii] = fx[ii] - invdist3 * dx;
            fy[ij] = fy[ij] + invdist3 * dy;
            fy[ii] = fy[ii] - invdist3 * dy;
            fz[ij] = fz[ij] + invdist3 * dz;
            fz[ii] = fz[ii] - invdist3 * dz;
        }
    }
    double const qmacro = ibeam / (freq * (double) norays);  // Q = IBEAM / (FREQ * NORAYS)
    double const xmks = TRV_CLIGHT2 * 1.e-7;
    double const xql = qmacro * xmks / gamma2;
    double const xqt = xql / gamma2;
    double const units = TRV_CLIGHT * 1.e-9 / TRV_Q0;
    double const dtbyp0 = dt / p0 * units;
    int64_t nkilled = 0;
    for (int64_t ii = 0; ii < norays; ii++){
        int64_t const r = rows[ii];
        if (ParticlesData_get_state(part, r) <= 0) continue;
        double const c8 = ParticlesData_get_charge_ratio(part, r);
        double const fxi = xqt * (TRV_Q0 * c8) * fx[ii];
        double const fyi = xqt * (TRV_Q0 * c8) * fy[ii];
        double const fzi = xql * (TRV_Q0 * c8) * fz[ii];
        double const mr = mass / ParticlesData_get_chi(part, r);
        ParticlesData_set_px(part, r, ParticlesData_get_px(part, r) + mr * dtbyp0 * fxi);
        ParticlesData_set_py(part, r, ParticlesData_get_py(part, r) + mr * dtbyp0 * fyi);
        double const d6 = ParticlesData_get_delta(part, r) + dtbyp0 * fzi;
        ParticlesData_set_delta(part, r, d6);
        if (d6 <= -1){                                        // KILLPARTICLE
            ParticlesData_set_px(part, r, 0.0);
            ParticlesData_set_py(part, r, 0.0);
            ParticlesData_set_zeta(part, r, 0.0);
            ParticlesData_set_delta(part, r, -1.0);
            ParticlesData_set_state(part, r, XTRAVEL_SC_LOST);
            ParticlesData_set_at_element(part, r, nelm);
            nkilled++;
        }
    }
    return nkilled;
}

#endif /* XTRAVEL_SCHEFF_TRV_H */
