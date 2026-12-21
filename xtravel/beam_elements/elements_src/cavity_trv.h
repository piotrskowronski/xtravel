// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// CavityTrvKick: the per-particle loop RAYCALC22 of TRAVEL's SUBROUTINE CAVITY (Cavity.f90,
// commit d452ecc; card 22, thin buncher gap). The synchronous quantities (NEWP0, phase offset,
// BETA0, E0T, CAY2) are computed by xtravel.CavityTrv in Python, in TRAVEL's order of
// operations, and passed as fields; P0 = NEWP0 is set for all particles afterwards, also in
// Python. Here p0c is still the old P0.
//
// TRAVEL frame (D12): x, px = x', y, py = y', zeta = phase, delta = CORD(6),
// charge_ratio = CORD(8), chi = CORD(9).

#ifndef XTRAVEL_CAVITY_TRV_H
#define XTRAVEL_CAVITY_TRV_H

#include <math.h>
#include "xtravel/headers/trv_common.h"
#include "xtravel/headers/trv_particles.h"


GPUFUN
void CavityTrvKick_track_local_particle(CavityTrvKickData el, LocalParticle* part0){
    double const newp0 = CavityTrvKickData_get_newp0(el);
    double const gvolt = CavityTrvKickData_get_gvolt(el);         // GVOLT = VOLT * 1.D-9
    double const harm = (double) CavityTrvKickData_get_harm(el);  // INTEGER HARM
    double const phase_offset = CavityTrvKickData_get_phase_offset(el);  // RFPHI or DPHI
    double const beta0 = CavityTrvKickData_get_beta0(el);
    double const cay2 = CavityTrvKickData_get_cay2(el);
    double const twopie0t = CavityTrvKickData_get_twopie0t(el);
    int64_t const nelm = CavityTrvKickData_get_nelm(el);

    START_PER_PARTICLE_BLOCK(part0, part);
        if (LocalParticle_get_state(part) > 0){   // loop over INDX(1:NGOOD), alive particles
            double const chargestate = LocalParticle_get_charge_ratio(part);  // CORD(8,NR)
            double const m1 = LocalParticle_get_chi(part);                    // CORD(9,NR)
            double const p0 = LocalParticle_get_p0c(part);
            double const x = LocalParticle_get_x(part);
            double const y = LocalParticle_get_y(part);
            double p1 = p0 * (1.0 + LocalParticle_get_delta(part));   // P1 = P0*(1.D0+CORD(6,NR))
            // W1 = ENERGY(NR) = SQRT(CORD(9,IRUN)**2 + P1**2) - CORD(9,IRUN) (Beam_mod.f90:228)
            double const w1 = sqrt(m1 * m1 + p1 * p1) - m1;
            double const bg = p1 / m1;                                  // BG = P1 / M1
            double const bgx = bg * LocalParticle_get_px(part);         // BGX = BG * CORD(2,NR)
            double const bgy = bg * LocalParticle_get_py(part);
            // ALPHA = RFPHI + HARM*CORD(5,NR)  or  HARM*CORD(5,NR) + DPHI (addition commutes)
            double const alpha = harm * LocalParticle_get_zeta(part) + phase_offset;
            // ARG = 0.25D0 * CAY2 * (CORD(1,NR)**2 + CORD(3,NR)**2)
            double const arg = 0.25 * cay2 * (x * x + y * y);
            // XI0 = 1.D0 + ARG*(1.D0 + ARG*(0.25D0 + ARG/36.D0))
            double const xi0 = 1.0 + arg * (1.0 + arg * (0.25 + arg / 36.0));
            // DW = CHARGESTATE * GVOLT * COS(ALPHA) * XI0
            double const dw = chargestate * gvolt * cos(alpha) * xi0;
            double const wf = w1 + dw;                                  // WF = W1 + DW
            if (wf <= 0){                       // 'STOPPED IN BUNCHER CAVITY'
                TrvParticle_kill(part, nelm);
            }
            else {
                double const wfm = wf / m1;                             // WFM = WF / M1
                double const bgf = sqrt(wfm * (2.0 + wfm));             // BGF
                double const wav = w1 + 0.5 * dw;                       // WAV = W1 + 0.5D0*DW
                double const wavm = wav / m1;
                double const gammav = wavm + 1.0;
                double const bgav = sqrt(wavm * (2.0 + wavm));
                double const betav = bgav / gammav;
                double const con = twopie0t * chargestate / m1;         // CON
                double const xi1okr = 0.5 + arg * (0.25 + arg / 24.0);  // XI1OKR
                // DEL = -CON * SIN(ALPHA) * XI1OKR * (1.D0 - BETAV*BETA0) / BETAV
                // (unary minus of the whole term; negation is exact)
                double const del = -(con * sin(alpha) * xi1okr * (1.0 - betav * beta0) / betav);
                // CORD(2,NR) = (BGX + DEL*CORD(1,NR)) / BGF, same for y
                LocalParticle_set_px(part, (bgx + del * x) / bgf);
                LocalParticle_set_py(part, (bgy + del * y) / bgf);
                // P1 = AMOMENT(WF, M1) = SQRT(ENERGY * (2.D0*RESTMASS + ENERGY))
                p1 = sqrt(wf * (2.0 * m1 + wf));
                // CORD(6,NR) = (P1 - NEWP0) / NEWP0  (raw: TRAVEL frame keeps no derived values)
                LocalParticle_set_delta(part, (p1 - newp0) / newp0);
            }
        }
    END_PER_PARTICLE_BLOCK;
}

#endif /* XTRAVEL_CAVITY_TRV_H */
