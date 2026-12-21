// copyright ################################# //
// This file is part of the Xtravel package.   //
// Licensed under the Apache License 2.0.      //
// ########################################### //
//
// Particle helpers shared by *Trv kernels (TRAVEL frame, D12). Include after the
// LocalParticle API (i.e. from an element source).

#ifndef XTRAVEL_TRV_PARTICLES_H
#define XTRAVEL_TRV_PARTICLES_H

#define XTRAVEL_LOST_TRV (-380)   // xtravel.coords.LOST_TRV

// SUBROUTINE KILLPARTICLE (Beam_mod.f90:35-100): keeps x and y; x' = y' = phase = 0,
// dp = -1, CORD(7) = NELM. Raw setters: nothing derived is recomputed for a lost particle.
GPUFUN
void TrvParticle_kill(LocalParticle* part, int64_t const nelm){
    LocalParticle_set_px(part, 0.0);       // CORD(2,NR) = 0.0D0
    LocalParticle_set_py(part, 0.0);       // CORD(4,NR) = 0.0D0
    LocalParticle_set_zeta(part, 0.0);     // CORD(5,NR) = 0.0D0
    LocalParticle_set_delta(part, -1.0);   // CORD(6,NR) = -1.0D0
    LocalParticle_set_state(part, XTRAVEL_LOST_TRV);   // CORD(7,NR) = NELM
    LocalParticle_set_at_element(part, nelm);
}

#endif /* XTRAVEL_TRV_PARTICLES_H */
