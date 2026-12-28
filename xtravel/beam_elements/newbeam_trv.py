# Copyright 2026 Piotr Skowronski
# SPDX-License-Identifier: Apache-2.0
"""Card 87: a new beam read from a .DAT file in the middle of the deck (RayRun CASE (87), D41).

DATREAD replaces CORD, NORAYS and the header values P0, PHI0, FREQ, MASS, CHARGE; WAVEL, TWOPIFREQ
and HE1 stay until a card 2. FLAGDEAD then marks the dead particles, ADJOURNINDX rebuilds the index.
Not ISPHYSICAL: no AVGOUTPUT follows. The particle count can change, which an ``xt.Line`` cannot
do: the element works only in ``xtravel.lattice.track_cards``, which swaps in ``new_particles()``.
"""
from __future__ import annotations

from pathlib import Path

from ..io import flag_dead, read_dat


class NewBeamTrv:
    iscollective = True
    isthick = False
    length = 0.0

    def __init__(self, path: str | Path, state):
        self.path = Path(path)
        self.state = state
        self.beam = flag_dead(read_dat(self.path))

    def new_particles(self, context=None):
        """The new beam as TRAVEL-frame particles; also loads its header into the shared state."""
        from ..coords import particles_from_beam
        b = self.beam
        if self.state.freq_derived is None:         # WAVEL, TWOPIFREQ stay (until a card 2)
            self.state.freq_derived = self.state.freq
        self.state.mass, self.state.charge = b.mass, b.charge
        self.state.freq, self.state.phi0 = b.freq, b.phi0
        return particles_from_beam(b, context=context)

    def track(self, particles):
        raise NotImplementedError(
            "card 87 (new beam from a file) changes the particle count: use "
            "xtravel.lattice.track_cards, not an xt.Line (D41)")
