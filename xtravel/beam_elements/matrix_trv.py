# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 14 (arbitrary matrix, one row per card), RayRun RAYCALC14 (d452ecc)."""
import numpy as np

from .cavity_trv import TrvState

COLUMNS = ("x", "px", "y", "py", "zeta", "delta")      # CORD(1:6) in the TRAVEL frame (D12)


class MatrixRowTrv:
    """Card 14: CORD(NROW) = sum_i R(NROW, i) CORD(i) [+ sum_{i <= j} T(NROW, i, j) CORD(i) CORD(j)
    if SEC (card 17) and the card has the second-order words], for the alive particles in row order:

        IF (PRETYPE /= 14) RAY2(1:6) = CORD(1:6,NR)
        RAY2(NROW) = 0.; DO II: RAY2(NROW) = RAY2(NROW) + RAY(II)*DATA(I+II)
        IF (SEC .AND. DATA(I+8) == 0.) DO II; DO IJ = II,6: RAY2(NROW) += RAY(II)*RAY(IJ)*DATA(IPL)
        IF (NEXTYPE /= 14) CORD(1:6,NR) = RAY2(1:6)

    RAY2 is one 6-vector of RAYRUN, not one per particle (Q36): along consecutive card-14 rows the
    rows set by the earlier cards hold the values of the last particle of the previous card, and
    the last card writes them into every particle. Reproduced: ``state.ray2`` carries RAY2 from
    card to card. PRETYPE is the type of the last executed ISPHYSICAL card, NEXTYPE the type of the
    next ISPHYSICAL card in the deck (``lattice``). ISPHYSICAL, no ADDPHYSICAL, no aperture."""

    iscollective = True
    isthick = False

    def __init__(self, data, state: TrvState, first: bool, last: bool, second_order: bool):
        self.nrow = int(data[7])
        self.r = [float(v) for v in data[1:7]]
        self.t = [float(v) for v in data[9:30]]
        self.first, self.last, self.second_order = bool(first), bool(last), bool(second_order)
        self.state = state

    def track(self, particles):
        ctx = particles._context
        get = lambda n: np.asarray(ctx.nparray_from_context_array(getattr(particles, n)))
        order = np.argsort(get("particle_id"), kind="stable")   # NR = 1, NORAYS
        rows = order[get("state")[order] > 0]                    # CYCLE dead particles
        st = self.state
        if st.ray2 is None:
            st.ray2 = np.zeros(6)                                # RAYRUN local, -finit-local-zero
        if len(rows) == 0:
            return
        ray = np.stack([get(c)[rows] for c in COLUMNS], axis=1)
        ray2 = ray.copy() if self.first else np.tile(st.ray2, (len(rows), 1))
        acc = np.zeros(len(rows))                                # RAY2(NROW) = 0.
        with np.errstate(all="ignore"):
            for ii in range(6):
                acc = acc + ray[:, ii] * self.r[ii]
            if self.second_order:
                ipl = 0
                for ii in range(6):
                    for ij in range(ii, 6):
                        acc = acc + ray[:, ii] * ray[:, ij] * self.t[ipl]
                        ipl += 1
        ray2[:, self.nrow - 1] = acc
        st.ray2 = ray2[-1].copy()                                # left by the last particle
        if self.last:
            for k, c in enumerate(COLUMNS):
                v = get(c).copy()
                v[rows] = ray2[:, k]
                # raw arrays, as the C kernels' setters: the Python `delta` setter recomputes the
                # derived quantities and leaves NaN values out (TRAVEL keeps them)
                getattr(particles, "_" + c if c == "delta" else c)[:] = ctx.nparray_to_context_array(v)
