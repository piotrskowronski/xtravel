# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""A beam state recorded while tracking card by card (``lattice.track_cards``); compared with
TRAVEL's dumps by ``xtravel.reference.compare``."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Snapshot:
    """One beam state. ``key`` identifies the same state on both sides:
    (ncard, kind, isc) as in TRACKDUMP.BIN (kind 0 initial, 1 after card, 2/3 before/after SC)."""
    key: tuple
    cord: np.ndarray
    scalars: dict = field(default_factory=dict)
    ntype: int = 0

    @property
    def label(self) -> str:
        ncard, kind, isc = self.key
        return {0: "initial", 1: f"card {ncard}"}.get(
            kind, f"card {ncard} SC{isc} {'pre' if kind == 2 else 'post'}")
