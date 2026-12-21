# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Locations of the external lattice repositories (read-only)."""
from __future__ import annotations

import os
from pathlib import Path

LINAC4_NAME = "Model_Repository_al_oct2012"
# CERNBox folder; mounted as /box, or synced to an external disk at /mnt/boxext
LINAC4_CANDIDATES = [Path("/box/Public/L4") / LINAC4_NAME,
                     Path("/mnt/boxext/Public/L4") / LINAC4_NAME]


def linac4_repository() -> Path:
    """The LINAC4 TRAVEL model repository: ``$XTRAVEL_LINAC4_REPO`` if set, else the first of
    ``LINAC4_CANDIDATES`` that exists. Raises FileNotFoundError if none does."""
    env = os.environ.get("XTRAVEL_LINAC4_REPO")
    for p in ([Path(env)] if env else []) + LINAC4_CANDIDATES:
        if p.is_dir():
            return p
    raise FileNotFoundError(f"LINAC4 repository not found (tried {LINAC4_CANDIDATES}; set "
                            "XTRAVEL_LINAC4_REPO)")
