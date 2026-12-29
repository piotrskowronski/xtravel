# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Comparison with the Fortran TRAVEL reference (M7, D44): building and running TRAVEL
(``fortran``), reading its dumps and comparing beams (``compare``), the validation harness
(``validate``), an independent NumPy RF-gap model (``rf_gap_reference``) and the locations of the
lattice repositories (``repos``). The modelling code (``xtravel`` itself) never imports this
subpackage: xtravel models and tracks without gfortran or the TRAVEL tree."""
