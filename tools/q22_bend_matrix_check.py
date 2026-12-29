"""Q22 check: the matrix branch of TRAVEL's BEND (field index N /= 0) against the textbook sector
bend, for d452ecc and for a fixed TRAVEL build.

usage: python3 tools/q22_bend_matrix_check.py <fixed travel executable>

Six paraxial particles (0, x, x', y, y', dp = 1e-4) through one 0.5 m bend, rho0 = 1 m, NS = 1,
no fringe. N = 0.5 focuses both planes with k = h/sqrt(2). Also N = 1e-9 (matrix branch) against
N = 0 (exact branch) in the fixed build. Scratch in reference/runs/q22.
"""
import math, shutil, sys
from dataclasses import replace
from pathlib import Path
import numpy as np
from xtravel.io import read_dat, write_dat
from xtravel.reference.fortran import run_travel
from xtravel.constants import GEVC, Q0
W = Path.home() / 'cern/xSuite/xtravel/reference/runs/q22'
shutil.rmtree(W, ignore_errors=True); W.mkdir(parents=True)
B = Path.home() / 'cern/xSuite/xtravel/reference/build'
EXE = {'old d452ecc': B / 'd452ecc/src/travel', 'fixed': Path(sys.argv[1])}
tmpl = read_dat(Path.home() / 'cern/travel/tests/dtl/BEAM10.DAT')
a = 1e-4
rows = [[0, 0, 0, 0, 0, 0], [a, 0, 0, 0, 0, 0], [0, a, 0, 0, 0, 0], [0, 0, a, 0, 0, 0],
        [0, 0, 0, a, 0, 0], [0, 0, 0, 0, 0, a]]
cord = np.zeros((len(rows), 9)); cord[:, :6] = rows
cord[:, 7] = tmpl.charge; cord[:, 8] = tmpl.mass
beam = replace(tmpl, cord=cord); write_dat(W / 'in.dat', beam)
L, Bkg = 0.5, -2.5
rho0 = (beam.p0 * GEVC) / (Bkg * 0.1 * beam.charge * Q0); h = 1 / rho0

def run(exe, n, tag):
    deck = W / f'{tag}.txt'
    deck.write_text(f"23 1;\n4 {L} {Bkg} {n} 0;\n")
    r = run_travel(exe, W / 'in.dat', deck, W / tag)
    assert r.returncode == 0, r.stdout[-800:]
    return read_dat(W / tag / 'BEAMT.DAT').cord

def analytic(n):
    out = np.zeros((len(rows), 4))
    for i, (x, xp, y, yp, _, d) in enumerate(rows):
        kx, ky = h * math.sqrt(1 - n), h * math.sqrt(n)
        c, s = math.cos(kx * L), math.sin(kx * L)
        out[i, 0] = c * x + s / kx * xp + h * (1 - c) / kx**2 * d
        out[i, 1] = -kx * s * x + c * xp + h * s / kx * d
        cy, sy = math.cos(ky * L), math.sin(ky * L)
        out[i, 2] = cy * y + sy / ky * yp
        out[i, 3] = -ky * sy * y + cy * yp
    return out

print(f"rho0 = {rho0:.4f} m, bend angle {math.degrees(L * h):.1f} deg; particles: 0, x, x', y, y', dp = 1e-4")
ref = analytic(0.5)
for name, exe in EXE.items():
    c = run(exe, 0.5, name.split()[0] + '_n05')
    err = np.abs(c[:, :4] - ref).max(axis=0)
    print(f"N = 0.5, {name:12s}: max |TRAVEL - textbook matrix| x {err[0]:.1e} m, x' {err[1]:.1e}, "
          f"y {err[2]:.1e} m, y' {err[3]:.1e}  (amplitudes 1e-4)")
    if name == 'old d452ecc':
        print("   x-particle: x_out =", f"{c[1, 0]:.3e}", "expected", f"{ref[1, 0]:.3e}",
              "; x'-particle: x_out =", f"{c[2, 0]:.3e}", "expected", f"{ref[2, 0]:.3e}")
e = run(EXE['fixed'], 0, 'n0'); m = run(EXE['fixed'], 1e-9, 'n1e-9')
print(f"fixed build, N = 1e-9 (matrix) vs N = 0 (exact): max diff {np.abs(e[:, :4] - m[:, :4]).max():.1e} (second-order terms ~ a^2/rho = {a*a*h:.0e})")
