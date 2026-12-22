"""TRAVEL constants (default, bit-exact port) and the CODATA switch (M4, D24)."""
import json
import os
import subprocess
import sys
from pathlib import Path

SCRIPT = r'''
import json, numpy as np, xtrack as xt
from xtravel import constants as K
from xtravel.beam_elements import BendTrv
p = xt.Particles(p0c=0.5725099505648988, mass0=0.9392943081, q0=-1, x=[1e-3], px=[0.0],
                 delta=[1e-3], charge_ratio=[-1.0], chi=[0.9392943081], zeta=[0.0])
BendTrv(length=0.876041, ns=3, bstrength=-0.887562, he1=-1.0, nelm=1).track(p)
print(json.dumps({"mode": K.CONSTANTS, "Q0": K.Q0, "GEVC": K.GEVC, "DEGREE": K.DEGREE,
                  "x": float(p.x[0]), "px": float(p.px[0])}))
'''


def _run(mode):
    env = dict(os.environ, XTRAVEL_CONSTANTS=mode)
    r = subprocess.run([sys.executable, "-W", "ignore", "-c", SCRIPT], env=env, cwd=Path.home(),
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    return json.loads(r.stdout.strip().splitlines()[-1])


def test_default_is_travel():
    from xtravel import constants as K
    assert K.CONSTANTS == os.environ.get("XTRAVEL_CONSTANTS", "travel")
    if K.CONSTANTS == "travel":
        assert K.Q0 == 1.6021892e-19 and K.GEVC == 5.3443279e-19 and K.DEGREE == 0.01745329251994


def test_codata_switch_reaches_kernels():
    t, c = _run("travel"), _run("codata")
    assert t["Q0"] == 1.6021892e-19 and c["Q0"] == 1.602176634e-19
    assert c["GEVC"] == 1e9 * 1.602176634e-19 / 299792458.0
    # Q0 differs by 7.8e-6, but the bend uses GEVC/Q0 = 1e9/c: only TRAVEL's rounding of GEVC
    # (-1.6e-9) remains
    for k in ("x", "px"):
        rel = abs(c[k] - t[k]) / abs(t[k])
        assert 0 < rel < 1e-8, (k, rel)


def test_bad_mode_refused():
    env = dict(os.environ, XTRAVEL_CONSTANTS="bogus")
    r = subprocess.run([sys.executable, "-c", "import xtravel"], env=env, cwd=Path.home(),
                       capture_output=True, text=True)
    assert r.returncode != 0 and "XTRAVEL_CONSTANTS" in r.stderr
