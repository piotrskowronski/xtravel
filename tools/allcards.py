"""ALLCARDS: a synthetic proton linac that uses every TRAVEL card (user request 2026-12-27).

usage: python3 tools/allcards.py [match|deck|validate]

Layout (the cards ported so far; every further card is added where it belongs as it is ported;
the full card list per section: docs/validation/allcards/README.md):
  start    outputs, space charge, aperture flags, beam scale, input 4D cut
  MEBT     1 MeV, 176.1 MHz: solenoid + decoupling rotation, 6 quadrupoles around a buncher
  DTL      card 21 h=1: 2*beta*lambda FODO, a quadrupole in every drift tube, 1 -> ~5 MeV
  CHICANE  4 bends (+t, -t, -t, +t) with edges and fringes, quadrupoles in the arms, a slit,
           dispersion closed at the exit, energy filter
  CAVITIES pi-mode 7-gap cavities (card 21 h=0.5 each) interleaved with quadrupole doublets
           (one rotated, one misaligned), coupling cells (card 16), card 2 -> 352.2 MHz half-way
  END      ellipse cuts (88 + 28, 30), acceptance and beam output
Space charge (card 24) is on in the deck; the matching is linear (zero current).

Optics: xtravel itself (the *Trv elements, bit-exact to TRAVEL) on 13 particles: finite-difference
6x6 transfer matrices after every card; beta = Sigma11 / sqrt(det Sigma) of the propagated 2x2
Twiss matrix (acceleration included); dispersion D = R16 / R66 from the chicane entrance.
Constraints (user): beta <= 50 m, at most 250 m anywhere; |D| <= 2 m.

`match` fits the quadrupoles section by section and writes the settings to
docs/validation/allcards/settings.json; `deck` writes reference/decks/allcards/ALLCARDS.txt and
ALLCARDS_IN.DAT from the settings.
"""
from __future__ import annotations

import dataclasses
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from xtravel.beam_elements import AvgOutTrv
from xtravel.constants import MASSH
from xtravel.coords import beam_from_particles, particles_from_beam
from xtravel.deck import read_deck
from xtravel.reference.fortran import REFERENCE_DIR
from xtravel.io import TravelBeam, write_dat
from xtravel.fieldmap import write_test_maps
from xtravel.lattice import elements_from_deck
from xtravel.reference.validate import write_deck

ROOT = REFERENCE_DIR.parent
OUT = ROOT / "docs/validation/allcards"
DECKS = ROOT / "reference/decks/allcards"
SCRATCH = ROOT / "reference/runs/allcards"
CLIGHT = 299792458.0

F1, F2 = 176.1e6, 352.2e6
W_IN = 1.0e-3                       # [GeV]
EPSN = 0.25e-6                      # normalised rms transverse emittance [m rad]
TWISS_IN = {"x": (0.25, -0.8), "y": (0.25, 0.8)}   # beta [m], alpha at the deck start
SIG_PHI_DEG, SIG_W = 12.0, 4.0e-6   # rms phase [deg at F1], rms kinetic energy [GeV]
N_PART = 20000
CURRENT_MA = 2.0
LQ = 0.04                           # DTL quadrupole length [m]
APER = 1.0                          # quadrupole aperture in the deck [cm] (G [T/m] = 10 B[kG] / a[cm])
BETA_MAX = 50.0
D_MAX = 2.0


# ---------------------------------------------------------------------------------------------
# kinematics and the input beam

def p_of_w(w, m=MASSH):
    return math.sqrt(w * (w + 2 * m))


def beta_of_p(p, m=MASSH):
    return p / math.sqrt(p * p + m * m)


def brho(p):                         # [T m], p [GeV/c], charge 1
    return p * 1e9 / CLIGHT


def kick_card(name, length, k, p):
    """Card 5 for a normalised gradient k [1/m^2] at momentum p (positive: focusing in x)."""
    g = k * brho(p)                  # [T/m]
    return f'5 {length:.6f} {g * APER / 10:.10f} {APER} 0 0 0 0 "{name}";'


def input_beam(n=N_PART, seed=1) -> TravelBeam:
    rng = np.random.default_rng(seed)
    p0 = p_of_w(W_IN)
    bg = p0 / MASSH
    eps = EPSN / bg
    cord = np.zeros((n, 9))
    for plane, (i, j) in (("x", (0, 1)), ("y", (2, 3))):
        b, a = TWISS_IN[plane]
        u, v = rng.standard_normal(n), rng.standard_normal(n)
        cord[:, i] = math.sqrt(eps * b) * u
        cord[:, j] = math.sqrt(eps / b) * (v - a * u)
    w = W_IN + SIG_W * rng.standard_normal(n)
    cord[:, 4] = math.radians(SIG_PHI_DEG) * rng.standard_normal(n)
    cord[:, 5] = np.array([p_of_w(x) for x in w]) / p0 - 1.0
    cord[:, 7] = 1.0
    cord[:, 8] = MASSH
    return TravelBeam(p0=p0, phi0=0.0, freq=F1, mass=MASSH, charge=1.0, cord=cord,
                      title="ALLCARDS input beam: protons 1 MeV, 176.1 MHz")


def probe_beam(template: TravelBeam, p0: float, freq: float) -> TravelBeam:
    """Reference particle and +-eps in each coordinate (13 particles)."""
    eps = [1e-6, 1e-6, 1e-6, 1e-6, 1e-5, 1e-6]
    cord = np.zeros((13, 9))
    cord[:, 7], cord[:, 8] = 1.0, MASSH
    for k in range(6):
        cord[1 + 2 * k, k] = eps[k]
        cord[2 + 2 * k, k] = -eps[k]
    return dataclasses.replace(template, p0=p0, freq=freq, cord=cord)


# ---------------------------------------------------------------------------------------------
# optics through xtravel

CARD_LENGTH = {3: 1, 4: 1, 5: 1, 18: 1, 19: 1, 26: 1}


def track_section(body: str, beam: TravelBeam, tag: str):
    """Track ``beam`` through a deck body; returns [(card, beam after it, s)] and the end beam."""
    SCRATCH.mkdir(parents=True, exist_ok=True)
    path = write_deck(SCRATCH / f"{tag}.txt", body, f"ALLCARDS {tag}")
    deck = read_deck(path)
    entries = elements_from_deck(deck, beam)
    p = particles_from_beam(beam)
    if entries:
        AvgOutTrv(entries[0].state).track(p)
    rows, s = [], 0.0
    for e in entries:
        for el in e.elements:
            el.track(p)
        if e.card.ntype in CARD_LENGTH:
            s += e.card.words[1]
        rows.append((e.card, beam_from_particles(p, beam), s))
    return rows, (rows[-1][1] if rows else beam)


def rmatrix(b: TravelBeam) -> np.ndarray:
    c = b.cord
    eps = [1e-6, 1e-6, 1e-6, 1e-6, 1e-5, 1e-6]
    r = np.zeros((6, 6))
    for k in range(6):
        r[:, k] = (c[1 + 2 * k, :6] - c[2 + 2 * k, :6]) / (2 * eps[k])
    return r


def optics(rows, twiss0, d0=(0.0, 0.0), s0=0.0):
    """beta, alpha (x, y) and dispersion after every card of a tracked probe beam."""
    sig0 = {}
    for pl, (b, a) in twiss0.items():
        sig0[pl] = np.array([[b, -a], [-a, (1 + a * a) / b]])
    out = []
    for card, b, s in rows:
        if (b.cord[:, 6] != 0).any():
            raise RuntimeError(f"probe particle lost at card {card.index}")
        r = rmatrix(b)
        row = {"card": card.index, "type": card.ntype, "label": card.label, "s": s0 + s, "p0": b.p0}
        for pl, i in (("x", 0), ("y", 2)):
            m = r[i:i + 2, i:i + 2]
            sg = m @ sig0[pl] @ m.T
            e = math.sqrt(max(np.linalg.det(sg), 1e-300))
            row[f"b{pl}"], row[f"a{pl}"] = sg[0, 0] / e, -sg[0, 1] / e
        dvec = r[0:2, 0:2] @ np.array(d0) + r[0:2, 5]
        row["D"], row["Dp"] = dvec[0] / r[5, 5], dvec[1] / r[5, 5]
        row["R"] = r
        out.append(row)
    return out


def twiss_at(row):
    return {"x": (row["bx"], row["ax"]), "y": (row["by"], row["ay"])}


# ---------------------------------------------------------------------------------------------
# sections (deck bodies)

SOL_L, SOL_KG = 0.10, 10.0          # MEBT solenoid: length [m], field [kG] (1 T)


def solenoid_rotation_deg(p, sign):
    """Card 20 angle that undoes the solenoid's rotation K L, K = B q / (2 p) (sign: TRAVEL's
    rotation sense, chosen in match_all by the smaller x-y coupling of the probe matrix)."""
    k = 0.1 * SOL_KG / (2 * brho(p))
    return sign * math.degrees(k * SOL_L)


def mebt(q, rot_sign=1.0):
    p = p_of_w(W_IN)
    L = ['23 4;', '15 2.5 0 0 0 0 0 "MEBT aperture 25 mm";',
         '9 2 "repeat 2";', '9 2 "repeat 2 (nested)";', '3 0.025 "mebt d0";', '9 0;', '9 0;',
         f'19 {SOL_L} {SOL_KG} "MEBT solenoid";',
         f'20 {solenoid_rotation_deg(p, rot_sign):.10f} "solenoid decoupling";', '3 0.05 "mebt ds";']
    gaps = [0.12, 0.12, 0.25, 0.25, 0.12, 0.12]
    for i, k in enumerate(q[:3]):
        L += [kick_card(f"MEBT Q{i + 1}", 0.05, k, p), f'3 {gaps[i]} "mebt d{i + 1}";']
    L += [f'22 {q[6]:.6f} -90 1 0 "MEBT buncher";']
    for i, k in enumerate(q[3:6]):
        L += [f'3 {gaps[3 + i]} "mebt d{i + 4}";', kick_card(f"MEBT Q{i + 4}", 0.05, k, p)]
    L += ['3 0.05 "mebt d7";']
    return "\n".join(L)


@dataclasses.dataclass
class DtlDesign:
    n_gaps: int = 36
    e0t: float = 2.2                # E0 T [MV/m]
    phis: float = -30.0             # [deg]
    e0ltp_rel: float = 0.0          # E0LT' / (E0 T L) (0: no TTF correction)


def dtl(kf, kd, des: DtlDesign, p_in):
    """Cells of beta*lambda at the momentum after each gap (RFPHASE uses P0), so the RF phase is
    back to PHIS at every gap; quadrupoles alternate F, D (constant normalised gradient)."""
    lam = CLIGHT / F1
    m = MASSH
    w = math.sqrt(p_in ** 2 + m * m) - m
    L = ['21 1 "DTL rf phase";']
    for i in range(des.n_gaps):
        b = beta_of_p(p_of_w(w))
        volt = des.e0t * b * lam                      # [MV]
        L.append(f'22 {volt:.6f} {des.phis} 1 0 "DTL gap {i + 1}";')
        w += volt * 1e-3 * math.cos(math.radians(des.phis))
        p = p_of_w(w)
        if i == des.n_gaps - 1:
            break
        cell = beta_of_p(p) * lam
        cell0 = beta_of_p(p_in) * lam
        k = (kf if i % 2 == 0 else kd) * cell0 / cell      # constant phase advance per period
        dd = 0.5 * (cell - LQ)
        L += [f'3 {dd:.8f} "DTL dt{i + 1}a";', kick_card(f"DTL Q{i + 1}", LQ, k, p),
              f'3 {dd:.8f} "DTL dt{i + 1}b";']
    L.append('21 0 "DTL end";')
    return "\n".join(L), w


SEXT_KG = 0.005                      # chicane sextupole pole-tip field [kG] at 2.5 cm (weak: TRAVEL's
                                     # kick is ~450 x the physical one at NS = 4, Q37)
EDGE_DEG = 6.0                       # chicane bend face angles [deg] (half the bend angle)
SLIT_CM = 0.55                       # x slit half width at the chicane centre [cm]
FILTER_DW = 0.006                    # energy filter after the chicane: W0 (1 +- FILTER_DW)


def bend_card(name, lb, bkg, edge):
    """Card 4 with all 14 words: half gap 2.5 cm, fringe fields at both faces (flags 1), face
    angles ``edge`` [deg], flat faces, fringe integrals K1 = 0.5, K2 = 0.45."""
    return f'4 {lb} {bkg:.8f} 0 0 2.5 1 {edge} 0 1 {edge} 0 0.5 0.45 "{name}";'


def chicane(q, p, theta_deg=12.0, lb=0.25, buncher_mv=0.0, edge=EDGE_DEG, slit_cm=SLIT_CM):
    """B1(+t) - arm1 - B2(-t) - centre - B3(-t) - arm2 - B4(+t); quadrupoles: 2 in each arm,
    1 at the centre (dispersion closure and beta control); then 4 matching quadrupoles.
    Second-order fringe fields on (card 17), HE1 = 0 in the bends (card 29: no path-length phase
    term), an x slit at the centre (card 6), an energy filter at the exit (card 82)."""
    th = math.radians(theta_deg)
    rho = lb / th                                     # sector bend, arc length lb
    bkg = brho(p) / rho * 10
    w0 = math.hypot(p, MASSH) - MASSH
    p1, p2, ka1, ka2, kc, kb2, kb1, m1, m2, m3, m4 = q
    arm1 = ['9 3 "repeat 3";', '3 0.10 "CH a1";', '9 0;', kick_card("CH QA1", 0.08, ka1, p), f'3 0.25 "CH a2";',
            kick_card("CH QA2", 0.08, ka2, p), f'3 0.30 "CH a3";']
    arm2 = [f'3 0.30 "CH b3";', kick_card("CH QB2", 0.08, kb2, p), f'3 0.25 "CH b2";',
            kick_card("CH QB1", 0.08, kb1, p), f'3 0.30 "CH b1";']
    L = ['15 2.5 0 0 0 0 0 "chicane aperture 25 mm";', '3 0.10 "CH d0";',
         kick_card("CH P1", 0.08, p1, p), '3 0.15 "CH p1";', kick_card("CH P2", 0.08, p2, p),
         '3 0.10 "CH p2";', f'22 {buncher_mv:.6f} -90 1 0 "CH buncher";', '3 0.10 "CH p3";',
         '17 1 "second order fringes";', '29 0 "no bend phase term";',
         bend_card("CH B1", lb, bkg, edge), *arm1, bend_card("CH B2", lb, -bkg, edge),
         '3 0.30 "CH c1";', f'6 1 {slit_cm} 0 0 "CH slit";', kick_card("CH QC", 0.08, kc, p),
         '3 0.10 "CH c2";', f'18 0.10 {SEXT_KG} 2.5 "CH sextupole";', '3 0.10 "CH c3";',
         bend_card("CH B3", lb, -bkg, edge), *arm2, bend_card("CH B4", lb, bkg, edge),
         '29 1 "linac phase again";', '17 0;',
         '3 0.30 "CH e1";', kick_card("CH M1", 0.08, m1, p), '3 0.40 "CH e2";',
         kick_card("CH M2", 0.08, m2, p), '3 0.40 "CH e3";', kick_card("CH M3", 0.08, m3, p),
         '3 0.40 "CH e4";', kick_card("CH M4", 0.08, m4, p), '3 0.20 "CH e5";',
         f'82 6 {w0 * (1 - FILTER_DW):.8f} {w0 * (1 + FILTER_DW):.8f} 0 "energy filter";']
    return "\n".join(L)


@dataclasses.dataclass
class CavDesign:
    n_cav: int = 10
    n_cav_f1: int = 5               # cavities at F1, then card 2 -> F2
    n_gaps: int = 7
    e0t: float = 3.0                # [MV/m]
    phis: float = -25.0
    buncher_mv: float = 0.4        # the chicane buncher (176.1 MHz, -90 deg, before B1)


COUPLED = (2, 7)                     # cavities (0-based) with a coupling cell + card 16
ROTATED = 1                          # cavity whose D quadrupole is a rotated F (20 90 / 20 -90)
SHIFTED = 3                          # cavity whose F quadrupole is misaligned (card 7 around it)
SHIFT = (0.02, 0.01, -0.01, 0.005, 0.5, 0.01)   # card 7 words: cm, mrad, cm, mrad, deg, %
ABERRATED = 4                        # cavity whose F quadrupole has card-25 aberrations
OCTUPOLE_AFTER = 6                   # cavity (0-based) followed by an octupole (card 26)
E0LTP = 0.01                         # E0LT' of the cavity gaps (card 22 word 5)


def cavities(kf, kd, des: CavDesign, p_in):
    """Doublet + pi-mode cavity (card 21 0.5) per period. In cavities COUPLED the gap-4 -> gap-5
    cell is a coupling cell of beta*lambda (2 pi, minus the pi of RFPH) and card 16 adds pi."""
    lam = CLIGHT / F1
    m = MASSH
    w = math.sqrt(p_in ** 2 + m * m) - m
    sh = " ".join(f"{v}" for v in SHIFT)
    shm = " ".join(f"{-v}" for v in SHIFT)
    L = ['15 2.0 0 0 0 0 0 "cavity aperture 20 mm";', '82 7 0.9 1.0 1 "mass filter on";',
         '98 1 "phase folding on";', '3 0.20 "CAV d0";']
    for c in range(des.n_cav):
        if c == des.n_cav_f1:
            L += ["36 'CAV_MID.XLS';", "38 'CAV_MID.DST';", "39 'CAV_MID.TXT';",
                  '2 352.2 "frequency doubling";']
            lam = CLIGHT / F2
        p = p_of_w(w)
        qf = kick_card(f"CAV Q{c + 1}F", 0.08, kf, p)
        if c == SHIFTED:
            qf = (f'7 {sh} "misalign in";\n{qf}\n7 {shm} "misalign out";\n'
                  '96 1 1 1 1 0 "centre the beam";')
        if c == ABERRATED:                         # card 25: skew-quadrupole and octupole errors
            qf = ('25 2 0.002 1.5707963 "skew error";\n25 4 20 0.2 "octupole error";\n'
                  f'{qf}\n25 2 0 0;\n25 4 0 0 "errors off";')
        qd = kick_card(f"CAV Q{c + 1}D", 0.08, kd, p)
        if c == ROTATED:
            qd = f'20 90 "rotate";\n{kick_card(f"CAV Q{c + 1}D rot", 0.08, -kd, p)}\n20 -90 "back";'
        L += [qf, '3 0.08 "CAV dq";', qd, '3 0.15 "CAV dc";', f'21 0.5 "cavity {c + 1}";']
        mult = c == des.n_cav - 1                   # last cavity: half voltages x 2 (card 99)
        if mult:
            L.append('99 1 2 "voltages x 2";')
        for g in range(des.n_gaps):
            b = beta_of_p(p_of_w(w))
            volt = des.e0t * b * lam / 2
            vdeck = f"{volt / 2:.7f}" if mult else f"{volt:.6f}"
            L.append(f'22 {vdeck} {des.phis} 1 {E0LTP} "CAV{c + 1} gap {g + 1}";')
            w += volt * 1e-3 * math.cos(math.radians(des.phis))
            if g < des.n_gaps - 1:
                cell = beta_of_p(p_of_w(w)) * lam / 2
                if c in COUPLED and g == 3:
                    L += [f'3 {2 * cell:.8f} "CAV{c + 1} coupling cell";', '16 180 "coupler";']
                else:
                    L.append(f'3 {cell:.8f} "CAV{c + 1} cell";')
        if mult:
            L.append('99 0 2;')
        L += ['21 0;', '3 0.15 "CAV de";']
        if c == OCTUPOLE_AFTER:
            L += ['26 0.05 0.5 2.0 "CAV octupole";', '3 0.05 "CAV do";']
    L.append('82 7 0.9 1.0 0 "mass filter off";')
    return "\n".join(L), w


# ---------------------------------------------------------------------------------------------
# matching

def periodic_twiss(r2):
    """Periodic beta, alpha of a 2x2 one-period matrix (normalised by its determinant)."""
    m = r2 / math.sqrt(np.linalg.det(r2))
    c = 0.5 * np.trace(m)
    if abs(c) >= 1:
        return None
    s = math.copysign(math.sqrt(1 - c * c), m[0, 1])
    return m[0, 1] / s, (m[0, 0] - m[1, 1]) / (2 * s), math.degrees(math.acos(c))


def cos_mu(r2):
    return 0.5 * np.trace(r2 / math.sqrt(np.linalg.det(r2)))


def penalty_beta(opt, limit=BETA_MAX):
    return [max(0.0, r[k] - limit) for r in opt for k in ("bx", "by")]


def match_all():
    tmpl = input_beam(13)
    p_in = tmpl.p0
    res = {}

    # DTL: kf, kd for ~70 deg per FODO period at the entrance (first 2 cells, zero current)
    des = DtlDesign()

    def dtl_cell_period(x):
        body, _ = dtl(x[0], -x[1], dataclasses.replace(des, n_gaps=5), p_in)
        rows, _ = track_section(body, probe_beam(tmpl, p_in, F1), "dtl_probe")
        gaps = [i for i, (c, _, _) in enumerate(rows) if c.ntype == 22]
        r_a, r_b = rmatrix(rows[gaps[1]][1]), rmatrix(rows[gaps[3]][1])
        per = r_b @ np.linalg.inv(r_a)
        return per, rows, gaps

    def f_dtl(x):
        per, _, _ = dtl_cell_period(x)
        c70 = math.cos(math.radians(70))
        return [cos_mu(per[0:2, 0:2]) - c70, cos_mu(per[2:4, 2:4]) - c70]

    x = least_squares(f_dtl, [250.0, 250.0], bounds=([10, 10], [3000, 3000])).x
    per, rows, gaps = dtl_cell_period(x)
    tx, ty = periodic_twiss(per[0:2, 0:2]), periodic_twiss(per[2:4, 2:4])
    res["dtl"] = {"kf": x[0], "kd": -x[1], "mu_x": tx[2], "mu_y": ty[2]}
    print(f"DTL: kf {x[0]:.1f} kd {-x[1]:.1f} 1/m^2, mu {tx[2]:.1f} / {ty[2]:.1f} deg", flush=True)
    # target Twiss at the first DTL gap: periodic Twiss at gap 2 mapped back by the first cell
    r1 = rmatrix(rows[gaps[1]][1])
    tgt = {}
    for pl, i, t in (("x", 0, tx), ("y", 2, ty)):
        m = np.linalg.inv(r1[i:i + 2, i:i + 2])
        b, a = t[0], t[1]
        sg = m @ np.array([[b, -a], [-a, (1 + a * a) / b]]) @ m.T
        e = math.sqrt(np.linalg.det(sg))
        tgt[pl] = (sg[0, 0] / e, -sg[0, 1] / e)
    print(f"DTL entrance target: {tgt}", flush=True)

    # MEBT: solenoid rotation sense (card 20 must undo it), then 6 quadrupoles (+ buncher voltage
    # fixed) -> DTL entrance Twiss
    buncher = 0.045
    coupling = {}
    for sgn in (1.0, -1.0):
        rows, _ = track_section(mebt([0.0] * 6 + [buncher], sgn), probe_beam(tmpl, p_in, F1), "mebt")
        r = rmatrix(rows[-1][1])
        coupling[sgn] = float(np.abs(r[0:2, 2:4]).max() + np.abs(r[2:4, 0:2]).max())
    rot_sign = min(coupling, key=coupling.get)
    print(f"MEBT solenoid: x-y coupling with card 20 sign +1 / -1: {coupling[1.0]:.2e} / "
          f"{coupling[-1.0]:.2e}", flush=True)

    def f_mebt(q):
        rows, _ = track_section(mebt(list(q) + [buncher], rot_sign), probe_beam(tmpl, p_in, F1), "mebt")
        o = optics(rows, TWISS_IN)
        e = o[-1]
        return ([math.log(e["bx"] / tgt["x"][0]), e["ax"] - tgt["x"][1],
                 math.log(e["by"] / tgt["y"][0]), e["ay"] - tgt["y"][1]]
                + [0.1 * v for v in penalty_beta(o, 10.0)])

    q0 = [60.0, -80.0, 60.0, 60.0, -80.0, 60.0]
    best = None
    for sgn in (1, -1):
        r = least_squares(f_mebt, [sgn * v for v in q0], bounds=(-400, 400))
        if best is None or r.cost < best.cost:
            best = r
    res["mebt"] = {"q": list(best.x), "buncher_mv": buncher, "cost": best.cost,
                   "rot_sign": rot_sign, "coupling": coupling[rot_sign]}
    print(f"MEBT: cost {best.cost:.2e} q {np.round(best.x, 1)}", flush=True)

    # through MEBT + DTL: P0 and Twiss at the chicane entrance
    rows_m, end = track_section(mebt(list(best.x) + [buncher], rot_sign), probe_beam(tmpl, p_in, F1), "mebt")
    o_m = optics(rows_m, TWISS_IN)
    body_d, _ = dtl(res["dtl"]["kf"], res["dtl"]["kd"], des, end.p0)
    rows_d, end = track_section(body_d, probe_beam(tmpl, end.p0, F1), "dtl")
    o_d = optics(rows_d, twiss_at(o_m[-1]), s0=o_m[-1]["s"])
    p_ch = end.p0
    print(f"DTL end: W {1e3 * (math.hypot(p_ch, MASSH) - MASSH):.3f} MeV, max beta "
          f"{max(max(r['bx'], r['by']) for r in o_d):.2f} m", flush=True)

    # cavity section: kf, kd for 70 deg per period at the entrance
    cdes = CavDesign()

    def cav_period(k):
        body, _ = cavities(k[0], -k[1], dataclasses.replace(cdes, n_cav=3), p_ch)
        rows, _ = track_section(body, probe_beam(tmpl, p_ch, F1), "cav_probe")
        qf = [i for i, (c, _, _) in enumerate(rows) if c.ntype == 5 and c.label.endswith("F")]
        ra, rb = rmatrix(rows[qf[1] - 1][1]), rmatrix(rows[qf[2] - 1][1])
        return rb @ np.linalg.inv(ra), rows, qf

    def f_cav(k):
        per, _, _ = cav_period(k)
        c70 = math.cos(math.radians(70))
        return [cos_mu(per[0:2, 0:2]) - c70, cos_mu(per[2:4, 2:4]) - c70]

    k = least_squares(f_cav, [40.0, 40.0], bounds=([1, 1], [500, 500])).x
    per, rows, qf = cav_period(k)
    tx, ty = periodic_twiss(per[0:2, 0:2]), periodic_twiss(per[2:4, 2:4])
    res["cav"] = {"kf": k[0], "kd": -k[1], "mu_x": tx[2], "mu_y": ty[2]}
    print(f"CAV: kf {k[0]:.1f} kd {-k[1]:.1f}, mu {tx[2]:.1f} / {ty[2]:.1f} deg", flush=True)
    r1 = rmatrix(rows[qf[1] - 1][1])
    tgt2 = {}
    for pl, i, t in (("x", 0, tx), ("y", 2, ty)):
        m = np.linalg.inv(r1[i:i + 2, i:i + 2])
        sg = m @ np.array([[t[0], -t[1]], [-t[1], (1 + t[1] ** 2) / t[0]]]) @ m.T
        e = math.sqrt(np.linalg.det(sg))
        tgt2[pl] = (sg[0, 0] / e, -sg[0, 1] / e)

    # chicane: dispersion closed after B4, Twiss at the end = cavity entrance target
    tw_ch = twiss_at(o_d[-1])

    # step 1: 2 capture + 5 chicane quadrupoles close D, D' after B4, beta <= 30 m inside
    def f_close(q5):
        rows, _ = track_section(chicane(list(q5) + [0, 0, 0, 0], p_ch, buncher_mv=cdes.buncher_mv),
                                probe_beam(tmpl, p_ch, F1),
                                "chicane")
        o = optics(rows, tw_ch)
        upto = [r for r in o if r["s"] <= [x for x in o if x["label"] == "CH B4"][0]["s"]]
        b4 = [r for r in o if r["label"] == "CH B4"][0]
        return [b4["D"] * 10, b4["Dp"] * 10] + [0.1 * v for v in penalty_beta(upto, 30.0)]

    rng = np.random.default_rng(3)
    best = None
    for _ in range(30):
        r = least_squares(f_close, rng.uniform(-40, 40, 7), bounds=(-200, 200))
        if best is None or r.cost < best.cost:
            best = r
        if best.cost < 1e-14:
            break
    q5 = list(best.x)
    print(f"CHICANE closure: cost {best.cost:.2e} q {np.round(q5, 2)}", flush=True)

    # step 2: 3 matching quadrupoles -> cavity entrance Twiss
    def f_m(m):
        rows, _ = track_section(chicane(q5 + list(m), p_ch, buncher_mv=cdes.buncher_mv),
                                probe_beam(tmpl, p_ch, F1), "chicane")
        o = optics(rows, tw_ch)
        e = o[-1]
        return ([math.log(e["bx"] / tgt2["x"][0]), e["ax"] - tgt2["x"][1],
                 math.log(e["by"] / tgt2["y"][0]), e["ay"] - tgt2["y"][1]]
                + [0.1 * v for v in penalty_beta(o, 30.0)])

    best = None
    for _ in range(30):
        r = least_squares(f_m, rng.uniform(-60, 60, 4), bounds=(-300, 300))
        if best is None or r.cost < best.cost:
            best = r
        if best.cost < 1e-14:
            break
    print(f"CHICANE matching (4 quads): cost {best.cost:.2e}", flush=True)

    # step 3: all 11 together, closure + match + beta <= BETA_MAX
    def f_all(q):
        rows, _ = track_section(chicane(list(q), p_ch, buncher_mv=cdes.buncher_mv),
                                probe_beam(tmpl, p_ch, F1), "chicane")
        o = optics(rows, tw_ch)
        b4 = [r for r in o if r["label"] == "CH B4"][0]
        e = o[-1]
        return ([b4["D"] * 10, b4["Dp"] * 10,
                 math.log(e["bx"] / tgt2["x"][0]), e["ax"] - tgt2["x"][1],
                 math.log(e["by"] / tgt2["y"][0]), e["ay"] - tgt2["y"][1]]
                + [0.1 * v for v in penalty_beta(o, BETA_MAX)]
                + [max(0.0, abs(r["D"]) - D_MAX) for r in o])

    x0 = q5 + list(best.x)
    best = least_squares(f_all, x0, bounds=(-300, 300))
    for _ in range(10):
        if best.cost < 1e-14:
            break
        r = least_squares(f_all, np.array(x0) * rng.uniform(0.7, 1.3, len(x0)), bounds=(-300, 300))
        if r.cost < best.cost:
            best = r
    res["chicane"] = {"q": list(best.x), "cost": best.cost, "target": tgt2}
    print(f"CHICANE: cost {best.cost:.2e} q {np.round(best.x, 2)}", flush=True)
    return res


HEADER = """34 1 'RMSOut.xls';
33 1 'AvgOut.xls';
32 1 'REFOut.xls';
72 1 'ENVOut.xls' 0.5 0.9 0.99 "envelopes";
81 1 'FIELDOut.xls' "field output (no field maps)";
86 95 "wanted emittance fraction";
35 1 'TRACK7.txt' 7 1 "track particle 7";
24 {cur} 0 0 0 0 0 0 0 0 "space charge";
c ---------------- PREPARATION ----------------
13 1 1 "apertures on, kept";
8 1 1 1 1 0.9 1 "phase spread x 0.9";
{cut4d}
{rematch}"""

CUT_IN = 16.0                        # input 4D cut: emittance per plane = CUT_IN x rms (card 28 type 1)
CUT_X_END = 12.0                     # end x cut: E = CUT_X_END x rms (88 + card 28 type 2)
CUT_Z_END = 5.0                      # end (phase, W) cut: CUT_Z_END x the stage A rms (card 30)
# beam at the end of stage A (TRAVEL = xtravel, 20000 alive): x sigma [m, rad] and (phase, W)
# Twiss [rad, GeV]; the cuts are set from these numbers, so they do not move with the deck
SIG_X_END = (1.7590e-06, 1.6115e-06, 1.9820e-06)
TWISS_Z_END = (0.5189, 685.71, 5.1210e-05)       # alpha, beta [rad/GeV], rms emittance [rad GeV]


def header():
    eps = EPSN / (p_of_w(W_IN) / MASSH)
    (bx, ax), (by, ay) = TWISS_IN["x"], TWISS_IN["y"]
    e = CUT_IN * eps
    cut = f'28 1 -4 {ax} {bx} {e:.6e} {ay} {by} {e:.6e} 0 0 0 "input 4D cut";'
    # card 85: rematch the cut beam to the design Twiss (beta: geometric [m])
    rematch = f'85 1 {ax} {bx} "rematch x";\n85 2 {ay} {by} "rematch y";'
    return HEADER.format(cur=CURRENT_MA, cut4d=cut, rematch=rematch)


REF_W = 0.0405784                    # card 12 at the end: the mean energy of the beam [GeV]
REF_PHASE_DEG = 10.0                 # and a new reference phase [deg]


def end_section():
    s11, s12, s22 = SIG_X_END
    erms = math.sqrt(s11 * s22 - s12 * s12)
    a, b, ez = TWISS_Z_END
    ref = (f'12 0 0 0 0 {REF_PHASE_DEG} 0 {REF_W:.7f} 1 {MASSH!r} "re-reference";')
    # card 14: two isolated rows (x and y "drift" of 0.1 m, deck units cm/mrad), a physical card
    # between them (consecutive rows share RAY2, Q36); then a 30-word row with second-order terms
    t2 = " ".join(["0.001"] + ["0"] * 20)           # T(2,1,1) = 1e-3 mrad/cm^2, the rest 0
    rows = ['14 1 0.01 0 0 0 0 1 "matrix x";', '3 0 "separator";', '14 0 0 1 0.01 0 0 3 "matrix y";',
            '3 0 "separator";', '17 1;', f'14 0 1 0 0 0 0 2 0 {t2} "matrix x second order";',
            '17 0;']
    # quadrupole with fringe fields (card 5 words 5-8) and THIRD (card 25): TRAVEL's QUADFRINGE
    # kick is abs(AP) = K / (2 PAPER) [1/m^3] times too strong (Q39), so the quadrupole is set to
    # abs(AP) = 1, where the error vanishes (K = 0.04 /m^2: optically negligible)
    p_end = math.sqrt(REF_W * (REF_W + 2 * MASSH))
    b_kg = 1.0 * 2 * 0.02 * brho(p_end) * 0.02 * 10
    # (after the cuts: the 0.3 m it adds would move the x cut off its sigma matrix)
    fringed = ['25 0 0 1 "third order on";', '3 0.10 "fringe d1";',
               f'5 0.10 {b_kg:.6e} 2.0 1 4 1 3 "quadrupole with fringes";', '3 0.10 "fringe d2";',
               '25 0 0 0;']
    return "\n".join([ref, *rows, f"88 1 {s11:.6e};", f"88 2 {s12:.6e};", f"88 3 {s22:.6e};",
                      f'28 2 -2 {CUT_X_END * erms:.6e} "x cut, sigma matrix";',
                      f'30 -3 {a} {b} {CUT_Z_END * ez:.6e} "phase-energy cut";',
                      '90 1 "R-matrix probes, SC off";', *fringed, '91 1 "R matrix";',
                      '95 1 "R matrix off";',
                      f'24 -{CURRENT_MA} 0 "Coulomb space charge";', '3 0.10 "Coulomb drift";',
                      '24 0 "space charge off";',
                      # (r, z) field maps (xtravel.fieldmap.write_test_maps): an RF gap, then two
                      # synchronised maps (80 1: the second starts at the first one's TEND)
                      "45 0.08 'MAP_E.txt' -30 1 \"RF gap map\";", '80 1 "map sync on";',
                      "41 0.08 'MAP_EB.txt' -30 1 0.5 \"RF gap in solenoid map\";",
                      "41 0.08 'MAP_EB.txt' -30 1 0.5 \"second map, synchronised\";",
                      '80 0 "map sync off";',
                      # field output off first: with card 81 on, EBMAP3D writes to unit FLDFILE
                      # (the file index, not its unit) and TRAVEL aborts (Q48 c)
                      "81 0 'FIELDOut.xls' \"field output off\";",
                      "50 0.08 'MAP3_EB.txt' 0 1 1 \"3D map, gap + deflector\";",
                      "71 0.08 'RFQ_EVEN.txt' -30 1 0 \"RFQ quadrant map\";",
                      # random cards in their deterministic form (D39): card 1 with no spread (a
                      # momentum shift), card 10 without multiple scattering; cards 60-69 (Q52)
                      '31 1 "decay on (no pions: off)";',
                      '1 0 0 0 0 0 0 0.00001 "random addition, shift only";',
                      '10 0.000001 4 9.012 1.85 63.7e-9 1.5 65.19 0 0 "beryllium foil";',
                      "65 0.08 6 12.011 0.001 78e-9 1.5 'MAP_E.txt' -30 1 \"absorber in an RF map\";",
                      # card 27 as TRAVEL has it (D40, Q41): with NS = 1 the column is skipped; with
                      # NS = 8 it runs and the reference energy collapses, so it comes last
                      '23 1;', '27 0.1 0.02 2 "column, skipped (Q41a)";',
                      '23 8;', '27 0.1 0 2 "column, 0 V (Q41b)";', '23 1;',
                      "35 0 'TRACK7.txt' 7 1;",
                      "83 0.93827 1 50 'SPECOut.xls' \"spectrum\";",
                      '97 0 0.5 20 0.1 1000 0.01 0 "SEM grid";', "70 'ACCEPT.DAT';"])


def full_optics(res):
    tm = input_beam(13)
    p = tm.p0
    rows_all, twiss, d0, s0 = [], TWISS_IN, (0.0, 0.0), 0.0
    bodies = []
    for name in ("MEBT", "DTL", "CHICANE", "CAVITIES"):
        if name == "MEBT":
            body = mebt(list(res["mebt"]["q"]) + [res["mebt"]["buncher_mv"]],
                            res["mebt"]["rot_sign"])
        elif name == "DTL":
            body = dtl(res["dtl"]["kf"], res["dtl"]["kd"], DtlDesign(), p)[0]
        elif name == "CHICANE":
            body = chicane(res["chicane"]["q"], p, buncher_mv=CavDesign().buncher_mv)
        else:
            body = cavities(res["cav"]["kf"], res["cav"]["kd"], CavDesign(), p)[0]
        freq = F1
        rows, end = track_section(body, probe_beam(tm, p, freq), name.lower())
        o = optics(rows, twiss, d0, s0)
        for r in o:
            r["section"] = name
        rows_all += o
        twiss, d0, s0, p = twiss_at(o[-1]), (o[-1]["D"], o[-1]["Dp"]), o[-1]["s"], end.p0
        bodies.append((name, body))
    return rows_all, bodies


def write_deck_and_beam(res):
    rows, bodies = full_optics(res)
    DECKS.mkdir(parents=True, exist_ok=True)
    body = header() + "\n" + "\n".join(
        f"c ---------------- {n} ----------------\n{b}" for n, b in bodies) + \
        "\nc ---------------- END ----------------\n" + end_section() + \
        "\n37 'ALLCARDS_OUT.DAT';"
    write_deck(DECKS / "ALLCARDS.txt", body, "ALLCARDS (tools/allcards.py)")
    write_test_maps(DECKS)
    write_dat(DECKS / "ALLCARDS_IN.DAT", input_beam())
    w_end = 1e3 * (math.hypot(rows[-1]["p0"], MASSH) - MASSH)
    summ = {"cards": len(rows), "length_m": rows[-1]["s"], "w_end_mev": w_end,
            "beta_max": max(max(r["bx"], r["by"]) for r in rows),
            "d_max": max(abs(r["D"]) for r in rows), "d_end": rows[-1]["D"],
            "dp_end": rows[-1]["Dp"]}
    for sec in ("MEBT", "DTL", "CHICANE", "CAVITIES"):
        rs = [r for r in rows if r["section"] == sec]
        summ[sec] = {"beta_max": max(max(r["bx"], r["by"]) for r in rs),
                     "d_max": max(abs(r["D"]) for r in rs)}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "optics.json").write_text(json.dumps(
        [{k: v for k, v in r.items() if k != "R"} for r in rows], default=float))
    (OUT / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
    print(json.dumps(summ, indent=1, default=float))
    plot(rows)
    return rows


def plot(rows):
    """Static figure (docs): beta x/y, dispersion, kinetic energy against s; sections marked."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    s = np.array([r["s"] for r in rows])
    fig, ax = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True,
                           gridspec_kw={"height_ratios": [2, 1, 1]})
    bx, by = np.array([r["bx"] for r in rows]), np.array([r["by"] for r in rows])
    ax[0].plot(s, bx, color="#257de0", lw=2)
    ax[0].plot(s, by, color="#f47230", lw=2)
    hi, lo = (bx[-1], by[-1]) if bx[-1] >= by[-1] else (by[-1], bx[-1])
    for v, name in ((bx[-1], "beta x"), (by[-1], "beta y")):   # larger value labelled above
        ax[0].text(s[-1] + 0.2, (hi + 2.5) if v == hi else (lo - 2.5), name, color=ink,
                   va="center", fontsize=9)
    ax[0].axhline(BETA_MAX, color=ink2, lw=1, ls="--")
    ax[0].text(0.2, BETA_MAX + 1, f"limit {BETA_MAX:.0f} m", color=ink2, fontsize=8)
    ax[0].set_ylabel("beta [m]", color=ink)
    ax[1].plot(s, [r["D"] for r in rows], color="#257de0", lw=2)
    ax[1].set_ylabel("dispersion [m]", color=ink)
    ax[2].plot(s, [1e3 * (math.hypot(r["p0"], MASSH) - MASSH) for r in rows], color="#257de0", lw=2)
    ax[2].set_ylabel("W [MeV]", color=ink)
    ax[2].set_xlabel("s [m]", color=ink)
    for sec in ("MEBT", "DTL", "CHICANE", "CAVITIES"):
        ss = [r["s"] for r in rows if r["section"] == sec]
        for a in ax:
            a.axvline(ss[-1], color=grid, lw=1)
        ax[0].text(0.5 * (ss[0] + ss[-1]), ax[0].get_ylim()[1] * 0.80, sec, ha="center",
                   color=ink2, fontsize=9)
    for a in ax:
        a.grid(axis="y", color=grid, lw=0.8)
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(colors=ink2)
    fig.suptitle("ALLCARDS: linear optics (xtravel probe tracking, zero current)",
                 color=ink, fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "optics.png", dpi=130)
    plt.close(fig)


def validate():
    """TRAVEL d452ecc+dump against xtravel card by card (0 ULP), the AvgOut/RMSOut rows, the deck
    as one xt.Line; beam summary at the end. Writes docs/validation/allcards/report.md."""
    import shutil
    import time
    from xtravel.reference.compare import write_report
    from xtravel.io import read_dat
    from xtravel.stats import moments
    from xtravel.reference.validate import run_lattice_case
    wd = SCRATCH / "full"
    if wd.exists():
        shutil.rmtree(wd)
    t = time.perf_counter()
    r = run_lattice_case(DECKS / "ALLCARDS.txt", DECKS / "ALLCARDS_IN.DAT", wd)
    dt = time.perf_counter() - t
    write_report(r.cmp, OUT / "cards", "ALLCARDS", "Every card at 0 ULP.")
    b0, b1 = read_dat(DECKS / "ALLCARDS_IN.DAT"), read_dat(wd / "ALLCARDS_OUT.DAT")
    m0, m1 = moments(b0.cord, b0.p0, b0.mass), moments(b1.cord, b1.p0, b1.mass)
    c = b1.cord
    w = np.sqrt((b1.p0 * (1 + c[:, 5])) ** 2 + c[:, 8] ** 2) - c[:, 8]
    w0 = math.hypot(b1.p0, b1.mass) - b1.mass
    cap = (c[:, 6] == 0) & (np.abs(c[:, 4]) < 1.0) & (np.abs(w - w0) < 0.01 * w0)
    summ = json.loads((OUT / "summary.json").read_text())
    used = sorted({int(round(float(l.split()[0]))) for l in
                   (DECKS / "ALLCARDS.txt").read_text().splitlines()
                   if l.strip() and l.split()[0].replace(".", "").isdigit()})
    L = ["# ALLCARDS: bit-exact against TRAVEL", "",
         "Generated by `tools/allcards.py validate`. Deck `reference/decks/allcards/ALLCARDS.txt`,",
         f"beam `ALLCARDS_IN.DAT` ({len(b0.cord)} protons, 1 MeV, 176.1 MHz), space charge "
         f"{CURRENT_MA} mA. Card types in the deck: {', '.join(map(str, used))}.", "",
         "| check | result |", "|---|---|",
         f"| overall | **{'PASS' if r.passes() else 'FAIL'}** |",
         f"| per card, max ULP (x, x', y, y', phase, dp, P0, RFPHI, WC) | {r.cmp.max_ulp} |",
         f"| AvgOut / RMSOut rows equal to TRAVEL's printed values | {r.text_rows.get(33, 0)} / "
         f"{r.text_rows.get(34, 0)} (max rel {r.text_max_rel:.1e}) |",
         f"| deck as one xt.Line, max ULP | {r.line_max_ulp} |",
         f"| run time: TRAVEL / xtravel card by card / xt.Line [s] | {r.travel_seconds:.0f} / "
         f"{r.cards_seconds:.0f} / {r.line_seconds:.0f} (all {dt:.0f}) |", "",
         "## Lattice", "",
         f"Length {summ['length_m']:.2f} m, {summ['cards']} cards, 1 -> {summ['w_end_mev']:.2f} MeV "
         f"(synchronous). Linear optics at zero current (xtravel probe tracking): max beta "
         f"{summ['beta_max']:.1f} m (limit {BETA_MAX:.0f} m), max |D| {summ['d_max']:.3f} m (limit "
         f"{D_MAX:.0f} m), D and D' at the end {summ['d_end']:.1e} m, {summ['dp_end']:.1e}.", "",
         "![optics](optics.png)", "",
         "| section | max beta [m] | max abs D [m] |", "|---|---|---|"]
    for sec in ("MEBT", "DTL", "CHICANE", "CAVITIES"):
        L.append(f"| {sec} | {summ[sec]['beta_max']:.2f} | {summ[sec]['d_max']:.2e} |")
    L += ["", "## Beam (TRAVEL = xtravel)", "",
          "| | start | end |", "|---|---|---|",
          f"| alive | {int(m0['n_alive'])} | {int(m1['n_alive'])} |",
          f"| mean W [MeV] | {1e3 * m0['wc']:.4f} | {1e3 * m1['wc']:.4f} |",
          f"| rms emittance x, y [mm mrad, normalised: TRAVEL (X, BGX')] | {1e6 * m0['erms_x']:.4f}, "
          f"{1e6 * m0['erms_y']:.4f} | {1e6 * m1['erms_x']:.4f}, {1e6 * m1['erms_y']:.4f} |",
          f"| rms phase [rad, at the local frequency] | {m0['sig_phi']:.4f} | {m1['sig_phi']:.4f} |",
          f"| in the bucket at the end (abs phase < 1 rad, abs dW/W < 1 %) | | {100 * cap.mean():.1f} % |",
          ""]
    (OUT / "report.md").write_text("\n".join(L))
    print(f"ALLCARDS: {'PASS' if r.passes() else 'FAIL'}, report written")
    return r.passes()


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "match"
    if what == "match":
        res = match_all()
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "settings.json").write_text(json.dumps(res, indent=1, default=float))
    if what in ("match", "deck"):
        res = json.loads((OUT / "settings.json").read_text())
        write_deck_and_beam(res)
    if what == "validate":
        return 0 if validate() else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
