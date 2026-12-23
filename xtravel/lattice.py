"""TRAVEL deck -> *Trv elements, tracked card by card like TRAVEL's RayRun.

``elements_from_deck`` walks the cards in order and keeps RayRun's state (NS from card 23,
TWOPIFREQ from the beam's FREQ). ``track_cards`` tracks card by card and returns snapshots
keyed like TRAVEL's TRACKDUMP.BIN (initial beam, then after every card), so
``xtravel.compare.compare_runs`` pairs them with a TRAVEL dump directly.

Cards without a port raise NotImplementedError: a deck is never tracked partially.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

import xtrack as xt

from .beam_elements import (ApertureTrv, AvgOutTrv, BendFringeTrv, BendTrv, CavityTrv, DriftTrv,
                            QuadrupoleTrv, RFCouplerTrv, RFFrequencyTrv, RFPhaseTrv, RFSwitchTrv, SolenoidTrv,
                            FilterTrv, RmsRowTrv, SelectNDBlockTrv, ScaleTrv, Select2DBlockTrv, SlitTrv,
                            ShiftTrv, SpaceChargeSetupTrv, SpaceChargeTrv, TrvState,
                            he1_from_freq, twopifreq_from_freq)
from .compare import Snapshot
from .coords import beam_from_particles
from .deck import Card, Deck, card_data
from .io import TravelBeam

# output switches (AvgOut, RMSOut) and beam file writers (XLS, DAT, DST, TXT): no effect on the beam
NO_BEAM_EFFECT = {32, 33, 34, 36, 37, 38, 39, 70}   # + reference and acceptance output
PORTED = {2, 3, 4, 5, 6, 7, 8, 13, 19, 28, 29, 30, 82, 88, 15, 16, 17, 20, 21, 22, 23, 24} | NO_BEAM_EFFECT
PHYSICAL = {2, 3, 4, 5, 6, 7, 8, 19, 20, 22, 28, 30, 82}  # ported cards for which ISPHYSICAL (Nu.f90) is true: RayRun's OPTIONS
                               # block (AVGOUTPUT, RMSOUTPUT, CAP reset) follows them
ADDS_ELEMENT = {3, 4, 5, 6, 7, 8, 19, 22, 28, 30, 82}  # ported cards that call ADDPHYSICAL (NELM = NELM + 1); card 20 does not


@dataclass
class CardEntry:
    card: Card
    elements: list             # *Trv elements tracked for this card, in order (empty: state only)
    state: TrvState            # TRAVEL's beam-level state (RFPH, RFPHI, WC), shared by the deck


class _ApertureState:
    """APERTURE_MOD: CAP, KEEPAP and QAP, as cards 13 and 15 set them (RayRun)."""

    def __init__(self):
        self.cap = False                       # APERTURE_MOD CLEAR
        self.keepap = False
        self.qap = [0.0] * 6

    def card13(self, data):
        self.cap = data[1] != 0
        self.keepap = data[2] != 0

    def card15(self, card, data):
        # RayRun card 15: reset all shapes, then set those with positive parameters
        if data[7] > 0:
            raise NotImplementedError(
                f"card {card.index}: aperture from file (card 15, word 8) is not ported")
        q = [0.0] * 6
        if data[1] > 0:
            q[0] = data[1]
        if data[2] > 0 and data[3] > 0:
            q[1], q[2] = data[2], data[3]
        if data[4] > 0:
            q[3] = data[4]
        if data[5] > 0:
            q[4] = data[5]
        if data[6] > 0:
            q[5] = data[6]
        self.qap = q

    def wrap(self, body, nelm):
        """RayRun for a physical card: IF (CAP) APPLYAPERTURE; body; IF (CAP) APPLYAPERTURE,
        then (OPTIONS block) IF (CAP .AND. .NOT. KEEPAP) CAP = .FALSE."""
        if not self.cap:
            return list(body)
        out = [ApertureTrv.from_qap(self.qap, nelm), *body, ApertureTrv.from_qap(self.qap, nelm)]
        self.end_physical()
        return out

    def end_physical(self):
        """OPTIONS block after every physical card (also the cavity, which applies no aperture)."""
        if self.cap and not self.keepap:
            self.cap = False


def elements_from_deck(deck: Deck, beam: TravelBeam) -> list[CardEntry]:
    ns = 1                                     # TravMain: NSI = 1
    nelm = 0                                   # POSITION_MOD: physical elements so far
    rfph = 0.0                                 # RFVALUES_MOD RFPH, known from the card order
    twopifreq = twopifreq_from_freq(beam.freq)
    he1 = he1_from_freq(beam.freq)
    freq = beam.freq                           # PARAMS FREQ as known at build time (card 2)
    sec = False                                # SECONDORDER_MOD SEC (card 17), known from card order
    state = TrvState(mass=beam.mass, charge=beam.charge, freq=beam.freq)
    aper = _ApertureState()
    sc_card = False                            # a card 24 with a positive current was seen
    entries = []
    filt = None                                # FILTERFLAG /= 0: (PINDXF, XMINF, XMAXF)
    smatrix = [0.0] * 21                       # SELECT_MOD SMATRIX(1:21) (card 88), zero at start

    def add(card, els):
        # OPTIONS block of an ISPHYSICAL card: with the continuous filter on, FILTER runs first,
        # before ADJOURNINDX and AVGOUTPUT (AvgOutTrv), with the NELM of this card.
        if filt is not None and card.ntype in PHYSICAL:
            k = max(i for i, e in enumerate(els) if isinstance(e, AvgOutTrv))
            els = els[:k] + [FilterTrv(plane=filt[0], xmin=filt[1], xmax=filt[2], nelm=nelm)] + els[k:]
        entries.append(CardEntry(card, els, state))

    def sections(make, length):
        """NS sections of a drift, quadrupole or bend: two half steps each, with SPACECHARGES(D2)
        between them (it acts only if card 24 found charge, SCHEFFCALC) and RFPHASE(D2) after it
        (so RFPHI is right at the SC snapshots). D2 = FLL / NS; NS = 0 gives no section."""
        if ns == 0:
            return []
        if sc_card:
            body = []
            for _ in range(ns):
                body += [make(1), SpaceChargeTrv(length / ns, state, nelm)]
                if rfph != 0:
                    body.append(RFPhaseTrv(length / ns, 1, state))
                body.append(make(1))
            return body
        body = [make(2 * ns)]
        if rfph != 0:                          # RFPHASE(D2) between the halves of each section
            body.append(RFPhaseTrv(length / ns, ns, state))
        return body

    for card in deck.cards:
        t = card.ntype
        if t not in PORTED:
            raise NotImplementedError(
                f"card type {t} (card {card.index}, line {card.line}) has no *Trv port yet")
        data = card_data(card)
        if t in ADDS_ELEMENT:
            nelm += 1                          # ADDPHYSICAL: NELM = NELM + 1
        if t == 23:
            ns = int(data[1])                  # RayRun: NS = DATA(I+1) (INTEGER), >= 0 (NINT(ABS))
            # NS = 0: D2 = FLL / 0 is never used, the section loops run zero times
            add(card, [])
        elif t == 13:
            aper.card13(data)
            add(card, [])
        elif t == 15:
            aper.card15(card, data)
            add(card, [])
        elif t == 21:
            rfph = float(data[1])              # RFPH = DATA(I+1); RFPHI = 0
            add(card, [RFSwitchTrv(rfph, state)])
        elif t == 16:
            add(card, [RFCouplerTrv(float(data[1]), state)])   # RFPHI += DATA if RFPH /= 0
        elif t == 2:
            # RayRun card 2: NEWFREQ = DATA(I+1) * 1.0D6; if /= 0: phases scaled, FREQ, HE1,
            # WAVEL, TWOPIFREQ changed (later elements are built with them), CHECKMESH,
            # ONETRACK. ISPHYSICAL, no ADDPHYSICAL: the OPTIONS block follows in any case.
            newfreq = float(data[1]) * 1.0e6
            if newfreq != 0:
                freq = newfreq
                twopifreq = twopifreq_from_freq(newfreq)
                he1 = he1_from_freq(newfreq)
            aper.end_physical()
            add(card, [RFFrequencyTrv(newfreq, state), AvgOutTrv(state)])
        elif t == 24:
            if data[1] < 0:
                raise NotImplementedError(
                    f"card {card.index}: Coulomb's-law space charge (negative current) is out "
                    "of scope (X1)")
            sc_card = data[1] > 0
            add(card, [SpaceChargeSetupTrv(data, state)])
        elif t in (3, 5):
            length = float(data[1])
            if t == 3:
                # RayRun shortens FLL next to quadrupoles with fringe fields; fringes are out
                # of scope (X2) and refused at card 5, so FLL is the card value.
                make = lambda n: DriftTrv(length=length, ns=ns, twopifreq=twopifreq,
                                          n_half_steps=n)
            else:
                # data: FLL [m], BSTRENGTH [T], PAPER [m], entry flag, steps, exit flag, steps
                if data[4] != 0 or data[6] != 0:
                    raise NotImplementedError(
                        f"card {card.index}: quadrupole fringe fields are out of scope (X2)")
                make = lambda n: QuadrupoleTrv(length=length, bstrength=float(data[2]),
                                               raper=float(data[3]), ns=ns,
                                               twopifreq=twopifreq, n_half_steps=n)
            if t == 5 and ns == 0:
                raise NotImplementedError(f"card {card.index}: quadrupole with NS = 0")
            add(card, aper.wrap(sections(make, length), nelm) + [AvgOutTrv(state)])
        elif t == 19:
            # RayRun card 19: ADDPHYSICAL('SOLENOID'); [aperture] NS x SOLENOID(D2) [aperture];
            # then the OPTIONS block. SOLENOID(D2) = SOLO(D2/2), SPACECHARGES(D2), RFPHASE(D2),
            # SOLO(D2/2), as DRIFT. data: FLL [m], BSTRENGTH [T]
            length, b = float(data[1]), float(data[2])
            make = lambda n: SolenoidTrv(length=length, bstrength=b, ns=ns, twopifreq=twopifreq,
                                         n_half_steps=n)
            add(card, aper.wrap(sections(make, length), nelm) + [AvgOutTrv(state)])
        elif t == 4:
            # RayRun card 4: [entrance BENDFRINGE] RMSOUTPUT [aperture] NS x BENDINGMAGNET(D2)
            # (or NS x DRIFT(D2) if BSTRENGTH = 0) RMSOUTPUT [aperture] [exit BENDFRINGE];
            # then the OPTIONS block. data: FLL, B [T], N, BDB, half gap [m], entrance flag,
            # face [rad], 1/R [1/m], exit flag, face, 1/R, LAY(1), LAY(2)
            length, b = float(data[1]), float(data[2])
            n_grad, bdb = (float(data[3]), float(data[4])) if abs(b) > 0 else (0.0, 0.0)
            if b != 0 and (n_grad != 0 or bdb != 0):
                raise NotImplementedError(
                    f"card {card.index}: bending magnet with field gradient or second derivative "
                    "(matrix branch of BEND, Q22) is not ported")
            fringe = dict(bstrength=b, n=n_grad, bendgap=2.0 * float(data[5]),
                          lay1=float(data[12]), lay2=float(data[13]), sec=int(sec))
            els = []
            if data[6] != 0:
                els.append(BendFringeTrv(entrance=1, face=float(data[7]), rab=float(data[8]),
                                         **fringe))
            els.append(RmsRowTrv(state))
            if aper.cap:
                els.append(ApertureTrv.from_qap(aper.qap, nelm))
            if b != 0:
                make = lambda n: BendTrv(length=length, ns=ns, bstrength=b, he1=he1, nelm=nelm,
                                         n_half_steps=n)
            else:                              # ' - WARNING - BENDING WITHOUT FIELD - USING DRIFT'
                make = lambda n: DriftTrv(length=length, ns=ns, twopifreq=twopifreq,
                                          n_half_steps=n)
            els += sections(make, length)
            els.append(RmsRowTrv(state))
            if aper.cap:
                els.append(ApertureTrv.from_qap(aper.qap, nelm))
            if data[9] != 0:
                els.append(BendFringeTrv(entrance=0, face=float(data[10]), rab=float(data[11]),
                                         **fringe))
            aper.end_physical()
            add(card, els + [AvgOutTrv(state)])
        elif t == 7:
            # RayRun card 7: ADDPHYSICAL; CORD(1:6) += DATA for alive particles; no aperture;
            # then the OPTIONS block
            aper.end_physical()
            add(card, [ShiftTrv(dx=data[1], dxp=data[2], dy=data[3], dyp=data[4], dphi=data[5],
                                ddp=data[6]), AvgOutTrv(state)])
        elif t == 6:
            # RayRun card 6: ADDPHYSICAL('SLIT'); SLIT(IFF, HOF, IFG, HOG, SPREAD, PSHIFT); ONETRACK;
            # no aperture; then the OPTIONS block. With SPREAD or PSHIFT /= 0 the particles outside
            # get RANDADD (card 1, random numbers) instead of being lost: not ported yet.
            if any(data[5:12] != 0):
                raise NotImplementedError(
                    f"card {card.index}: slit with random addition (RANDADD, card 1) is not ported")
            aper.end_physical()
            add(card, [SlitTrv(iff=int(data[1]), hof=float(data[2]), ifg=int(data[3]),
                               hog=float(data[4]), nelm=nelm), AvgOutTrv(state)])
        elif t == 30:
            # RayRun card 30: ADDPHYSICAL('SELECT_2D'); SELECT2D(PLANEINDEX, ALPHA, BETA, EPSILON);
            # no ONETRACK; then the OPTIONS block
            aper.end_physical()
            add(card, [Select2DBlockTrv(int(data[1]), float(data[2]), float(data[3]),
                                        float(data[4]), nelm), AvgOutTrv(state)])
        elif t == 8:
            # RayRun card 8: ADDPHYSICAL; CORD(1:6) *= DATA for alive particles; no aperture;
            # then the OPTIONS block
            aper.end_physical()
            add(card, [ScaleTrv(sx=data[1], sxp=data[2], sy=data[3], syp=data[4], sphi=data[5],
                                sdp=data[6]), AvgOutTrv(state)])
        elif t == 17:
            sec = data[1] != 0                 # SEC = DATA(I+1) /= 0
            add(card, [])
        elif t == 82:
            # RayRun card 82: ADDPHYSICAL('FILTER'). DATA(I+4) == 0: FILTER(PL, XMIN, XMAX) now and
            # the continuous filter off; /= 0: the filter is stored and applied in the OPTIONS block
            # of this and of every following ISPHYSICAL card, until a card 82 with 0.
            pl = int(data[1])
            if not 1 <= abs(pl) <= 8:
                raise NotImplementedError(
                    f"card {card.index}: filter plane {pl}: TRAVEL reads an undefined value (Q27)")
            x1, x2 = float(data[2]), float(data[3])
            xmin, xmax = (x1, x2) if x1 <= x2 else (x2, x1)   # 'CARDS HAVE BEEN PERMUTED'
            aper.end_physical()
            if data[4] == 0:
                filt = None
                add(card, [FilterTrv(plane=pl, xmin=xmin, xmax=xmax, nelm=nelm), AvgOutTrv(state)])
            else:
                filt = (pl, xmin, xmax)
                add(card, [AvgOutTrv(state)])
        elif t == 88:
            # RayRun card 88: SMATRIX(INT(DATA(I+1))) = DATA(I+2) if the index is 1-21; not physical
            if 1 <= int(data[1]) <= 21:
                smatrix[int(data[1]) - 1] = float(data[2])
            add(card, [])
        elif t == 28:
            # RayRun card 28: ADDPHYSICAL('SELECT_ND'); SELTYPE = DATA(I+1), PLANEINDEX = DATA(I+2)
            # (INTEGER: truncated); SELTWISS once (type 1, 2) or per plane (type 3); no ONETRACK;
            # then the OPTIONS block
            aper.end_physical()
            add(card, [SelectNDBlockTrv(int(data[1]), int(data[2]), data, list(smatrix), nelm),
                       AvgOutTrv(state)])
        elif t == 29:
            # RayRun card 29: HE1 = 0 (DATA(I+1) == 0) or -TWOPI FREQ / CLIGHT. Of the ported
            # elements only the bend body reads HE1 (drifts and quadrupoles use TWOPIFREQ, Q26).
            # Not ISPHYSICAL: no OPTIONS block. A later card 2 sets HE1 from the new FREQ again.
            he1 = 0.0 if data[1] == 0 else he1_from_freq(freq)
            add(card, [])
        elif t == 20:
            # RayRun card 20: CSV = COS(ANGLE), SNV = SIN(ANGLE); for alive particles
            # x = x CSV + y SNV, y = -x SNV + y CSV, the same for (x', y'). xtrack's Rotation
            # (rot_s_rad) does exactly this arithmetic (SRotation_single_particle) on (x, px, y, py),
            # which hold x' and y' in the TRAVEL frame (D12), skips lost particles, and takes
            # cos/sin from libm like gfortran (CPU contexts). No aperture, no ADDPHYSICAL; then the
            # OPTIONS block (AVGOUTPUT: WC; CAP reset).
            rot = xt.Rotation(rot_s_rad=float(data[1]))
            aper.end_physical()
            add(card, [rot, AvgOutTrv(state)])
        elif t == 22:
            # VOLT [V], DPHI [rad], HARM, E0LTP; no aperture (RayRun card 22), MULTVOLT needs
            # card 99, which is not ported
            cav = CavityTrv(volt=data[1], dphi=data[2], harm=int(data[3]), e0ltp=data[4],
                            state=state, nelm=nelm)
            cav.twopifreq = twopifreq          # TWOPIFREQ here (card 2), for the native swap
            aper.end_physical()
            add(card, [cav, AvgOutTrv(state)])
        else:
            add(card, [])
    return entries


def track_cards(entries: list[CardEntry], particles, template: TravelBeam) -> list[Snapshot]:
    """Track ``particles`` (TRAVEL frame) card by card; snapshot the initial beam and the beam
    after every card, keyed (ncard, kind, isc) like TRACKDUMP.BIN: kind 0 = initial, 1 = after
    card, 2/3 = before/after a space-charge kick; isc counts the SC kicks within the card."""
    state = entries[0].state if entries else TrvState(template.mass, template.charge,
                                                      template.freq)

    def snap(key, ntype):
        b = beam_from_particles(particles, template)
        return Snapshot(key, b.cord, {"p0": b.p0, "rfphi": state.rfphi, "wc": state.wc}, ntype)

    AvgOutTrv(state).track(particles)          # TravMain: ADJOURNINDX; AVGOUTPUT
    snaps = [snap((0, 0, 0), 0)]
    current = {"card": None, "isc": 0}

    def recorder(kind):                        # kind 2/3: before/after the SC kick
        if kind not in (2, 3):                 # kind 4: RMSOUTPUT in card 4, no TRAVEL dump
            return
        if kind == 2:
            current["isc"] += 1
        c = current["card"]
        snaps.append(snap((c.index, kind, current["isc"]), c.ntype))

    state.recorder = recorder
    try:
        for e in entries:
            current["card"], current["isc"] = e.card, 0
            for el in e.elements:
                el.track(particles)
            snaps.append(snap((e.card.index, 1, current["isc"]), e.card.ntype))
    finally:
        state.recorder = None
    return snaps


def line_from_deck(deck: Deck, beam: TravelBeam):
    """The deck as one ``xt.Line`` (M2): the elements of every card in order, named
    ``c<card>_<label or type>_<i>``, after an initial ``AvgOutTrv`` (TravMain's AVGOUTPUT). Returns
    (line, state); ``line.track(particles)`` gives the beam at the end of the deck, bit-identical
    to ``track_cards``. xtrack's global aperture (|x|, |y| > 1 m) is switched off: TRAVEL has
    none."""
    entries = elements_from_deck(deck, beam)
    state = entries[0].state if entries else TrvState(beam.mass, beam.charge, beam.freq)
    elements, names = [AvgOutTrv(state)], ["start_avgout"]
    for e in entries:
        tag = re.sub(r"\W+", "_", e.card.label or f"type{e.card.ntype}").strip("_")
        for i, el in enumerate(e.elements):
            elements.append(el)
            names.append(f"c{e.card.index}_{tag}_{i}")
    line = xt.Line(elements=elements, element_names=names)
    line.config.XTRACK_GLOBAL_XY_LIMIT = None
    return line, state

