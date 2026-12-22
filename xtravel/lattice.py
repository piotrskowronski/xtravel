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

from .beam_elements import (ApertureTrv, AvgOutTrv, CavityTrv, DriftTrv, QuadrupoleTrv,
                            RFCouplerTrv, RFPhaseTrv, RFSwitchTrv, SpaceChargeSetupTrv,
                            SpaceChargeTrv, TrvState, twopifreq_from_freq)
from .compare import Snapshot
from .coords import beam_from_particles
from .deck import Card, Deck, card_data
from .io import TravelBeam

# output switches (AvgOut, RMSOut) and beam file writers (XLS, DAT, DST, TXT): no effect on the beam
NO_BEAM_EFFECT = {33, 34, 36, 37, 38, 39}
PORTED = {3, 5, 13, 15, 16, 20, 21, 22, 23, 24} | NO_BEAM_EFFECT
PHYSICAL = {3, 5, 20, 22}      # ported cards for which ISPHYSICAL (Nu.f90) is true: RayRun's OPTIONS
                               # block (AVGOUTPUT, RMSOUTPUT, CAP reset) follows them
ADDS_ELEMENT = {3, 5, 22}      # ported cards that call ADDPHYSICAL (NELM = NELM + 1); card 20 does not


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
    state = TrvState(mass=beam.mass, charge=beam.charge, freq=beam.freq)
    aper = _ApertureState()
    sc_card = False                            # a card 24 with a positive current was seen
    entries = []
    add = lambda card, els: entries.append(CardEntry(card, els, state))
    for card in deck.cards:
        t = card.ntype
        if t not in PORTED:
            raise NotImplementedError(
                f"card type {t} (card {card.index}, line {card.line}) has no *Trv port yet")
        data = card_data(card)
        if t in ADDS_ELEMENT:
            nelm += 1                          # ADDPHYSICAL: NELM = NELM + 1
        if t == 23:
            ns = int(data[1])                  # RayRun: NS = DATA(I+1) (INTEGER)
            if ns < 1:
                raise ValueError(f"card {card.index}: NS = {ns}")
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
            if sc_card:
                # SPACECHARGES(D2) between the half steps of every section (Drift.f90,
                # Quadrupole.f90); it acts only if card 24 found charge (SCHEFFCALC).
                # RFPHASE follows it in each section, so RFPHI is right at the SC snapshots.
                body = []
                for _ in range(ns):
                    body += [make(1), SpaceChargeTrv(length / ns, state, nelm)]
                    if rfph != 0:
                        body.append(RFPhaseTrv(length / ns, 1, state))
                    body.append(make(1))
            else:
                body = [make(2 * ns)]
                if rfph != 0:                  # RFPHASE(D2) between the halves of each section
                    body.append(RFPhaseTrv(length / ns, ns, state))
            add(card, aper.wrap(body, nelm) + [AvgOutTrv(state)])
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

