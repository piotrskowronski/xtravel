"""TRAVEL deck -> *Trv elements, tracked card by card like TRAVEL's RayRun.

``elements_from_deck`` walks the cards in order and keeps RayRun's state (NS from card 23,
TWOPIFREQ from the beam's FREQ). ``track_cards`` tracks card by card and returns snapshots
keyed like TRAVEL's TRACKDUMP.BIN (initial beam, then after every card), so
``xtravel.reference.compare.compare_runs`` pairs them with a TRAVEL dump directly.

Cards without a port raise NotImplementedError: a deck is never tracked partially.
"""
from __future__ import annotations

import dataclasses
import re
from dataclasses import dataclass

import numpy as np
import xtrack as xt

from .beam_elements import (ApertureTrv, AvgOutTrv, BendFringeTrv, BendTrv, CavityTrv, CentreTrv,
                            QuadFringeTrv, RMatrixReadTrv, RMatrixStartTrv, RMatrixState,
                            RMatrixStopTrv, TwissRematchTrv,
                            DriftTrv, MatrixRowTrv, OctupoleTrv, RefParticleTrv, SextupoleTrv,
                            QuadrupoleTrv, RFCouplerTrv, RFFrequencyTrv, RFPhaseTrv, RFSwitchTrv, SolenoidTrv,
                            FilterTrv, RmsRowTrv, SelectNDBlockTrv, ScaleTrv, Select2DBlockTrv, SlitTrv,
                            ShiftTrv, SpaceChargeSetupTrv, SpaceChargeTrv, TrvState,
                            he1_from_freq, twopifreq_from_freq)
from .beam_elements.fieldmap_trv import (FieldMap2DTrv, FieldMap3DTrv, FieldMapEndTrv, FieldMapInitTrv,
                                         FieldMapRun, RFAdjustTrv, map_ns2)
from .beam_elements.fieldmap_rfq_trv import FieldMapRfqTrv
from .beam_elements.newbeam_trv import NewBeamTrv
from .beam_elements.acccolumn_trv import AccColumnTrv, column_sections
from .beam_elements.random_trv import RandomAddTrv, TrvRandom
from .beam_elements.absorber_trv import EnergyLossTrv, MultiScatTrv, TwopifreqResetTrv
from .beam_elements.fieldmap_abs_trv import FieldMapAbsTrv
from .beam_elements.decay_trv import DecayFlagTrv, DecayTrv
from .snapshot import Snapshot
from .coords import beam_from_particles
from .constants import TWOPI
from .deck import Card, Deck, DeckError, card_data, nint
from .fieldmap import read_map2d, read_map3d, read_rfq
from .io import TravelBeam

# output switches (AvgOut, RMSOut) and beam file writers (XLS, DAT, DST, TXT): no effect on the beam
NO_BEAM_EFFECT = {32, 33, 34, 36, 37, 38, 39, 70, 35, 72, 81, 83, 86, 97}  # 97: reseeds the RNG   # + reference and acceptance output
PORTED = set(range(40, 70)) | {1, 10, 11, 27, 31, 71, 80, 87} | {2, 3, 4, 5, 6, 7, 8, 9, 12, 14, 18, 25, 26, 84, 85, 90, 91, 95, 96, 98, 99, 13, 19, 28, 29, 30, 82, 88, 15, 16, 17, 20, 21, 22, 23, 24} | NO_BEAM_EFFECT
PHYSICAL = set(range(40, 70)) | {1, 10, 27, 71} | {2, 3, 4, 5, 6, 7, 8, 9, 14, 18, 19, 26, 20, 22, 28, 30, 82, 85, 96}  # ported cards for which ISPHYSICAL (Nu.f90) is true: RayRun's OPTIONS
                               # block (AVGOUTPUT, RMSOUTPUT, CAP reset) follows them
ADDS_ELEMENT = set(range(40, 70)) | {10, 27, 71} | {3, 4, 5, 6, 7, 8, 18, 19, 22, 26, 28, 30, 82, 96}
# ISPHYSICAL (Nu.f90) for every card type, ported or not: NEXTYPE skips the others
ISPHYSICAL = ({1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 18, 19, 20, 22, 26, 27, 28, 30, 71, 82, 85, 96}
              | set(range(40, 70)))
# not ISPHYSICAL, but the card itself calls AVGOUTPUT and RMSOUTPUT (no ADJOURNINDX): card 12
PRINTS = {12, 84}  # non-ISPHYSICAL cards that call AVGOUTPUT (and print a row) at their end
PRINTS_AVG_ONLY = {84}  # ... of which these call AVGOUTPUT only (no RMSOut row)
# card 90 prints its AvgOut row mid-card (RMATINI, before the probes move): recorder kind 5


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


class _PhaseFoldSwitch:
    """Card 98: PS = DATA(I+1) /= 0 (AVGOUTPUT folds the phases while PS is on). Not ISPHYSICAL."""

    iscollective = True
    isthick = False

    def __init__(self, on: bool, state: TrvState):
        self.on, self.state = bool(on), state

    def track(self, particles):
        self.state.ps = self.on


def execution_order(cards: list[Card]) -> list[Card]:
    """The cards in the order RayRun executes them, with the repeat blocks of card 9 unrolled.

    ``9 N`` (N /= 0) opens a block (IP = IP + 1, at most 4 nested; IC(IP) = N, IS(IP) = I,
    CS(IP) = NCARD); ``9 0`` decrements IC(IP): at 0 the block ends, otherwise RayRun sets
    I = IS(IP), NCARD = CS(IP) and goes on with the card after the opening one. Card 9 is
    ISPHYSICAL: its OPTIONS block runs every time, and when ``9 0`` jumps back it runs with
    NCARD = CS(IP): that pass is returned as a copy of the ``9 0`` card numbered like the opening
    card (the AvgOut row and the dump carry that number)."""
    out, stack, i = [], [], 0
    while i < len(cards):
        c = cards[i]
        if c.ntype == 9:
            n = nint(c.words[1])
            if n == 0:
                if not stack:
                    raise DeckError(f"card {c.index}: end of a repeat block that was not opened "
                                    "(TRAVEL decrements IC(0): undefined)")
                stack[-1][1] -= 1
                if stack[-1][1] == 0:
                    out.append(c)
                    stack.pop()
                else:
                    out.append(dataclasses.replace(c, index=stack[-1][2].index))
                    i = stack[-1][0]
            elif n < 0:
                raise DeckError(f"card {c.index}: repeat count {n} < 0 never ends in TRAVEL")
            else:
                if len(stack) == 4:
                    raise DeckError(f"card {c.index}: more than 4 repeat blocks nested (FATAL)")
                stack.append([i, n, c])
                out.append(c)
        else:
            out.append(c)
        i += 1
    return out


def elements_from_deck(deck: Deck, beam: TravelBeam, seed=None) -> list[CardEntry]:
    """``seed``: of the random cards' generator (1, 10, 31, 60-69; D39)."""
    ns = 1                                     # TravMain: NSI = 1
    nelm = 0                                   # POSITION_MOD: physical elements so far
    rfph = 0.0                                 # RFVALUES_MOD RFPH, known from the card order
    twopifreq = twopifreq_from_freq(beam.freq)
    he1 = he1_from_freq(beam.freq)
    freq = beam.freq                           # PARAMS FREQ as known at build time (card 2)
    sec = False                                # SECONDORDER_MOD SEC (card 17), known from card order
    state = TrvState(mass=beam.mass, charge=beam.charge, freq=beam.freq, phi0=beam.phi0,
                     rng=TrvRandom(seed))
    aper = _ApertureState()
    multvolt, prod = False, 0.0                # MULTVOLTAGES_MOD (card 99), known from card order
    sc_card = False                            # a card 24 with a positive current was seen
    decay_card = False                         # a card 31 /= 0 was seen (DECAYON at run time)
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

    def between(dlen):
        # SPACECHARGES(DLEN) if SCHEFFCALC, DECAY(DLEN) if DECAYON, at the middle of a section
        out = [SpaceChargeTrv(dlen, state, nelm)] if sc_card else []
        if decay_card:
            out.append(DecayTrv(dlen, state, nelm))
        return out

    def sections(make, length):
        """NS sections of a drift, quadrupole or bend: two half steps each, with SPACECHARGES(D2)
        between them (it acts only if card 24 found charge, SCHEFFCALC) and RFPHASE(D2) after it
        (so RFPHI is right at the SC snapshots). D2 = FLL / NS; NS = 0 gives no section."""
        if ns == 0:
            return []
        if sc_card or decay_card:
            body = []
            for _ in range(ns):
                body += [make(1)] + between(length / ns)
                if rfph != 0:
                    body.append(RFPhaseTrv(length / ns, 1, state))
                body.append(make(1, 1))           # second half of the section
            return body
        body = [make(2 * ns)]
        if rfph != 0:                          # RFPHASE(D2) between the halves of each section
            body.append(RFPhaseTrv(length / ns, ns, state))
        return body

    # NEXTYPE: the type of the next ISPHYSICAL card in the deck (DATA order, not execution order),
    # 0 at the end; PRETYPE: the type of the last executed ISPHYSICAL card (0 at the start)
    nextype, nextcard, following, following_card = {}, {}, 0, None
    for c in reversed(deck.cards):
        nextype[id(c)], nextcard[id(c)] = following, following_card
        if c.ntype in ISPHYSICAL:
            following, following_card = c.ntype, c
    pretype, precard = 0, None
    # card 25 (QUADRUPOLE_MOD): DB(1:20), ANG(1:20), THIRD; card 5: ENFRNG, EXFRNG (SAVEd in RayRun,
    # set only by a card 5 whose flag is on, never reset: Q39)
    db, ang, third = [0.0] * 20, [0.0] * 20, False
    rstate, rmatrix_on = RMatrixState(), False          # RMATRIX_MOD; card 90 seen, no 95 yet
    enfrng = exfrng = 0
    fmrun, maps = FieldMapRun(), {}                     # EBFIELDS_MOD; SOLF per file (read once)
    poss = {"xmax": 0.0, "ymax": 0.0, "zmax": 0.0, "dx": 0.0, "dy": 0.0, "dz": 0.0}   # POSS
    eoru = 0                                            # EBFIELDS_MOD EORU
    for card in execution_order(deck.cards):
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
        elif t == 31:
            # RayRun card 31: DECAYON = DATA /= 0 and a pion or muon in the beam (NPIONS > 0);
            # DECAY(DLEN) after SPACECHARGES in every section while on (D39, Q54)
            decay_card = decay_card or data[1] != 0
            add(card, [DecayFlagTrv(data[1] != 0, state)])
        elif t == 24:
            sc_card = data[1] != 0                 # negative: Coulomb's law (CLASCH, D36)
            if sc_card and rmatrix_on:
                raise NotImplementedError(
                    f"card {card.index}: space charge after card 90 (SCMATRIX) is not ported")
            add(card, [SpaceChargeSetupTrv(data, state)])
        elif t in (3, 5):
            length = float(data[1])
            if t == 3:
                # RayRun: FLL - PAPER of the previous quadrupole if PRETYPE == 5 and EXFRNG > 0,
                # FLL - PAPER of the next one (deck order) if NEXTYPE == 5 and ENFRNG > 0 (Q39)
                if pretype == 5 and exfrng > 0:
                    length -= float(card_data(precard)[3])
                if nextype[id(card)] == 5 and enfrng > 0:
                    length -= float(card_data(nextcard[id(card)])[3])
                if length < 0:
                    raise DeckError(f"card {card.index}: drift too short for the quadrupole "
                                    "fringe correction (TRAVEL: FATAL, EXIT)")
                make = lambda n, h0=0: DriftTrv(length=length, ns=ns, twopifreq=twopifreq,
                                                n_half_steps=n)
            else:
                # data: FLL [m], BSTRENGTH [T], PAPER [m], entry flag, steps, exit flag, steps
                b, paper = float(data[2]), float(data[3])
                entry, exit_ = data[4] != 0, data[6] != 0
                if entry:
                    enfrng = nint(data[5])
                if exit_:
                    exfrng = nint(data[7])
                # D2 = (FLL - 4 PAPER) / NS with both fringes, (FLL - 2 PAPER) / NS with one
                if entry and exit_:
                    length = float(data[1]) - 4.0 * paper
                elif entry or exit_:
                    length = float(data[1]) - 2.0 * paper
                dbs, angs = list(db), list(ang)
                make = lambda n, h0=0: QuadrupoleTrv(length=length, bstrength=b, raper=paper,
                                                     ns=ns, twopifreq=twopifreq, n_half_steps=n,
                                                     half_offset=h0, db=dbs, ang=angs)

                def fringe(n2, is_entry):
                    # QUADFRINGE(N2, BSTRENGTH/PAPER, 2 PAPER, ENTRANCE); SPACECHARGES(2 PAPER);
                    # RFPHASE(2 PAPER) (DECAY: card 31, not ported)
                    out = [QuadFringeTrv(length=2.0 * paper, n2=n2, h1=b / paper,
                                         entrance=is_entry, third=third, he1=he1)]
                    out += between(2.0 * paper)
                    if rfph != 0:
                        out.append(RFPhaseTrv(2.0 * paper, 1, state))
                    return out
            if t == 5 and ns == 0:
                raise NotImplementedError(f"card {card.index}: quadrupole with NS = 0")
            els = aper.wrap(sections(make, length), nelm)
            if t == 5 and entry and paper != 0:
                els = fringe(enfrng, True) + els
            if t == 5 and exit_ and paper != 0:
                els = els + fringe(exfrng, False)
            add(card, els + [AvgOutTrv(state)])
        elif 40 <= t <= 59:
            # RayRun cards 40-59: EBINIT2D / EBINIT3D; NS2 x [aperture] EBMAP2D(LL), SPACECHARGES(D2),
            # RFPHASE(D2), EBMAP2D(LL); [aperture]; IF (NEXTYPE /= NTYPE) TEND = 0; OPTIONS block.
            # data: FLL [m], file, DPHI [rad], ESCALE, BSCALE (D37)
            typ, dim3 = t % 10, t >= 50
            path = deck.path(data[2])
            key = (str(path), typ, dim3)
            if key not in maps:
                maps[key] = read_map3d(path, typ) if dim3 else read_map2d(path, typ)
            solf = maps[key]
            fll, ns2 = map_ns2(solf, float(data[1]), ns, poss["dz"])   # 3D: ZSTEP = POSS(3, 3)
            if ns2 > 0:
                d2 = fll / ns2
            ll = d2 * 0.5 if ns2 > 0 else 0.0
            half = lambda: (FieldMap3DTrv if dim3 else FieldMap2DTrv)(
                fmrun, solf, typ, ll, data[4], data[5], twopifreq, state, nelm)
            body = [FieldMapInitTrv(fmrun, solf, fll, data[3], twopifreq, state)]
            for _ in range(ns2):
                if aper.cap:
                    body.append(ApertureTrv.from_qap(aper.qap, nelm))
                body.append(half())
                body += between(d2)
                if rfph != 0:
                    body.append(RFPhaseTrv(d2, 1, state))
                body.append(half())
            if aper.cap:
                body.append(ApertureTrv.from_qap(aper.qap, nelm))
            aper.end_physical()
            if nextype[id(card)] != t:
                body.append(FieldMapEndTrv(fmrun))
            add(card, body + [AvgOutTrv(state)])
        elif t == 1:
            # RayRun card 1 (ISPHYSICAL, no ADDPHYSICAL): RANDADD on every alive particle, then
            # the OPTIONS block; random numbers from xtravel's generator (D39)
            aper.end_physical()
            add(card, [RandomAddTrv(data[1:7], data[7], state, nelm), AvgOutTrv(state)])
        elif t == 10:
            # RayRun card 10: ADDPHYSICAL('ABSORBER'); [aperture] NS x ABSORBER(D2) [aperture];
            # OPTIONS block. ABSORBER: per half section ENERGYLOSS(D2/2), SOLO(D2/2) with
            # TWOPIFREQ = 0, TWOPIFREQ = TWOPI * FREQ, MULTISCAT if MOLIERPAR /= 0; SPACECHARGES,
            # RFPHASE between the halves. data: FLL, Z, A, density, I [GeV], eps, X0, Moliere, B [T]
            fll = float(data[1])
            znum = nint(data[2])
            mat = (znum, float(data[3]), float(data[4]), float(data[5]), float(data[6]))
            radlen, molier, b = float(data[7]), float(data[8]), float(data[9])
            body = [ApertureTrv.from_qap(aper.qap, nelm)] if aper.cap else []
            if ns > 0:
                d2 = fll / ns

                def absorber_half():
                    els = [EnergyLossTrv(0.5 * d2, *mat, state, nelm),
                           SolenoidTrv(length=fll, bstrength=b, ns=ns, twopifreq=0.0, n_half_steps=1),
                           TwopifreqResetTrv(state)]
                    if molier != 0:
                        els.append(MultiScatTrv(0.5 * d2, molier, mat[2], radlen, state))
                    return els
                for _ in range(ns):
                    body += absorber_half()
                    body += between(d2)
                    if rfph != 0:
                        body.append(RFPhaseTrv(d2, 1, state))
                    body += absorber_half()
                twopifreq = TWOPI * freq               # left by the absorber (0 if FREQ = 0)
            if aper.cap:
                body.append(ApertureTrv.from_qap(aper.qap, nelm))
            aper.end_physical()
            add(card, body + [AvgOutTrv(state)])
        elif t == 27:
            # RayRun card 27 (D40, Q41): NSLOC sections; [aperture] NSLOC x [ACCL half,
            # SPACECHARGES(DLEN), DECAY, RFPHASE(DLEN), ACCL half] [aperture]; OPTIONS block.
            # data: L [m], V [V], a [m]
            length, volt, raper = float(data[1]), float(data[2]), float(data[3])
            nsloc, dlen = column_sections(length, volt, raper, ns)
            column = {}
            body = [ApertureTrv.from_qap(aper.qap, nelm)] if aper.cap else []
            for ib in range(1, nsloc + 1):
                half = lambda isi: AccColumnTrv(isi, 2 * nsloc, length, volt, raper, twopifreq,
                                                state, nelm, column)
                body.append(half(2 * ib - 1))
                body += between(dlen)
                if rfph != 0:
                    body.append(RFPhaseTrv(dlen, 1, state))
                body.append(half(2 * ib))
            if aper.cap:
                body.append(ApertureTrv.from_qap(aper.qap, nelm))
            aper.end_physical()
            add(card, body + [AvgOutTrv(state)])
        elif 60 <= t <= 69:
            # RayRun cards 60-69: EBINIT2D(TYPFIELD = NTYPE - 60); NS x [EBABS2D(LL), SPACECHARGES(D2),
            # DECAY, EBABS2D(LL)] (no NS2 reduction, aperture or RFPHASE); IF (NEXTYPE /= NTYPE)
            # TEND = 0; OPTIONS block. data: FLL, Z, A, density, I, eps, file, DPHI, ESCALE, BSCALE
            typ = t - 60
            path = deck.path(data[7])
            key = (str(path), typ, False)
            if key not in maps:
                maps[key] = read_map2d(path, typ)
            solf = maps[key]
            fll = float(data[1])
            mat = (nint(data[2]), float(data[3]), float(data[4]), float(data[5]), float(data[6]))
            body = [FieldMapInitTrv(fmrun, solf, fll, data[8], twopifreq, state, with_phi0=False)]
            if ns > 0:
                d2 = fll / ns
                ll = d2 * 0.5
                half = lambda: FieldMapAbsTrv(fmrun, solf, typ, ll, data[9], data[10], mat, twopifreq,
                                              state, nelm)
                for _ in range(ns):
                    body.append(half())
                    body += between(d2)
                    body.append(half())
            aper.end_physical()
            if nextype[id(card)] != t:
                body.append(FieldMapEndTrv(fmrun))
            add(card, body + [AvgOutTrv(state)])
        elif t == 87:
            # DATREAD: new CORD, NORAYS, P0, PHI0, FREQ, MASS, CHARGE (not WAVEL, TWOPIFREQ, HE1) (D41)
            path = deck.path(card.w(2))
            if not path.exists():
                raise DeckError(f"card {card.index}: card 87 beam file {path} not found (TRAVEL "
                                "logs 'BEAM IMPORT CANCELED' and keeps the old beam)")
            nb = NewBeamTrv(path, state)
            freq = nb.beam.freq                    # PARAMS FREQ, read by later cards (HE1 of card 14)
            add(card, [nb])
        elif t == 80:
            add(card, [RFAdjustTrv(fmrun, data[1] != 0)])
        elif t == 71:
            # RayRun card 71 (D38): EORU = DATA(I+5); EBINIT3DRFQ (POSS set on the file's first
            # read only); NS2 = INT(0.5 (FLL / POSS(3, 3))) if EORU = 0 and FLL / 2 / NS < POSS(3, 3);
            # NS2 sections as cards 40-59 with EBMAP3DRFQ; TEND = 0 unless the next card is a 71
            eoru = int(data[5])                    # INTEGER EORU = REAL DATA (truncation)
            path = deck.path(data[2])
            key = (str(path), "rfq")
            fll = float(data[1])
            if key not in maps:
                q, fposs = read_rfq(path, eoru)
                maps[key] = q
                poss.update(fposs)
                fldlength = ((q.shape[0] - 1) * poss["dz"] if eoru == 0
                             else q[-1, 0, 0, 3] - q[0, 0, 0, 3])
            else:
                # Q49: NNMAXZ, DZ are locals set only on a first read (0 here): EORU 0 gives
                # FLDLENGTH = (0 - 1) * 0 = -0; EORU 1 reads QUAF(0, 1, 1, 4), i.e. the element
                # before QUAF(1, 1, 1, 4) in memory
                q = maps[key]
                if eoru == 0:
                    fldlength = -0.0
                else:
                    flat = np.ravel(q, order="F")
                    nz_, nx_, ny_ = q.shape[:3]
                    fldlength = flat[nz_ * nx_ * ny_ * 3 - 1] - q[0, 0, 0, 3]
            if fldlength < fll:
                fll = fldlength
            zstart = 0.0 + 0.5 * (fldlength - fll)
            ns2 = ns
            if eoru == 0 and (0.5 * fll / ns) < poss["dz"]:
                ns2 = int(0.5 * (fll / poss["dz"]))
            d2 = fll / ns2 if ns2 else 0.0
            ll = d2 * 0.5
            pz = dict(poss)
            half = lambda: FieldMapRfqTrv(fmrun, q, pz, eoru, ll, data[4], twopifreq, state, nelm)
            body = [FieldMapInitTrv(fmrun, q, fll, data[3], twopifreq, state, zstart=zstart)]
            for _ in range(ns2):
                if aper.cap:
                    body.append(ApertureTrv.from_qap(aper.qap, nelm))
                body.append(half())
                body += between(d2)
                if rfph != 0:
                    body.append(RFPhaseTrv(d2, 1, state))
                body.append(half())
            if aper.cap:
                body.append(ApertureTrv.from_qap(aper.qap, nelm))
            aper.end_physical()
            if nextype[id(card)] != t:
                body.append(FieldMapEndTrv(fmrun))
            add(card, body + [AvgOutTrv(state)])
        elif t == 85:
            # RayRun card 85 (ISPHYSICAL): rematch one plane, then the OPTIONS block
            aper.end_physical()
            add(card, [TwissRematchTrv(data, state), AvgOutTrv(state)])
        elif t == 84:
            # RayRun card 84: CALL AVGOUTPUT (prints a row; folds with card 98), GETEMIT (output)
            add(card, [AvgOutTrv(state)])
        elif t == 90:
            # RayRun card 90: IF (SCHEFFCALC) SCHEFFCALC = .FALSE.; CALL RMATINI
            sc_card = False
            rmatrix_on = True
            add(card, [RMatrixStartTrv(state, rstate, freq)])
        elif t == 91:
            # IF (.NOT. SCHEFFCALC) CALL SETRMAT (RMAT: log output only)
            add(card, [] if sc_card else [RMatrixReadTrv(state, rstate, freq)])
        elif t == 95:
            rmatrix_on = False
            add(card, [RMatrixStopTrv(rstate)])
        elif t == 25:
            # RayRun card 25 (not ISPHYSICAL): NM > 0: DB(NM), ANG(NM); NM = 0: COLTON (reset by
            # every QUADRUPOLE call: dead, Q3), THIRD
            nm = nint(data[1])
            if nm > 20:
                raise DeckError(f"card {card.index}: aberration order {nm} > 20 (DB(20))")
            if nm > 0:
                db[nm - 1], ang[nm - 1] = float(data[2]), float(data[3])
            elif nm == 0:
                third = data[3] != 0
            add(card, [])
        elif t == 19:
            # RayRun card 19: ADDPHYSICAL('SOLENOID'); [aperture] NS x SOLENOID(D2) [aperture];
            # then the OPTIONS block. SOLENOID(D2) = SOLO(D2/2), SPACECHARGES(D2), RFPHASE(D2),
            # SOLO(D2/2), as DRIFT. data: FLL [m], BSTRENGTH [T]
            length, b = float(data[1]), float(data[2])
            make = lambda n, h0=0: SolenoidTrv(length=length, bstrength=b, ns=ns, twopifreq=twopifreq,
                                         n_half_steps=n)
            add(card, aper.wrap(sections(make, length), nelm) + [AvgOutTrv(state)])
        elif t in (18, 26):
            # RayRun cards 18, 26: ADDPHYSICAL; PAPER <= 0: PAPER = 1, BSTRENGTH = 0 (a drift);
            # [aperture] NS x SEXTUPOLE / OCTUPOLE(D2) [aperture]; then the OPTIONS block.
            # Each section: SEXT/OCTUP(D2/2), SPACECHARGES(D2), RFPHASE(D2), SEXT/OCTUP(D2/2).
            length, b, a = float(data[1]), float(data[2]), float(data[3])
            if a <= 0:
                a, b = 1.0, 0.0
            if t == 18:
                make = lambda n, h0=0: SextupoleTrv(length=length, ns=ns, twopifreq=twopifreq,
                                              bstrength=b, raper=a, sec=int(sec), n_half_steps=n)
            else:
                make = lambda n, h0=0: OctupoleTrv(length=length, ns=ns, twopifreq=twopifreq,
                                             bstrength=b, raper=a, n_half_steps=n)
            # NS = 0: DO IB = 0, -1 runs zero times (sections() gives no element)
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
                make = lambda n, h0=0: BendTrv(length=length, ns=ns, bstrength=b, he1=he1, nelm=nelm,
                                         n_half_steps=n)
            else:                              # ' - WARNING - BENDING WITHOUT FIELD - USING DRIFT'
                make = lambda n, h0=0: DriftTrv(length=length, ns=ns, twopifreq=twopifreq,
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
        elif t == 9:
            # repeat (unrolled by execution_order): ISPHYSICAL, no ADDPHYSICAL: the OPTIONS block
            aper.end_physical()
            add(card, [AvgOutTrv(state)])
        elif t == 14:
            # RayRun card 14: one matrix row (RAY2 shared, Q36); ONETRACK; ISPHYSICAL: OPTIONS
            aper.end_physical()
            add(card, [MatrixRowTrv(data, state, first=pretype != 14,
                                    last=nextype.get(id(card), 0) != 14,
                                    second_order=sec and data[8] == 0), AvgOutTrv(state)])
        elif t == 12:
            # RayRun card 12: new reference; ONETRACK; AVGOUTPUT; RMSOUTPUT (not ISPHYSICAL: no
            # OPTIONS block, no ADJOURNINDX, no aperture reset)
            add(card, [RefParticleTrv(data, state), AvgOutTrv(state)])
        elif t == 96:
            # RayRun card 96: ADDPHYSICAL('SHIFT'); subtract the means; ONETRACK; OPTIONS block
            aper.end_physical()
            add(card, [CentreTrv(data, state), AvgOutTrv(state)])
        elif t == 98:
            add(card, [_PhaseFoldSwitch(data[1] != 0, state)])
        elif t == 99:
            # RayRun card 99: MULTVOLT = DATA(I+1) /= 0; PROD = DATA(I+2); not ISPHYSICAL
            multvolt, prod = data[1] != 0, float(data[2])
            add(card, [])
        elif t == 22:
            # VOLT [V], DPHI [rad], HARM, E0LTP; no aperture (RayRun card 22); IF (MULTVOLT)
            # VOLT = VOLT * PROD (card 99)
            volt = float(data[1]) * prod if multvolt else data[1]
            cav = CavityTrv(volt=volt, dphi=data[2], harm=int(data[3]), e0ltp=data[4],
                            state=state, nelm=nelm)
            cav.twopifreq = twopifreq          # TWOPIFREQ here (card 2), for the native swap
            aper.end_physical()
            add(card, [cav, AvgOutTrv(state)])
        else:
            add(card, [])
        if t in ISPHYSICAL:
            pretype, precard = t, card         # RayRun: PRETYPE = NTYPE; IOLD = I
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
                if isinstance(el, NewBeamTrv):     # card 87: a new beam, maybe another count
                    particles = el.new_particles(particles._context)
                    template = el.beam
                    continue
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
    if any(isinstance(el, NewBeamTrv) for e in entries for el in e.elements):
        raise NotImplementedError("card 87 (new beam from a file) can change the particle count, "
                                  "which an xt.Line cannot: use track_cards (D41)")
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

