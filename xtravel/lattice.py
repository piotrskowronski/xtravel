"""TRAVEL deck -> *Trv elements, tracked card by card like TRAVEL's RayRun.

``elements_from_deck`` walks the cards in order and keeps RayRun's state (NS from card 23,
TWOPIFREQ from the beam's FREQ). ``track_cards`` tracks card by card and returns snapshots
keyed like TRAVEL's TRACKDUMP.BIN (initial beam, then after every card), so
``xtravel.compare.compare_runs`` pairs them with a TRAVEL dump directly.

Cards without a port raise NotImplementedError: a deck is never tracked partially.
"""
from __future__ import annotations

from dataclasses import dataclass

from .beam_elements import DriftTrv, QuadrupoleTrv, twopifreq_from_freq
from .compare import Snapshot
from .coords import beam_from_particles
from .deck import Card, Deck, card_data
from .io import TravelBeam

NO_BEAM_EFFECT = {33, 34}      # output on/off switches (AvgOut, RMSOut): no effect on the beam
PORTED = {3, 5, 23} | NO_BEAM_EFFECT


@dataclass
class CardEntry:
    card: Card
    element: object | None     # the *Trv element, or None for cards that only set state


def elements_from_deck(deck: Deck, beam: TravelBeam) -> list[CardEntry]:
    ns = 1                                     # TravMain: NSI = 1
    twopifreq = twopifreq_from_freq(beam.freq)
    entries = []
    for card in deck.cards:
        t = card.ntype
        if t not in PORTED:
            raise NotImplementedError(
                f"card type {t} (card {card.index}, line {card.line}) has no *Trv port yet")
        data = card_data(card)
        if t == 23:
            ns = int(data[1])                  # RayRun: NS = DATA(I+1) (INTEGER)
            if ns < 1:
                raise ValueError(f"card {card.index}: NS = {ns}")
            entries.append(CardEntry(card, None))
        elif t == 3:
            # RayRun shortens FLL next to quadrupoles with fringe fields; fringes are out of
            # scope (X2) and refused at card 5, so FLL is the card value.
            entries.append(CardEntry(card, DriftTrv(length=float(data[1]), ns=ns,
                                                    twopifreq=twopifreq)))
        elif t == 5:
            # data: FLL [m], BSTRENGTH [T], PAPER [m], entry flag, entry steps, exit flag, steps
            if data[4] != 0 or data[6] != 0:
                raise NotImplementedError(
                    f"card {card.index}: quadrupole fringe fields are out of scope (X2)")
            entries.append(CardEntry(card, QuadrupoleTrv(
                length=float(data[1]), bstrength=float(data[2]), raper=float(data[3]),
                ns=ns, twopifreq=twopifreq)))
        else:
            entries.append(CardEntry(card, None))
    return entries


def track_cards(entries: list[CardEntry], particles, template: TravelBeam) -> list[Snapshot]:
    """Track ``particles`` (TRAVEL frame) card by card; snapshot the initial beam and the beam
    after every card, keyed (ncard, kind, 0) with kind 0 = initial, 1 = after card."""
    def snap(key, ntype):
        b = beam_from_particles(particles, template)
        return Snapshot(key, b.cord, {"p0": b.p0}, ntype)

    snaps = [snap((0, 0, 0), 0)]
    for e in entries:
        if e.element is not None:
            e.element.track(particles)
        snaps.append(snap((e.card.index, 1, 0), e.card.ntype))
    return snaps
