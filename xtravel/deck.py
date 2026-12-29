"""TRAVEL deck reader: a faithful translation of ``RdDeck.f90``.

``read_deck(path)`` gives the cards with their raw words (deck units), labels and
the file-name table, exactly as ``RMCOMMENTS``/``CHKCARD`` see them.
``card_data(card)`` converts one card to TRAVEL's internal units exactly as
``ESETUP`` does; ``deck_data(deck)`` concatenates all cards into the ``DATA``
array that ``TRAVEL_RAYRUN`` consumes. The result is compared bit for bit with
the array dumped by the instrumented Fortran build (patch 0002).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .constants import DEGREE

# NU(NTYPE): length of each card in the DATA array (Nu.f90), including the type word
NU = {1: 8, 2: 3, 3: 2, 4: 14, 5: 8, 6: 12, 7: 7, 8: 7, 9: 2, 10: 10, 11: 24,
      12: 10, 13: 3, 14: 30, 15: 8, 16: 2, 17: 2, 18: 4, 19: 3, 20: 2, 21: 2,
      22: 5, 23: 2, 24: 10, 25: 4, 26: 4, 27: 4, 28: 12, 29: 2, 30: 5, 31: 2,
      32: 3, 33: 3, 34: 3, 35: 5, 36: 3, 37: 3, 38: 3, 39: 3}
NU.update({k: 6 for k in range(40, 60)})
NU.update({k: 11 for k in range(60, 70)})
NU.update({70: 2, 71: 6, 72: 6, 80: 2, 81: 3, 82: 5, 83: 5, 84: 2, 85: 4, 86: 2, 87: 2,
           88: 3, 90: 2, 91: 2, 95: 2, 96: 6, 97: 8, 98: 2, 99: 3})
# NBPARAM(NTYPE) (Nu.f90): number of words a card must have, the type word included
NBPARAM = {1: 7, 2: 2, 3: 2, 4: 5, 5: 4, 6: 5, 7: 7, 8: 7, 9: 2, 10: 7, 11: 24, 12: 7, 13: 2,
           14: 8, 15: 2, 16: 2, 17: 2, 18: 4, 19: 3, 20: 2, 21: 2, 22: 4, 23: 2, 24: 2, 25: 4,
           26: 4, 27: 4, 28: 4, 29: 2, 30: 5, 31: 2, 32: 3, 33: 3, 34: 3, 35: 5,
           70: 2, 71: 6, 72: 6, 80: 2, 81: 3, 82: 4, 83: 5, 84: 2, 85: 4, 86: 2, 87: 2, 88: 3,
           90: 2, 91: 2, 95: 2, 96: 6, 97: 8, 98: 2, 99: 3}
NBPARAM.update({k: 2 for k in range(36, 40)})
NBPARAM.update({k: 3 for k in range(40, 60)})
NBPARAM.update({k: 8 for k in range(60, 70)})
# RDNEW: with more than NBPARAM words, these cards need exactly NU words ...
_OPTIONAL_ALL = {1, 2, 4, 5, 10, 13, 14}
# ... and these accept any number up to NU
_OPTIONAL_SOME = {6, 12, 15, 22, 24, 28, 71, 82} | set(range(36, 40)) | set(range(40, 70))


def check_length(card) -> None:
    """RDNEW's final check (RdDeck.f90): 'NOT ENOUGH' / 'TOO MANY PARAMETERS' are fatal."""
    t, nword = card.ntype, card.nword
    if t not in NBPARAM:
        return                                    # ELEMENT TYPE IS ILLEGAL: reported elsewhere
    length = NBPARAM[t]
    if nword > length:
        if t in _OPTIONAL_ALL:
            length = NU[t]
        elif t in _OPTIONAL_SOME and nword <= NU[t]:
            length = nword
    if nword > length:
        raise DeckError(f"card {card.index} (type {t}): too many parameters, {length} required, "
                        f"{nword} found")
    if nword < length:
        raise DeckError(f"card {card.index} (type {t}): not enough parameters, {length} required, "
                        f"{nword} found")


# card types whose ESETUP conversion card_data() implements
SUPPORTED = set(range(40, 70)) | {1, 10, 11, 27, 31, 71, 80, 87} | {2, 3, 4, 5, 6, 7, 8, 9, 12, 14, 18, 25, 26, 35, 72, 81, 83, 84, 85, 86, 90, 91, 95, 97, 96, 98, 99, 13, 19, 28, 29, 30, 82, 88, 15, 16, 17, 20, 21, 22, 23, 24, 32, 33, 34, 36, 37, 38, 39, 70}


class DeckError(ValueError):
    pass


@dataclass
class Card:
    index: int            # 1-based card number (NCARD)
    words: list[float]    # DATUM(1:NWORD), deck units; words[0] is the card type
    label: str            # label between double quotes, or 'UNNAMED CARD'
    line: int             # 1-based line number where the card starts
    datum_len: int = 0    # size of DATUM: MAXVAL(TOTARG), the most words of any card in the deck

    @property
    def ntype(self) -> int:
        return nint(self.words[0])

    @property
    def nword(self) -> int:
        return len(self.words)

    def w(self, i: int) -> float:
        """WORK(i) with Fortran 1-based indexing; 0 beyond NWORD up to the size of DATUM (cleared
        for every card); beyond DATUM TRAVEL reads past the allocation (undefined, Q29): refused."""
        if i <= len(self.words):
            return self.words[i - 1]
        if self.datum_len and i > self.datum_len:
            raise DeckError(f"card {self.index} (type {self.ntype}): ESETUP reads WORK({i}) but the "
                            f"longest card of the deck has {self.datum_len} words: TRAVEL reads past "
                            "DATUM, an undefined value (Q29); give the card all its words")
        return 0.0


@dataclass
class Deck:
    cards: list[Card]
    files: list[str] = field(default_factory=list)   # LIST(1:NBFILE)%NAME
    directory: Path | None = None                     # the deck's folder (TRAVEL's working dir)

    def file(self, number: float) -> str:
        return self.files[int(number) - 1]

    def path(self, number: float) -> Path:
        """An input file of the deck (file names are relative to TRAVEL's working directory,
        where xtravel.reference.fortran.run_travel puts the deck)."""
        name = Path(self.file(number).replace("\\", "/"))
        return name if name.is_absolute() or self.directory is None else self.directory / name

    def input_files(self) -> list[Path]:
        """The input files the deck reads (field maps: cards 11, 40-69, 71; beams: card 87), to copy
        next to the deck."""
        out = []
        for c in self.cards:
            k = 2 if c.ntype == 87 else (8 if 60 <= c.ntype <= 69 else 3)
            if (40 <= c.ntype <= 69 or c.ntype in (11, 71, 87)) and c.nword >= k:
                p = self.path(c.w(k))
                if p not in out:
                    out.append(p)
        return out


def nint(x: float) -> int:
    """Fortran NINT: round half away from zero."""
    return int(math.copysign(math.floor(abs(x) + 0.5), x))


def _upcase(text: str) -> str:
    """UPCASE (Commons.f90): drop leading blanks/tabs, a-z -> A-Z, tab -> space."""
    t = text.lstrip(" \t")
    return "".join(c.upper() if "a" <= c <= "z" else (" " if c == "\t" else c) for c in t)


def _fortran_float(tok: str) -> float:
    """List-directed READ of one real: accepts D exponents."""
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        raise DeckError(f"cannot read number {tok!r}") from None


def read_deck(path: str | Path) -> Deck:
    lines = Path(path).read_text(encoding="latin-1").splitlines()
    lines = [ln[:1024] for ln in lines]          # READ(4,'(1024A)')
    files: list[str] = []
    cards: list[Card] = []
    k = 0
    while k < len(lines):
        up = _upcase(lines[k])
        if up[:8] == "SENTINEL":
            break
        if up[:1] == "C" or up[:3] == "REM" or not up.strip():
            k += 1
            continue
        start = k
        ncard = len(cards) + 1
        label = None
        cline = ""            # the card's characters, words separated by one tab
        chr_ = "#"
        while chr_ != ";":    # READCARD: raw lines (not upper-cased), until ';'
            if k >= len(lines):
                return Deck(cards, files, Path(path).parent)   # EOF inside a card: card dropped
            text = lines[k].rstrip(" ")
            k += 1
            if text[:1] == "C" or text[:3] == "REM":
                continue
            tlen = len(text.rstrip(" "))
            buf = ""
            n = 0
            while n < tlen:
                chr_ = text[n]
                if chr_ == "(":                     # comment up to ')'
                    while chr_ != ")":
                        n += 1
                        if n >= tlen:
                            raise DeckError(f"line {k}: comments not closed, missing (")
                        chr_ = text[n]
                    n += 1
                    chr_ = text[n] if n < tlen else " "
                elif chr_ == "'":                   # file name -> 3-digit file number
                    n += 1
                    end = text.find("'", n)
                    if end < 0 or end >= tlen:
                        raise DeckError(f"line {k}: filename not closed")
                    fname = text[n:end]
                    n = end + 1
                    if not fname.strip():
                        raise DeckError(f"line {k}: no filename inside quotes")
                    fname = fname.rstrip(" ")
                    if fname not in files:
                        files.append(fname)
                    nfile = files.index(fname) + 1
                    buf = _sep(buf, cline) + f"{nfile:03d}\t"
                    chr_ = "#"
                elif chr_ == '"':                   # label
                    n += 1
                    end = text.find('"', n)
                    if end < 0 or end >= tlen:
                        raise DeckError(f'line {k}: label not closed, missing "')
                    label = text[n:end]
                    if len(label) > 32:
                        raise DeckError(f"line {k}: label longer than 32 characters")
                    n = end + 1
                    chr_ = text[n] if n < tlen else " "
                elif chr_ in " \t":
                    buf = _sep(buf, cline)
                    while chr_ in " \t":
                        n += 1
                        if n >= tlen:
                            break
                        chr_ = text[n]
                elif chr_ == ";":
                    break
                else:
                    buf = _sep(buf, cline)
                    while chr_ not in "\"'( ;\t":
                        buf += chr_
                        n += 1
                        if n >= tlen:
                            break
                        chr_ = text[n]
            cline += buf.rstrip(" ")
        words = [_fortran_float(t) for t in cline.split("\t") if t]
        cards.append(Card(ncard, words, (label or "UNNAMED CARD").rstrip(), start + 1))
        check_length(cards[-1])
    datum_len = max((c.nword for c in cards), default=0)   # DATUM => ALLOCDBL(MAXVAL(TOTARG))
    for c in cards:
        c.datum_len = datum_len
    return Deck(cards, files, Path(path).parent)


def _sep(buf: str, cline: str) -> str:
    """Append one tab unless the last character (of buf, else of the card) is blank/tab."""
    last = buf.rstrip(" ")[-1:] if buf.rstrip(" ") else (cline[-1:] if cline else " ")
    return buf.rstrip(" ") + ("\t" if last not in (" ", "\t") else "")


def card_data(card: Card) -> np.ndarray:
    """DATA(I:I+NU-1) for one card, as ESETUP computes it (TRAVEL internal units)."""
    t = card.ntype
    if t not in SUPPORTED:
        raise NotImplementedError(f"card type {t} (card {card.index}, line {card.line})")
    w, nw = card.w, card.nword
    d = np.zeros(NU[t])
    d[0] = t
    if t == 2:                                    # RF frequency [MHz], optional duty cycle [%]
        d[1] = w(2)
        if nw >= 3:
            d[2] = w(3)
    elif t == 31:                                 # decay flag: NINT(WORK(2))
        d[1] = nint(w(2))
    elif t == 6:                                  # slit (RdDeck ESETUP)
        unit = (0.01, 0.001, 0.01, 0.001, DEGREE, 0.01)   # UNIT(1:6): cm, mrad, deg, %
        for k, (wc, wh) in enumerate(((2, 3), (4, 5))):
            code = nint(w(wc))
            if code == 0 or w(wh) == 0:
                d[1 + 2 * k], d[2 + 2 * k] = 0.0, 0.0
            elif 1 <= code <= 6:
                d[1 + 2 * k], d[2 + 2 * k] = code, abs(w(wh) * unit[code - 1])
            else:                                 # TRAVEL prints an error and leaves DATA at 0
                raise DeckError(f"card {card.index}: slit coordinate code must be 0-6")
        conv = (0.01, 0.001, 0.01, 0.001, DEGREE, 0.01, 1.0)   # optional random addition
        for k in range(7):
            if nw >= 6 + k:
                d[5 + k] = w(6 + k) * conv[k]
    elif t == 9:                                  # repeat: NINT(WORK(2)) (0 ends the block)
        d[1] = nint(w(2))
    elif t == 14:                                 # one row of an arbitrary matrix
        nrow = nint(w(8))
        if not 1 <= nrow <= 6:
            raise DeckError(f"card {card.index}: matrix row {nrow} outside 1-6: TRAVEL reads "
                            "CONV(NROW) out of bounds")
        conv = (0.01, 0.001, 0.01, 0.001, 0.01, 0.01)   # cm, mrad, cm, mrad, % (sic, Q36), %
        d[7] = nrow
        for ib in range(1, 7):
            d[ib] = w(ib + 1) * conv[nrow - 1] / conv[ib - 1]
        if nw > 8:                                # second-order terms T(NROW, IB, IB2), IB2 >= IB
            d[8] = 0.0
            ipl = 9
            for ib in range(1, 7):
                for ib2 in range(ib, 7):
                    ipl += 1
                    d[ipl - 1] = w(ipl) * conv[nrow - 1] / (conv[ib - 1] * conv[ib2 - 1])
        else:
            d[8] = 1.0                            # no second-order matrix
    elif t in (18, 26):                           # sextupole, octupole: L [m], tip kG, a cm
        d[1] = w(2)
        d[2] = w(3) * 0.1
        d[3] = w(4) * 0.01
    elif t == 12:                                 # reference particle
        d[1] = w(2) * 0.01                        # X [m]
        d[2] = w(3) * 0.001                       # X' [rad]
        d[3] = w(4) * 0.01                        # Y [m]
        d[4] = w(5) * 0.001                       # Y' [rad]
        d[5] = w(6) * DEGREE                      # phase [rad]
        d[6] = w(7)                               # momentum [GeV/c]
        d[7] = w(8) if (nw >= 8 and w(8) > 0) else 0.0   # kinetic energy [GeV] (overrides)
        if nw >= 9:
            d[8] = w(9)                           # charge state (0 if not given, Q33)
        d[9] = w(10) if (nw == 10 and w(10) > 0) else 0.0   # rest mass [GeV] (0 if not given, Q33)
    elif t == 96:                                 # centre the beam: flags x, x', y, y', phase
        d[1:6] = [w(k) for k in range(2, 7)]
    elif t == 98:                                 # longitudinal folding flag
        d[1] = w(2)
    elif t == 99:                                 # card 22 voltage multiplier: flag, factor
        d[1], d[2] = w(2), w(3)
    elif t == 30:                                 # select 2D: plane, alpha, beta, epsilon
        d[1], d[2], d[3], d[4] = nint(w(2)), w(3), w(4), w(5)
    elif t == 8:                                  # scale factors x, x', y, y', phase, dp
        d[1:7] = [w(k) for k in range(2, 8)]
    elif t == 3:                                  # drift: length [m]
        d[1] = w(2)
    elif t == 19:                                 # solenoid: length [m], field kG -> T
        d[1] = w(2)
        d[2] = w(3) * 0.1
    elif t == 4:                                  # bending magnet
        d[1] = w(2)                               # length [m]
        d[2] = w(3) * 0.1                         # field kG -> T
        d[3] = w(4)                               # field gradient N
        d[4] = w(5) / 1.0e-4                      # BDB (2nd derivative of B)
        if nw >= 6:
            d[5] = w(6) * 0.01                    # half gap cm -> m
            d[6] = w(7)                           # entrance fringe flag
            d[7] = w(8) * DEGREE                  # entrance face angle [rad]
            d[8] = w(9) / 0.01                    # 1/R entrance face [1/m]
            d[9] = w(10)                          # exit fringe flag
            d[10] = w(11) * DEGREE                # exit face angle [rad]
            d[11] = w(12) / 0.01                  # 1/R exit face [1/m]
            d[12] = w(13)                         # first-order fringe integral
            d[13] = w(14)                         # second-order fringe integral
        else:
            d[13] = 0.5
    elif t == 5:                                  # quadrupole
        d[1] = w(2)                               # length [m]
        d[2] = w(3) * 0.1                         # pole-tip field kG -> T
        d[3] = w(4) * 0.01                        # aperture cm -> m
        if nw >= 5:
            d[4:8] = [w(5), w(6), w(7), w(8)]     # fringe flags and steps
    elif t == 85:                                 # Twiss rematch: plane, alpha, beta (raw)
        d[1:4] = [w(2), w(3), w(4)]
    elif t in (84, 86):                           # plane index / wanted percentage (raw)
        d[1] = w(2)
    elif t == 25:                                 # quadrupole options: NM, DB or COLTON, ANG or THIRD
        d[1:4] = [w(2), w(3), w(4)]
    elif t == 7:                                  # shift
        d[1:7] = [w(2) * 0.01, w(3) * 0.001, w(4) * 0.01, w(5) * 0.001,
                  w(6) * DEGREE, w(7) * 0.01]
    elif t == 13:                                 # aperture flags
        d[1] = w(2)
        d[2] = w(3) if nw == 3 else 0.0
    elif t == 15:                                 # aperture definition (squared radii)
        a = w(2) * 0.01
        d[1] = a * a
        if nw >= 3:
            a = w(3) * 0.01; d[2] = a * a
        if nw >= 4:
            a = w(4) * 0.01; d[3] = a * a
        if nw >= 5:
            a = w(5) * 0.01; d[4] = 0.5 * (a * a)
        if nw >= 6:
            d[5] = abs(w(6) * 0.01)
        if nw >= 7:
            d[6] = abs(w(7) * 0.01)
        if nw >= 8:
            d[7] = int(w(8))
    elif t in (16, 20):                           # RF phase coupler / beam rotation [deg -> rad]
        d[1] = w(2) * DEGREE
    elif t == 82:                                 # filter: plane, min, max, continuous flag
        d[1], d[2], d[3] = nint(w(2)), w(3), w(4)
        if nw >= 4:                               # (sic) NWORD >= 4: WORK(5), 0 if not given
            d[4] = w(5)
    elif t == 28:                                 # select ND: type, dimensions, 9 Twiss or emittance
        d[1], d[2] = nint(w(2)), w(3)
        if d[1] != 2:
            d[3:12] = [w(k) for k in range(4, 13)]
        else:
            d[3] = w(4)
    elif t == 88:                                 # sigma matrix entry: index, value
        d[1], d[2] = nint(w(2)), w(3)
    elif t == 29:                                 # linac flag: ANINT(WORK(2)) (only == 0 matters)
        d[1] = float(nint(w(2)))
    elif t == 17:                                 # second order flag: NINT(WORK(2))
        d[1] = nint(w(2))
    elif t == 70:                                 # acceptance output: file number
        d[1] = int(w(2))
    elif t == 21:                                 # RF phase calculation flag
        d[1] = w(2)
    elif t == 22:                                 # buncher cavity
        d[1] = w(2) * 1.0e6                       # MV -> V
        d[2] = w(3) * DEGREE                      # deg -> rad
        d[3] = nint(abs(w(4)))                    # harmonic
        if nw >= 4:
            d[4] = w(5)                           # E0 L T' (sic: NWORD >= 4, WORK(5))
    elif t == 23:                                 # step size
        d[1] = nint(abs(w(2)))
    elif t == 24:                                 # space charge
        d[1] = w(2) * 1.0e-3                      # mA -> A
        if d[1] < 0 and nw >= 3:
            d[2] = abs(0.01 * w(3))
        if d[1] > 0:
            if nw >= 3:
                d[2] = abs(0.01 * w(3))
            if nw >= 4:
                d[3] = abs(0.01 * w(4))
            d[4] = 10
            if nw >= 5 and nint(abs(w(5))) > 0:
                d[4] = nint(abs(w(5)))
            d[5] = 20
            if nw >= 6 and nint(abs(w(6))) > 0:
                d[5] = nint(abs(w(6)))
            if nw >= 7:
                d[6] = nint(abs(w(7)))
            if nw >= 8:
                d[7] = w(8)
            if nw >= 9:
                d[8] = abs(0.001 * w(9))
            if nw == 10:
                d[9] = w(10)
    elif t in (32, 33, 34):                       # output on/off + file number
        d[1] = w(2)
        d[2] = int(w(3))
    elif t in (36, 37, 38, 39):                   # beam output: file number + option
        d[1] = int(w(2))
        if nw >= 2:
            d[2] = w(3)
    elif 40 <= t <= 59:                           # field map (RdDeck CASE (40:59))
        d[1] = w(2)                               # effective length [m]
        d[2] = w(3)                               # file index
        d[3] = w(4) * DEGREE if nw >= 4 else 0.0  # RF phase [rad]
        typ = t % 10
        d[4:6] = 1.0                              # E, B scales
        if typ <= 3:
            if nw >= 5:
                d[4] = w(5)
            if nw >= 6:
                d[5] = w(6)
        elif typ <= 5:
            if nw >= 5:
                d[4] = w(5)
            if nw >= 6:
                raise DeckError(f"card {card.index}: too many parameters for type {t}")
            d[5] = 0.0
        elif typ <= 7:
            if nw >= 5:
                d[5] = w(5)
            if nw >= 6:
                raise DeckError(f"card {card.index}: too many parameters for type {t}")
            d[4] = 0.0
    elif 60 <= t <= 69:                           # absorber in a field map (RdDeck CASE (60:69))
        d[1] = w(2)                               # effective length [m]
        d[2:7] = [w(3), w(4), w(5), w(6), w(7)]   # Z, A, density [g/cm3], I [GeV], eps / eps0
        d[7] = w(8)                               # file index
        d[8] = w(9) * DEGREE if nw >= 9 else 0.0  # RF phase [rad]
        typ = t % 10
        d[9:11] = 1.0                             # E, B scales
        if typ <= 3:
            if nw >= 10:
                d[9] = w(10)
            if nw == 11:
                d[10] = w(11)
        elif typ <= 7:
            if nw == 11:
                raise DeckError(f"card {card.index}: too many parameters for type {t} (TRAVEL "
                                "stops)")
            k = 9 if typ <= 5 else 10
            if nw >= 10:
                d[k] = w(10)
            d[19 - k] = 0.0                       # the other scale
    elif t == 11:                                 # MAFIA 3D field (RayRun: commented out)
        # RdDeck checks INQUIRE(FILE=FNAME) with FNAME a local of ESETUP that card 11 never sets
        # (blank with -finit-local-zero): TRAVEL always stops here (Q49)
        raise DeckError(f"card {card.index}: card 11 (MAFIA field): TRAVEL stops, CANNOT OPEN FILE "
                        "(RdDeck never sets FNAME for it)")
        d[1] = w(2)
        d[2] = nint(w(3))
        d[3], d[4] = w(4), w(5)
        d[5] = nint(w(6))
        d[6] = w(7) * DEGREE
        d[7] = nint(w(8))
        for k in range(8, 14):
            d[k] = nint(w(k + 1))
        for k in range(14, 23):
            d[k] = w(k + 1)
        d[23] = w(24)
    elif t == 71:                                 # RFQ quadrant map
        if nw < 6:
            raise NotImplementedError(f"card {card.index}: card 71 with fewer than 6 words "
                                      "(TRAVEL reads stale WORK(5:6))")
        d[1] = w(2)
        d[2] = w(3)
        d[3] = w(4) * DEGREE
        d[4] = w(5)                               # E scale
        d[5] = w(6)                               # EORU: 0 even z step, 1 z from the map
    elif t == 1:                                  # random beam addition (D39)
        d[1:7] = [w(2) * 0.01, w(3) * 0.001, w(4) * 0.01, w(5) * 0.001, w(6) * DEGREE, w(7) * 0.01]
        d[7] = w(8) if nw == 8 else 0.0           # momentum shift [GeV/c]
    elif t == 10:                                 # absorber: L, Z, A, density, I, eps; X0, Moliere, B
        d[1:7] = [w(2), w(3), w(4), w(5), w(6), w(7)]
        d[7] = w(8) if nw >= 8 else 0.0
        d[8] = w(9) if nw >= 9 else 0.0
        d[9] = w(10) * 0.1 if nw >= 10 else 0.0   # kG -> T
    elif t == 27:                                 # accelerator column (D40, Q41)
        d[1] = w(2)                               # physical length [m]
        d[2] = w(3) * 1.0e6                       # accelerating voltage MV -> V
        d[3] = w(4) * 0.01                        # aperture radius cm -> m
    elif t == 87:                                 # new beam from a .DAT file: file number
        d[1] = w(2)
    elif t == 80:                                 # RF phase synchronisation of field maps
        d[1] = nint(w(2))
    elif t in (35, 72, 81, 83, 90, 91, 95, 97):  # output only, or no parameter used
        pass
    else:
        raise NotImplementedError(f"card type {t} (card {card.index}, line {card.line})")
    return d


def deck_data(deck: Deck) -> np.ndarray:
    return np.concatenate([card_data(c) for c in deck.cards]) if deck.cards else np.zeros(0)
