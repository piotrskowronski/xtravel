"""TRAVEL beam files: binary .DAT, and the text format of cards 39 / TXTREAD (``read_txt``).

Layout written by ``DATWRITE`` (Output_mod.f90), stream access, no record markers:

    3 B marker | 80 B title | 3 B marker | 24 B date | 24 B time
    2 B marker | P0 [GeV/c], PHI0 [rad], FREQ [Hz], MASS [GeV/c2], CHARGE   (5 reals)
    2 B marker | int32 number of particles | 1 B marker
    per particle: 4 B marker | CORD(1:9) (9 reals) | 2 B marker

Reals are 8 bytes in our gfortran build (-fdefault-real-8). Older Windows builds
may have written 4-byte reals or the other byte order; ``read_dat`` detects the
variant from the file size and the plausibility of the header.
Packed variant (LINAC4 `3.chopper/chop_in.DAT`, 2010): the same header, then one 4 B
marker, CORD(1:9) of all particles without per-particle markers, and a 4 B trailer.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

_M_HEAD = bytes([253, 65, 1])
_M_DATE = bytes([1, 73, 192])
_M_REF = bytes([196, 160])
_M_NUM = bytes([164, 16])
_M_PART_A = bytes([35, 1, 0, 0])
_M_PART_B = bytes([1, 49])

CORD_NAMES = ("x", "xp", "y", "yp", "phi", "dp", "lost", "charge", "mass")


@dataclass
class TravelBeam:
    """Content of a TRAVEL .DAT file, in TRAVEL's own units.

    ``cord`` has shape (N, 9): x [m], x' [rad], y [m], y' [rad], phase [rad],
    dp/p [1], loss flag (0 = alive), charge state [1], rest mass [GeV/c2].
    """
    p0: float        # reference momentum [GeV/c]
    phi0: float      # reference phase [rad]
    freq: float      # RF frequency [Hz]
    mass: float      # reference mass [GeV/c2]
    charge: float    # reference charge state
    cord: np.ndarray
    title: str = "TRAVEL BEAM DATA FILE"
    date: str = ""
    time: str = ""
    real_dtype: str = "<f8"

    @property
    def n(self) -> int:
        return self.cord.shape[0]

    @property
    def alive(self) -> np.ndarray:
        return self.cord[:, 6] == 0

    def same_data(self, other: "TravelBeam") -> bool:
        """Bit-identical reference values and particle coordinates."""
        ref = np.array([self.p0, self.phi0, self.freq, self.mass, self.charge])
        oref = np.array([other.p0, other.phi0, other.freq, other.mass, other.charge])
        return (ref.tobytes() == oref.tobytes()
                and self.cord.shape == other.cord.shape
                and self.cord.tobytes() == other.cord.tobytes())

    def data_sha256(self) -> str:
        """Fingerprint of exactly what ``same_data`` compares (header date/time excluded),
        in a fixed byte order, so runs on different machines can be compared."""
        import hashlib
        ref = np.array([self.p0, self.phi0, self.freq, self.mass, self.charge], dtype="<f8")
        h = hashlib.sha256(ref.tobytes())
        h.update(np.asarray(self.cord.shape, dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(self.cord, dtype="<f8").tobytes())
        return h.hexdigest()


def _layout(rsize: int, n: int) -> int:
    return 3 + 80 + 3 + 48 + 2 + 5 * rsize + 2 + 4 + 1 + n * (4 + 9 * rsize + 2)


def read_dat(path: str | Path) -> TravelBeam:
    raw = Path(path).read_bytes()
    if raw[:3] != _M_HEAD or raw[83:86] != _M_DATE:
        raise ValueError(f"{path}: not a TRAVEL .DAT file (bad header markers)")
    title = raw[3:83].decode("latin-1").strip()
    date = raw[86:110].decode("latin-1").strip()
    time = raw[110:134].decode("latin-1").strip()
    for rsize, order in ((8, "<"), (8, ">"), (4, "<"), (4, ">")):
        dt = np.dtype(f"{order}f{rsize}")
        off = 134 + 2
        ref = np.frombuffer(raw, dtype=dt, count=5, offset=off)
        off += 5 * rsize + 2
        n = int(np.frombuffer(raw, dtype=f"{order}i4", count=1, offset=off)[0])
        if n < 0 or _layout(rsize, n) != len(raw):
            continue
        off += 4 + 1
        rec = np.dtype([("a", "V4"), ("c", dt, (9,)), ("b", "V2")])
        parts = np.frombuffer(raw, dtype=rec, count=n, offset=off)
        cord = parts["c"].astype(np.float64)
        return TravelBeam(*[float(v) for v in ref], cord=cord, title=title,
                          date=date, time=time, real_dtype=dt.str)
    head = 134 + 2 + 40 + 2 + 4 + 1                     # packed variant, 8-byte reals
    n = int(np.frombuffer(raw, dtype="<i4", count=1, offset=head - 5)[0])
    if n >= 0 and head + 4 + 72 * n + 4 == len(raw):
        ref = np.frombuffer(raw, dtype="<f8", count=5, offset=136)
        cord = np.frombuffer(raw, dtype="<f8", count=9 * n, offset=head + 4).reshape(n, 9).copy()
        return TravelBeam(*[float(v) for v in ref], cord=cord, title=title, date=date,
                          time=time, real_dtype="<f8")
    raise ValueError(f"{path}: size {len(raw)} matches no known .DAT layout")


def write_dat(path: str | Path, beam: TravelBeam, write_dead: bool = True) -> None:
    """Write ``beam`` in the layout of ``DATWRITE`` (8-byte little-endian reals)."""
    cord = beam.cord if write_dead else beam.cord[beam.alive]
    n = cord.shape[0]
    with open(path, "wb") as f:
        f.write(_M_HEAD + beam.title.ljust(80)[:80].encode("latin-1") + _M_DATE)
        f.write(beam.date.ljust(24)[:24].encode("latin-1"))
        f.write(beam.time.ljust(24)[:24].encode("latin-1"))
        f.write(_M_REF + np.array([beam.p0, beam.phi0, beam.freq, beam.mass,
                                   beam.charge], "<f8").tobytes())
        f.write(_M_NUM + np.int32(n).astype("<i4").tobytes() + bytes([20]))
        rec = np.dtype([("a", "V4"), ("c", "<f8", (9,)), ("b", "V2")])
        out = np.zeros(n, dtype=rec)
        out["a"] = np.frombuffer(_M_PART_A, dtype="V4")[0]
        out["b"] = np.frombuffer(_M_PART_B, dtype="V2")[0]
        out["c"] = cord
        f.write(out.tobytes())


def _fortran_float(tok: str) -> float:
    return float(tok.replace("D", "E").replace("d", "e"))


def read_txt(path: str | Path) -> TravelBeam:
    """TRAVEL text beam (``TXTWRITE`` / ``TXTREAD``, Output_mod.f90): title line, FLNB1 FLNB2 line,
    then P0 [GeV/c], PHI0 [rad], FREQ [Hz], MASS [GeV/c2], CHARGE and the number of particles, one
    per line (list-directed, trailing ``!comment``), then per particle ``NR CORD(1:9)`` (``D``
    exponents allowed). Also accepts the variant without the two header lines (some Path Manager /
    IBSimu exports), recognised by ``!REFERENCE MOMENTUM`` on the first line. Not read by TRAVEL's
    main program (``TravMain`` reads .DAT only: Path Manager converts with ``Txt2Dat.exe``)."""
    lines = Path(path).read_text(encoding="latin-1").splitlines()
    if lines and "!REFERENCE MOMENTUM" in lines[0].upper():
        title, flnb, k = "", "", 0
    else:
        title, flnb, k = lines[0].strip(), lines[1].split(), 2
    vals = [_fortran_float(lines[k + i].split()[0]) for i in range(5)]
    n = int(lines[k + 5].split()[0])
    rows = [ln.split() for ln in lines[k + 6:k + 6 + n]]
    if len(rows) != n or any(len(r) < 10 for r in rows):
        raise ValueError(f"{path}: expected {n} particle lines of NR + 9 values")
    cord = np.array([[_fortran_float(t) for t in r[1:10]] for r in rows], dtype=np.float64)
    date, time_ = (flnb + ["", ""])[:2] if flnb else ("", "")
    return TravelBeam(*vals, cord=cord.reshape(n, 9), title=title or "TRAVEL BEAM DATA FILE",
                      date=date, time=time_)


def _e25_15(v: float) -> str:
    """Fortran E25.15 (0.ddddddddddddddd E+xx, 15 significant digits) for finite values with a
    decimal exponent below 100 in magnitude."""
    if v == 0.0:
        return "0.000000000000000E+00".rjust(25)
    m, e = f"{v:.14e}".split("e")
    sign = "-" if m.startswith("-") else ""
    digits = m.lstrip("-").replace(".", "")
    return f"{sign}0.{digits}E{int(e) + 1:+03d}".rjust(25)


def write_txt(path: str | Path, beam: TravelBeam, write_dead: bool = False) -> None:
    """Write ``beam`` as ``TXTWRITE`` does (card 39): the alive particles, or all with
    ``write_dead``; particle lines ``I7, 9(1X, E25.15)``. Header numbers are written with
    Python's repr (TRAVEL uses list-directed output; ``read_txt`` reads both)."""
    keep = np.ones(len(beam.cord), bool) if write_dead else beam.cord[:, 6] == 0
    idx = np.nonzero(keep)[0]
    out = [beam.title, f"{beam.date} {beam.time}".strip()]
    for v, c in ((beam.p0, "REFERENCE MOMENTUM [GeV/c]"), (beam.phi0, "REFERENCE PHASE [rad]"),
                 (beam.freq, "FREQUENCY [Hz]"), (beam.mass, "REFERENCE MASS [GeV/c2]"),
                 (beam.charge, "REFERENCE CHARGE STATE")):
        out.append(f" {v!r}  !{c}")
    out.append(f" {len(idx)}  !NUMBER OF PARTICLES")
    for nr in idx:
        out.append(f"{nr + 1:7d}" + "".join(" " + _e25_15(float(v)) for v in beam.cord[nr]))
    Path(path).write_text("\n".join(out) + "\n", encoding="latin-1")


def flag_dead(beam: TravelBeam) -> TravelBeam:
    """TRAVEL's FLAGDEAD (Output_mod.f90:978), which TravMain calls on every input beam:
    a particle dead in the file (CORD(7) /= 0) or without positive momentum (CORD(6) <= -1)
    gets CORD(7) = -1. Apply it to a beam before tracking it like TRAVEL does."""
    import dataclasses
    cord = beam.cord.copy()
    dead = (cord[:, 5] <= -1) | (cord[:, 6] != 0)
    cord[dead, 6] = -1.0
    return dataclasses.replace(beam, cord=cord)

