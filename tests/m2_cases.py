"""M2 lattice: about 3 MeV protons at 352.21 MHz, D Q D C D Q D C D Q D C D from the first cells
of the LINAC4 DTL deck (tests/dtl/DTL.txt cards 10-22). The beam is the DTL input beam as protons
(xtravel.beams.proton_beam), so every field sign of the H- deck is flipped (quadrupole gradients,
gap voltages, E0LT'): charge x field, and so the dynamics, stay those of the DTL.

Card 21 sits directly before the first gap (Q11: a drift in between would discard its phase).
Aperture as DTL.txt: 13 1 1 and a 10 mm circle. Cards 33/34 make TRAVEL write AvgOut/RMSOut,
which tests/tools compare with xtravel.stats.moments."""

CURRENTS = {"sc_off": None, "i0": 0.0, "i30": 30.0, "i62": 62.44}     # card 24 current [mA]
NS = (1, 4)


def _quad(b_kg_hminus, name):
    return f'5 0.045 {-b_kg_hminus} 100 0 0 0 0 "{name}";'


def _gap(mv, deg, e0ltp, name):
    return f'22 {-mv} {deg} 1 {-e0ltp} "{name}";'


def lattice_deck(current_ma, ns):
    """Deck body (plain newlines) of the M2 lattice; current_ma None = no card 24."""
    lines = ["34 1 'RMSOut.xls';", "33 1 'AvgOut.xls';"]
    if current_ma is not None:
        lines.append(f"24 {current_ma} 0 0 0 0 0 0 0 0;")
    lines += ["13 1 1;", '15 1 0 0 0 0 0 "aperture 10 mm radius";', f"23 {ns};",
              '3 0.012095 "D1";', _quad(313.752, "Q1"), '3 0.01223 "D2";', '21 1 "rf phase";',
              _gap(-0.164987, -34.7, -8.54262832460478E-02, "C1"), '3 0.01284 "D3";',
              _quad(503.308, "Q2"), '3 0.012955 "D4";',
              _gap(-0.169952, -34.4, -8.51980755626359E-02, "C2"), '3 0.013545 "D5";',
              _quad(-530.998, "Q3"), '3 0.013735 "D6";',
              _gap(-0.174753, -34.1, -8.53073809763169E-02, "C3"), '3 0.014315 "D7";']
    return "\n".join(lines)


CASES = {f"{c}_ns{ns}": (f"M2 lattice, {'no space charge' if i is None else f'SC {i} mA'}, "
                         f"NS = {ns}", lattice_deck(i, ns))
         for c, i in CURRENTS.items() for ns in NS}
