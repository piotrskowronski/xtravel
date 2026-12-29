"""M0.4 validation: Python deck reader vs TRAVEL's own READDECK, on every deck we have.

For each candidate file the instrumented TRAVEL build (patch 0002) dumps its DATA
array; the Python reader builds the same array. Cards whose conversion is ported
must agree bit for bit; cards not yet ported are listed. Writes
docs/validation/m0_deck_parser/report.md.
"""
from __future__ import annotations

import collections
import datetime
import sys
from pathlib import Path

import numpy as np

from xtravel.deck import NU, SUPPORTED, DeckError, card_data, read_deck
from xtravel.reference.fortran import REFERENCE_DIR, fortran_deck_data
from xtravel.reference.repos import linac4_repository

ROOT = Path(__file__).resolve().parent.parent
HOME = Path.home()


def _l4():
    try:
        return linac4_repository()
    except FileNotFoundError:
        return Path("/box/Public/L4/Model_Repository_al_oct2012")   # reported as missing


SOURCES = {
    "TRAVEL tests": HOME / "cern/travel/tests",
    "L4": _l4(),
    "L3": HOME / "cern/acc-models-linac3/sections",
}
BEAM = HOME / "cern/travel/tests/dtl/DTL_IN.DAT"
COMMIT = "d452ecc+dump"


def candidates():
    for tag, root in SOURCES.items():
        for p in sorted(list(root.rglob("*.txt")) + list(root.rglob("*.in"))):
            if p.stat().st_size < 2_000_000:          # skip text beam files
                yield tag, root, p


def compare(path: Path, workdir: Path):
    try:
        deck = read_deck(path)
        py_err = None
    except DeckError as e:
        deck, py_err = None, str(e)
    try:
        fo = fortran_deck_data(path, BEAM, workdir, commit=COMMIT)
        f_err = None
    except Exception as e:                            # TRAVEL refused the file
        out = (workdir / "stdout.txt").read_text() if (workdir / "stdout.txt").exists() else str(e)
        f_err = next((ln.strip() for ln in out.splitlines()
                      if "FATAL" in ln or "runtime error" in ln), "no dump")
        fo = None
    if py_err and f_err:
        return "both reject", f"Python: {py_err}; TRAVEL: {f_err}"
    if f_err:
        return "TRAVEL rejects", f_err
    if py_err:
        return "MISMATCH", f"only Python rejects: {py_err}"
    types = [c.ntype for c in deck.cards]
    if any(t not in NU for t in types):
        return "MISMATCH", f"unknown card type in {sorted(set(types) - set(NU))}"
    offs = np.cumsum([0] + [NU[t] for t in types])
    if offs[-1] != len(fo):
        return "MISMATCH", f"DATA length {offs[-1]} vs TRAVEL {len(fo)}"
    bad, unported = [], collections.Counter()
    for c, a, b in zip(deck.cards, offs[:-1], offs[1:]):
        if c.ntype not in SUPPORTED:
            unported[c.ntype] += 1
        elif not np.array_equal(card_data(c).view(np.uint64), fo[a:b].view(np.uint64)):
            bad.append(c.index)
    if bad:
        return "MISMATCH", f"cards {bad[:10]} differ"
    n = len(deck.cards) - sum(unported.values())
    detail = f"{len(deck.cards)} cards; {n} ported cards bit-identical"
    if unported:
        detail += "; not ported: " + ", ".join(f"{t}x{k}" for t, k in sorted(unported.items()))
        return "partial", detail
    return "identical", detail


def main():
    rows = []
    work = REFERENCE_DIR / "runs/m0_deck_parser"
    for i, (tag, root, p) in enumerate(candidates()):
        status, detail = compare(p, work / str(i))
        rows.append((status, f"{tag}/{p.relative_to(root)}", detail))
        print(f"{status:15s} {rows[-1][1]}: {detail}", flush=True)
    counts = collections.Counter(r[0] for r in rows)
    order = ["MISMATCH", "identical", "partial", "both reject", "TRAVEL rejects"]
    md = [
        "# M0.4: deck reader vs TRAVEL READDECK",
        "",
        f"Generated {datetime.date.today()} by `tools/m0_deck_parser.py`, against the "
        f"TRAVEL build `{COMMIT}` (HEAD plus patch 0002, which dumps the parsed DATA array "
        "and stops before tracking).",
        "",
        "Every `*.txt` and `*.in` file under the TRAVEL tests, the LINAC4 repository and the "
        "LINAC3 model is tried (files over 2 MB are text beam files and are skipped). Many are "
        "not decks; TRAVEL rejects those.",
        "",
        "| Result | Files |", "|---|---|",
        *[f"| {k} | {counts[k]} |" for k in order],
        "",
        "- **identical**: every card bit-identical to TRAVEL's DATA array.",
        "- **partial**: the cards whose conversion is ported are bit-identical; the others are listed.",
        "- **both reject**: Python and TRAVEL refuse the file, for the reason shown.",
        "- **TRAVEL rejects**: not a deck (data tables, readme files); TRAVEL refuses it. The Python "
        "reader does not validate card types or argument counts, so it may accept such files.",
        "- **MISMATCH**: must be zero.",
        "",
    ]
    for k in order:
        sel = [r for r in rows if r[0] == k]
        if not sel or k == "TRAVEL rejects":
            continue
        md += [f"## {k}", "", "| File | Detail |", "|---|---|",
               *[f"| `{f}` | {d} |" for _, f, d in sel], ""]
    sel = [r for r in rows if r[0] == "TRAVEL rejects"]
    md += ["## TRAVEL rejects", "", f"{len(sel)} files, e.g.:", "",
           *[f"- `{f}`: {d}" for _, f, d in sel[:8]], ""]
    out = ROOT / "docs/validation/m0_deck_parser/report.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(md))
    print(counts)
    return 1 if counts["MISMATCH"] else 0


if __name__ == "__main__":
    sys.exit(main())
