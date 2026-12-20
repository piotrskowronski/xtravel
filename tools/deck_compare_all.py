import sys, numpy as np
from pathlib import Path
from xtravel.deck import read_deck, deck_data
from xtravel.fortran import fortran_deck_data, REFERENCE_DIR
L4=Path('/box/Public/L4/Repository_al_oct2012'); L3=Path.home()/'cern/acc-models-linac3/sections'
beam=Path.home()/'cern/travel/tests/dtl/DTL_IN.DAT'
decks=[Path.home()/'cern/travel/tests/dtl/DTL.txt']+sorted(L4.rglob('*.txt'))+sorted(L3.rglob('*.in'))
for i,d in enumerate(decks):
    name=str(d).replace(str(L4),'L4').replace(str(L3),'L3').replace(str(Path.home()),'~')
    try:
        dk=read_deck(d); py=deck_data(dk)
    except NotImplementedError as e: print(f'SKIP {name}: {e}'); continue
    except Exception as e: print(f'PYERR {name}: {type(e).__name__} {e}'); continue
    try: fo=fortran_deck_data(d, beam, REFERENCE_DIR/f'runs/deckcmp/{i}')
    except Exception as e: print(f'FERR {name}: '+str(e).splitlines()[0]); continue
    if py.shape==fo.shape and np.array_equal(py.view('u8'),fo.view('u8')):
        print(f'OK   {name}: {len(dk.cards)} cards, {len(py)} words, bit-identical')
    else:
        print(f'DIFF {name}: py {py.shape} f {fo.shape}')
        m=min(len(py),len(fo)); bad=np.nonzero(py[:m].view('u8')!=fo[:m].view('u8'))[0]
        print('   first diffs at', bad[:5], py[bad[:5]], fo[bad[:5]])
