# Cards 40-59, 71 and 80: (r, z), (x, y, z) and RFQ field maps (EB2DMap.f90, EB3DMap.f90, EB3DMapRFQ.f90, d452ecc)

## Map file (EBINIT2D)
One header record, then one record per mesh point: `R Z ER EZ EPHI BR BZ BPHI` (types 0-3, 8, 9),
`R Z ER EZ` (4, 5), `R Z BR BZ` (6, 7); R, Z [cm], E [V/m], B [kG]. NMAXR / NMAXZ = number of strict
increases of R / Z over the records; R or Z fastest (RFIRST: R changed between records 1 and 2).
SOLF(IZ, IR, :) = (NINT(Z 1e4) / 1e6 [m], NINT(R 1e4) / 1e6 [m], EZ, ER, EPHI, 0.1 BZ, 0.1 BR, 0.1 BPHI [T]).
xtravel: `xtravel.fieldmap.read_map2d` (list-directed reads: values may span records).

## Card (RdDeck, RayRun)
`4T FLL 'file' [phase deg] [ESCALE] [BSCALE]` (types 4, 5: E scale only; 6, 7: B scale only).
FLL is cut to the map length; ZSTART = Z0 + (length - FLL) / 2; TSTART = -(PHI0 + DPHI) / (2 pi f),
or TEND of the previous map with card 80 on. NS2 = NS, or INT(FLL / 2 / ZSTEP) if FLL / 2 / NS < ZSTEP.
NS2 sections: [aperture] EBMAP2D(D2/2), SPACECHARGES(D2), RFPHASE(D2), EBMAP2D(D2/2); [aperture];
TEND = 0 if the next physical card is not a map of the same type.

## EBMAP2D(DLEN)
```
JZ1: last mesh line <= ZSTART; JZ2: last mesh line <= ZEND = ZSTART + DLEN
reference (x = y = 0, v = (0, 0, V0)), per interval IZ = JZ1..JZ2:
   L = z(IZ+1) - z (ZEND - z in the last); F = mean of lines IZ, IZ+1 at the first r line (Q44)
   RF: E cos(w T0), B sin(w T0); DT0 = L / V0, with E: L / ((V1 + V2) / 2), V2 from dW = Ez L q
   one DRKNYS step of DT0; V0 = vz; P0 = m sqrt(b^2 / (1 - b^2)); REFVAL0(IZ) = (V0, P0) at entry
particles: v from P0 (1 + dp), x', y'; T = TSTART + phase / w; per interval:
   lost if r outside [r1, rN]; IR: last line with r_j < r (MAXLOC); ratio in r
   F = (R1 P1 + R2 P2 + R1 P3 + R2 P4) / 2 (cylindrical -> Cartesian with cos, sin of the angle)
   DT = L / vz, with E: L / VAV; phase += w (DT - L / V0(IZ)) (Q47); one DRKNYS step of DT
   lost if vz <= 0 or v >= c; x' = vx / vz; dp = (P1 - P0(IZ)) / P0(IZ)
P0 = REFVAL0(2, JZ2); TSTART = TEND
DRKNYS: Runge-Kutta-Nystroem (4 force evaluations), force F0 q (E + v x B) with the relativistic
acceleration (c^2 F + gamma^2 (F (v.v - v_i^2) - ...)) / (c^2 gamma^2)
```

## Port (D37)
C kernel `trv_ebmap2d` (`fieldmap2d_trv.h`) for one half step, the reference and all particles in
TRAVEL's row order (IR, IR1 SAVEd across calls: Q46); state (ZSTART, ZEND, TSTART, TEND, RFADJUST,
IR, IR1, RFFIELD, RFBPHI) in one `FieldMapRun` per deck. glibc scalar cos / sin (the reference build
calls them scalar here, no libmvec). Validation: M1 6o (23 cases, synthetic maps of
`xtravel.fieldmap.write_test_maps`: Gaussian gap 10 cm, 2 MV/m, 0.3 T), 0 ULP, DTL beam included;
ALLCARDS 0 ULP.

## 3D maps (EBINIT3D, EBMAP3D)
File: header, then `X Y Z EX EY EZ BX BY BZ` (or E / B only), x fastest, then y, then z [cm, V/m,
kG]; QUAF(IZ, IX, IY, :) = (Z / 100, X / 100, Y / 100, EZ, EX, EY, 0.1 BZ, 0.1 BX, 0.1 BY), no
rounding. EBMAP3D as EBMAP2D, with: the reference on the central mesh line (IXC = FLOOR((NX - 1) / 2)
+ 1, the same in y) and the right components; particles: IX, IY the first lines with x_(IX+1) > x,
bilinear in (x, y) on the lines IZ and IZ + 1, then the mean of the two (no z interpolation); lost
outside [xmin, xmax] x [ymin, ymax]; no RFBPHI; NS2 = NS unless an RFQ map set POSS (Q48).
xtravel: `read_map3d` (Fortran-ordered QUAF), `FieldMap3DTrv`, C `trv_ebmap3d`; real-deck check:
LINAC4 MEBT chopper on, 0 ULP.

## Card 71: RFQ quadrant (EBINIT3DRFQ, EBMAP3DRFQ)
File: `XMIN YMIN ZMIN` (unused, POSS(1, :) = 0), `XMAX YMAX ZMAX` [m], `DX DY DZ` (EORU 0) or `DX DY`
(EORU 1), then per point (x fastest, then y, then z) `EX EY EZ` or `Z[cm] EX EY EZ` [V/m].
QUAF(IZ, IX, IY, :) = (EZ, EX, EY[, Z / 100]). Card: `71 FLL 'file' phase ESCALE EORU` (always RF E,
TYPFIELD = MOD(71 - 16, 10) = 5). Z0 = 0, FLDLENGTH = (NZ - 1) DZ or z(NZ) - z(1). EBMAP3DRFQ:
reference on x = y = 0 (QUAF(IZ, 1, 1)); particles lost outside [-XMAX, XMAX] x [-YMAX, YMAX];
IX = FLOOR(|x| / DX) + 1, IY likewise; bilinear in (|x|, |y|) on the lines IZ, IZ + 1, then their
mean; Ex, Ey times sign(x), sign(y). Port: `trv_ebmap3drfq`, D38, Q48, Q49.

## Native xsuite equivalent
None yet (N8, X4). Against a native integrator, expect: TRAVEL's field constant over each mesh
interval (mean of the two lines, no z interpolation), the reference's field slip (Q44), the phase
bookkeeping (Q47).
