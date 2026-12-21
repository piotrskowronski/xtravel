# M0.5: TRAVEL beam <-> xt.Particles round trip

Generated 2026-12-20 by `tools/m0_coordinates.py`. For each beam: `beam_from_particles(particles_from_beam(beam, frame), beam, frame)` compared bit for bit with the input. Each cell: % of particles exact / maximum error in ULP.

## frame = `travel`

| Beam | N | x | x' | y | y' | phase | delta | lost | charge | mass | P0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Linac4 DTL input (H-) | 89204 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | exact |
| Linac4 CCDTL input | 89203 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | exact |
| LINAC3 RFQ output (Pb29+) | 14561 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | exact |

## frame = `native`

| Beam | N | x | x' | y | y' | phase | delta | lost | charge | mass | P0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Linac4 DTL input (H-) | 89204 | 100.00 / 0 | 99.79 / 1 | 100.00 / 0 | 99.76 / 1 | 83.02 / 2 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | exact |
| Linac4 CCDTL input | 89203 | 100.00 / 0 | 99.95 / 1 | 100.00 / 0 | 99.96 / 1 | 83.59 / 2 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | exact |
| LINAC3 RFQ output (Pb29+) | 14561 | 100.00 / 0 | 99.64 / 1 | 100.00 / 0 | 99.74 / 1 | 72.27 / 2 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | 100.00 / 0 | exact |

Conclusion (D12): only the TRAVEL frame is exact, so the `*Trv` elements work in it; conversion to the native frame happens only at boundaries with native xsuite elements.
