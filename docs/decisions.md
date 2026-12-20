# Decision log

| Date | # | Decision | Alternatives considered | Why |
|---|---|---|---|---|
| 2026-12-20 | D1 | `xtravel` is a separate xsuite family package, modelled on xcoll and aimed at the `xsuite` meta-package. Generic physics found in M4 goes into xtrack/xfields as native elements through upstream PRs. | (a) put the `*Trv` elements directly into the xtrack/xfields forks; (b) a stand-alone tool outside xsuite | `*Trv` are bit-exact TRAVEL copies, quirks included, so they don't belong in the core. No rebasing of fast-moving forks. xcoll shows that a separate repo can still be part of the xsuite distribution. |
| 2026-12-20 | D9 | The reference is our Linux gfortran build of `d501fb6`, not production TRAVEL. | production TRAVEL (Windows `Travel`, `TravelDNoll`) | Production still has bugs that break compilation and running on Linux. The version difference does not matter for validating the port. |
| 2026-12-20 | D10 | Precision acceptance: 0 ULP for per-particle kernels (a few ULP only with a documented reason), ≤ 1e-13 relative for space charge on a serial context. | looser statistical agreement | Accepted by P. Skowronski |
| 2026-12-20 | D11 | Licence: Apache-2.0, the same as xtrack, xfields, xcoll and the `xsuite` meta-package. The GPL-3.0 LICENSE created by GitHub was replaced. | GPL-3.0 | GPL terms could block inclusion in the xsuite meta-package (D1). |
