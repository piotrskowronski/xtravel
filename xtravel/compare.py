"""M0.6 - compare two tracked beams, snapshot by snapshot, at the bit level.

Everything works on TRAVEL-unit coordinate arrays ``cord`` of shape (N, 9) (see
``xtravel.io.CORD_NAMES``), with row i the same particle on both sides. TRAVEL dumps
(``xtravel.fortran.read_trackdump``) give them directly; xsuite results give them via
``xtravel.coords.beam_from_particles``, which restores TRAVEL's particle order.

Precision measures (per coordinate, over particles alive on both sides):
- ULP distance: number of representable float64 values between the two numbers
  (0 = bit-identical; +0 and -0 are 1 ULP apart, since the bits differ);
- absolute difference, and relative difference |a - b| / max(|a|, |b|) (0 when both are 0);
- normalised difference ("norm"): |a - b| / rms of the reference coordinate over the compared
  particles. Per-particle ULP and relative differences blow up for coordinates near zero
  (a particle near the axis); the normalised difference measures the error at the scale of
  the beam, which is what matters where the port cannot be bit-exact (space charge).
Combined tolerance (D14, amending D10), per particle and coordinate, like numpy.isclose:
  within  <=>  relative difference <= rtol  OR  |a - b| <= atol * rms(reference coordinate).
A particle is out of tolerance only if it fails both. "Excess" = min(rel / rtol, norm / atol):
<= 1 means within. Defaults RTOL, ATOL come from TRAVEL's own sensitivity to a 1-ULP input
change on one DTL cell (tools/m0_compare.py): noise floor rtol 1e-13 with atol 5e-12, or
atol 1e-13 with rtol 3.5e-11; recalibrate for longer decks with the same tool.
Beam measures: loss set (particle and its CORD(7): NELM of the loss), centroids, rms and rms emittances.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .io import CORD_NAMES

RTOL = 1e-12      # D14 default relative tolerance
ATOL = 1e-11      # D14 default absolute tolerance, in units of the coordinate's rms
PHASE_SPACE = ("x", "xp", "y", "yp", "phi", "dp")           # columns 0-5
COMPARED = PHASE_SPACE + ("charge", "mass")                  # columns 0-5, 7, 8
COLUMN = {name: i for i, name in enumerate(CORD_NAMES)}
LOST = COLUMN["lost"]
SCALARS = ("p0", "rfphi", "wc")
PLANES = {"x": ("x", "xp"), "y": ("y", "yp"), "z": ("phi", "dp")}
# ULP histogram bins: 0, 1, 2, 3-4, 5-8, ..., then everything above 2**30
ULP_EDGES = np.array([0, 1, 2, 3] + [2 ** k + 1 for k in range(2, 31)], dtype=np.float64)

_SIGN = np.uint64(0x8000000000000000)


def _ordered_key(a: np.ndarray) -> np.ndarray:
    """Map float64 bit patterns to uint64 keys that increase with the float value."""
    # np.array(order="C") keeps 0-d inputs 0-d (ascontiguousarray would make them 1-d)
    u = np.array(a, dtype=np.float64, order="C", copy=None).view(np.uint64)
    return np.where(u & _SIGN, ~u, u | _SIGN)


def ulp_distance(a, b) -> np.ndarray:
    """Element-wise ULP distance between float64 arrays (uint64; exact, no overflow).
    NaN on one side only gives the maximum uint64 value; NaN on both sides gives 0 (a NaN
    carries no value: its sign and payload depend on the operation that made it)."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    ka, kb = _ordered_key(a), _ordered_key(b)
    d = np.where(ka >= kb, ka - kb, kb - ka)
    na, nb = np.isnan(a), np.isnan(b)
    return np.where(na & nb, np.uint64(0), np.where(na | nb, np.iinfo(np.uint64).max, d))


def relative_difference(a, b) -> np.ndarray:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    scale = np.maximum(np.abs(a), np.abs(b))
    na, nb = np.isnan(a), np.isnan(b)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(scale > 0, np.abs(a - b) / scale, 0.0)
    return np.where(na & nb, 0.0, np.where(na | nb, np.inf, r))


def ulp_histogram(ulp: np.ndarray) -> np.ndarray:
    """Counts in the bins of ``ulp_histogram_labels()``."""
    idx = np.searchsorted(ULP_EDGES, ulp.astype(np.float64), side="right") - 1
    return np.bincount(idx, minlength=len(ULP_EDGES))


def ulp_histogram_labels() -> list[str]:
    labels = []
    for lo, hi in zip(ULP_EDGES[:-1], ULP_EDGES[1:]):
        lo, hi = int(lo), int(hi) - 1
        labels.append(str(lo) if lo == hi else f"{lo}-{hi}")
    return labels + [f">{int(ULP_EDGES[-1]) - 1}"]


# ---- snapshots --------------------------------------------------------------------------

@dataclass
class Snapshot:
    """One beam state. ``key`` identifies the same state on both sides:
    (ncard, kind, isc) as in TRACKDUMP.BIN (kind 0 initial, 1 after card, 2/3 before/after SC)."""
    key: tuple
    cord: np.ndarray
    scalars: dict = field(default_factory=dict)
    ntype: int = 0

    @property
    def label(self) -> str:
        ncard, kind, isc = self.key
        return {0: "initial", 1: f"card {ncard}"}.get(
            kind, f"card {ncard} SC{isc} {'pre' if kind == 2 else 'post'}")


def snapshots_from_trackdump(records, kinds=(0, 1, 2, 3)) -> list[Snapshot]:
    return [Snapshot((r.ncard, r.kind, r.isc), r.cord, r.scalars, r.ntype)
            for r in records if r.kind in kinds]


# ---- beam moments -----------------------------------------------------------------------

def moments(cord: np.ndarray) -> dict:
    """Centroids, rms and rms emittances of the alive particles, TRAVEL units
    (emittance in m rad for x, y and rad for z = (phi, dp))."""
    c = np.asarray(cord)
    alive = c[:, LOST] == 0
    out = {"n_alive": int(alive.sum())}
    for plane, (u, up) in PLANES.items():
        a, ap = c[alive, COLUMN[u]], c[alive, COLUMN[up]]
        ma, map_ = a.mean(), ap.mean()
        da, dap = a - ma, ap - map_
        s11, s22, s12 = (da * da).mean(), (dap * dap).mean(), (da * dap).mean()
        out[f"mean_{u}"], out[f"mean_{up}"] = ma, map_
        out[f"rms_{u}"], out[f"rms_{up}"] = np.sqrt(s11), np.sqrt(s22)
        out[f"emit_{plane}"] = np.sqrt(max(s11 * s22 - s12 * s12, 0.0))
    return out


# ---- comparison -------------------------------------------------------------------------

@dataclass
class SnapshotComparison:
    key: tuple
    label: str
    ntype: int
    n: int
    n_alive_ref: int
    n_alive_test: int
    lost_only_ref: np.ndarray       # particle rows lost in ref only
    lost_only_test: np.ndarray
    lost_card_differs: np.ndarray   # lost on both sides, at different cards
    dead_rows_differ: np.ndarray    # lost on both sides, some CORD value not bit-identical
    coords: dict                    # name -> dict(max_ulp, max_abs, max_rel, identical, worst, hist)
    scalars: dict                   # name -> (ref, test, ulp)
    moments_ref: dict
    moments_test: dict
    rtol: float = RTOL
    atol: float = ATOL

    @property
    def n_out(self) -> int:
        """Particle-coordinate pairs outside the combined tolerance."""
        return sum(int(s["n_out"]) for s in self.coords.values())

    @property
    def max_excess(self) -> float:
        return max(float(s["max_excess"]) for s in self.coords.values())

    @property
    def loss_set_equal(self) -> bool:
        return not (len(self.lost_only_ref) or len(self.lost_only_test)
                    or len(self.lost_card_differs))

    @property
    def max_ulp(self) -> int:
        return max(int(s["max_ulp"]) for s in self.coords.values())

    @property
    def max_rel(self) -> float:
        return max(float(s["max_rel"]) for s in self.coords.values())

    @property
    def max_norm(self) -> float:
        return max(float(s["max_norm"]) for s in self.coords.values())

    def moment_rel(self, name: str) -> float:
        return float(relative_difference(self.moments_ref[name], self.moments_test[name]))


def compare_snapshots(ref: Snapshot, test: Snapshot, rtol: float = RTOL,
                      atol: float = ATOL) -> SnapshotComparison:
    a, b = np.asarray(ref.cord), np.asarray(test.cord)
    if a.shape != b.shape:
        raise ValueError(f"{ref.label}: shapes differ {a.shape} vs {b.shape}")
    la, lb = a[:, LOST], b[:, LOST]
    both = (la == 0) & (lb == 0)
    dead_both = (la != 0) & (lb != 0)
    coords = {}
    for name in COMPARED:
        j = COLUMN[name]
        x, y = a[both, j], b[both, j]
        ulp = ulp_distance(x, y)
        rel = relative_difference(x, y)
        worst = int(np.flatnonzero(both)[np.argmax(ulp)]) if ulp.size and ulp.max() else -1
        # |x - y| with NaN on both sides counted as equal, on one side as infinite
        nx, ny = np.isnan(x), np.isnan(y)
        with np.errstate(invalid="ignore"):
            adiff = np.where(nx & ny, 0.0, np.where(nx | ny, np.inf, np.abs(x - y)))
        max_abs = float(adiff.max()) if ulp.size else 0.0
        finite = x[np.isfinite(x)]
        rms = float(finite.std()) if finite.size else 0.0
        norm = max_abs / rms if rms > 0 else (0.0 if max_abs == 0 else float("inf"))
        # combined tolerance: out only if both relative and rms-scaled differences exceed
        with np.errstate(divide="ignore", invalid="ignore"):
            pnorm = (adiff / rms if rms > 0 else np.where(adiff == 0, 0.0, np.inf))
        excess = np.minimum(rel / rtol, pnorm / atol) if ulp.size else np.zeros(0)
        coords[name] = {
            "max_ulp": int(ulp.max()) if ulp.size else 0,
            "max_abs": max_abs,
            "max_norm": norm,
            "max_rel": float(rel.max()) if ulp.size else 0.0,
            "identical": float((ulp == 0).mean()) if ulp.size else 1.0,
            "worst": worst,
            "hist": ulp_histogram(ulp),
            "max_excess": float(excess.max()) if excess.size else 0.0,
            "n_out": int((excess > 1).sum()),
        }
    scalars = {}
    for s in SCALARS:
        if s in ref.scalars and s in test.scalars:
            r, t = ref.scalars[s], test.scalars[s]
            scalars[s] = (r, t, int(ulp_distance(r, t)))
    return SnapshotComparison(
        key=ref.key, label=ref.label, ntype=ref.ntype, n=len(a),
        n_alive_ref=int((la == 0).sum()), n_alive_test=int((lb == 0).sum()),
        lost_only_ref=np.flatnonzero((la != 0) & (lb == 0)),
        lost_only_test=np.flatnonzero((la == 0) & (lb != 0)),
        lost_card_differs=np.flatnonzero(dead_both & (la != lb)),
        dead_rows_differ=np.flatnonzero(dead_both & np.any(
            np.ascontiguousarray(a).view(np.uint64) != np.ascontiguousarray(b).view(np.uint64),
            axis=1)),
        coords=coords, scalars=scalars,
        moments_ref=moments(a), moments_test=moments(b), rtol=rtol, atol=atol)


@dataclass
class RunComparison:
    steps: list[SnapshotComparison]
    missing_in_test: list[tuple]
    missing_in_ref: list[tuple]

    @property
    def max_ulp(self) -> int:
        return max((s.max_ulp for s in self.steps), default=0)

    @property
    def max_rel(self) -> float:
        return max((s.max_rel for s in self.steps), default=0.0)

    @property
    def max_norm(self) -> float:
        return max((s.max_norm for s in self.steps), default=0.0)

    @property
    def max_excess(self) -> float:
        return max((s.max_excess for s in self.steps), default=0.0)

    @property
    def n_out(self) -> int:
        return sum(s.n_out for s in self.steps)

    @property
    def loss_sets_equal(self) -> bool:
        return all(s.loss_set_equal for s in self.steps)

    @property
    def max_scalar_ulp(self) -> int:
        """Largest ULP distance of the beam scalars (P0, RFPHI, WC) over all snapshots where
        both sides have them."""
        return max((u for st in self.steps for (_, _, u) in st.scalars.values()), default=0)

    @property
    def dead_rows_identical(self) -> bool:
        """Lost particles: every CORD value (TRAVEL resets x', y', phase, dp on a loss)
        bit-identical, at every snapshot."""
        return all(len(s.dead_rows_differ) == 0 for s in self.steps)

    def passes(self, max_ulp: int | None = None, max_rel: float | None = None,
               max_norm: float | None = None, combined: bool = False) -> bool:
        """``max_ulp``: per-particle kernels (D10). ``combined=True``: space charge (D14), every
        particle within rtol OR atol*rms as given to ``compare_runs``. ``max_rel`` and
        ``max_norm`` bound each measure on its own. Missing snapshots and loss-set
        differences always fail; ``max_ulp=0`` also requires bit-identical rows of lost
        particles."""
        ok = self.loss_sets_equal and not self.missing_in_test and not self.missing_in_ref
        if max_ulp is not None:
            ok &= self.max_ulp <= max_ulp
            ok &= self.max_scalar_ulp <= max_ulp
        if max_ulp == 0:
            ok &= self.dead_rows_identical
        if max_rel is not None:
            ok &= self.max_rel <= max_rel
        if max_norm is not None:
            ok &= self.max_norm <= max_norm
        if combined:
            ok &= self.n_out == 0
        return bool(ok)


def _by_key(snaps) -> dict:
    """{key: [snapshots with that key, in order]}: a key repeats when card 9 repeats a block."""
    out = {}
    for s in snaps:
        out.setdefault(s.key, []).append(s)
    return out


def pair_snapshots(ref, test):
    """Pair by key and, for a repeated key (card 9 blocks), by occurrence, in the reference order.
    Returns (pairs as a generator, a function giving (missing_in_test, missing_in_ref) once the
    generator is exhausted)."""
    tmap = _by_key(test)
    used, missing_test = {}, []

    def gen():
        for r in ref:
            k = r.key
            i = used.get(k, 0)
            lst = tmap.get(k, ())
            if i < len(lst):
                used[k] = i + 1
                yield r, lst[i]
            else:
                missing_test.append(k)

    def missing():
        return missing_test, [k for k, lst in tmap.items() for _ in range(len(lst) - used.get(k, 0))]

    return gen(), missing


def compare_runs(ref: list[Snapshot], test: list[Snapshot], rtol: float = RTOL,
                 atol: float = ATOL) -> RunComparison:
    """Pair snapshots by key (and occurrence), in the reference order. One snapshot pair is in
    memory at a time (memory-mapped dumps are read as they are compared). ``rtol``/``atol``: the
    combined tolerance (D14)."""
    pairs, missing = pair_snapshots(ref, test)
    steps = [compare_snapshots(r, t, rtol, atol) for r, t in pairs]
    miss_test, miss_ref = missing()
    return RunComparison(steps, missing_in_test=miss_test, missing_in_ref=miss_ref)


def tolerance_floor(ref: list[Snapshot], test: list[Snapshot],
                    rtols=(1e-14, 1e-13, 1e-12, 1e-11), atols=(1e-15, 1e-14, 1e-13, 1e-12)):
    """Smallest combined tolerance that ``test`` meets against ``ref`` (phase-space columns,
    all paired snapshots, streamed). Used to calibrate D14 on a 1-ULP perturbed run:
    for each rtol, the atol (x rms) needed so that every value is within; for each atol,
    the rtol needed. Returns (rows_by_rtol, rows_by_atol) of (given, needed, n_above_given)."""
    need_a = {r: [0.0, 0] for r in rtols}
    need_r = {a: [0.0, 0] for a in atols}
    for snap, other in pair_snapshots(ref, test)[0]:
        A, B = np.asarray(snap.cord), np.asarray(other.cord)
        both = (A[:, LOST] == 0) & (B[:, LOST] == 0)
        for name in PHASE_SPACE:
            x, y = A[both, COLUMN[name]], B[both, COLUMN[name]]
            d = np.abs(x - y)
            m = d > 0
            if not m.any():
                continue
            rms = x.std()
            rel = relative_difference(x[m], y[m])
            norm = d[m] / rms if rms > 0 else np.full(int(m.sum()), np.inf)
            for r in rtols:
                sel = rel > r
                if sel.any():
                    need_a[r][0] = max(need_a[r][0], float(norm[sel].max()))
                    need_a[r][1] += int(sel.sum())
            for a in atols:
                sel = norm > a
                if sel.any():
                    need_r[a][0] = max(need_r[a][0], float(rel[sel].max()))
                    need_r[a][1] += int(sel.sum())
    return ([(r, v[0], v[1]) for r, v in need_a.items()],
            [(a, v[0], v[1]) for a, v in need_r.items()])


# ---- report -----------------------------------------------------------------------------

def write_csv(cmp: RunComparison, path: Path) -> None:
    mom = ["mean_x", "mean_y", "mean_phi", "rms_x", "rms_y", "rms_phi",
           "emit_x", "emit_y", "emit_z"]
    head = ["step", "ncard", "kind", "isc", "ntype", "label", "n_alive_ref", "n_alive_test",
            "loss_set_equal"]
    for c in COMPARED:
        head += [f"{c}_max_ulp", f"{c}_max_abs", f"{c}_max_rel", f"{c}_max_norm",
                 f"{c}_identical", f"{c}_max_excess", f"{c}_n_out"]
    head += [f"{s}_ulp" for s in SCALARS] + [f"{m}_rel" for m in mom]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(head)
        for i, s in enumerate(cmp.steps):
            row = [i, *s.key, s.ntype, s.label, s.n_alive_ref, s.n_alive_test,
                   int(s.loss_set_equal)]
            for c in COMPARED:
                d = s.coords[c]
                row += [d["max_ulp"], repr(d["max_abs"]), repr(d["max_rel"]),
                        repr(d["max_norm"]), repr(d["identical"]), repr(d["max_excess"]),
                        d["n_out"]]
            row += [s.scalars[x][2] if x in s.scalars else "" for x in SCALARS]
            row += [repr(s.moment_rel(m)) for m in mom]
            w.writerow(row)


INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SERIES = ("#257de0", "#f47230", "#00b894")   # validated categorical slots 1-3 (light)


def _style(ax):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _card_ticks(ax, cmp):
    """x ticks at the after-card snapshots, labelled with the card number (thinned)."""
    gap = max(3, len(cmp.steps) // 15)     # minimum spacing between labelled ticks
    pos = []
    for i, s in enumerate(cmp.steps):
        if s.key[1] == 1 and (not pos or i - pos[-1] >= gap):
            pos.append(i)
    ax.set_xticks(pos, [str(cmp.steps[i].key[0]) for i in pos])
    ax.set_xlabel("card (ticks: state after the card)", color=INK2, fontsize=8)


def _all_zero(axes, values, top):
    """When a whole figure is zero, pin the axis (matplotlib would invent a range) and say so."""
    if max(values, default=0) == 0:
        for ax in np.atleast_1d(axes).flat:
            ax.set_ylim(0, top)
            ax.text(0.5, 0.5, "0 at every snapshot (bit-identical)", transform=ax.transAxes,
                    ha="center", va="center", color=INK2, fontsize=8)


def plot_report(cmp: RunComparison, outdir: Path, title: str) -> list[str]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    files = []
    x = np.arange(len(cmp.steps))

    # 1. max ULP per coordinate, element by element (small multiples, one series each)
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.2), sharex=True, sharey=True)
    for ax, name in zip(axes.flat, PHASE_SPACE):
        y = [s.coords[name]["max_ulp"] for s in cmp.steps]
        _style(ax)
        ax.plot(x, y, color=SERIES[0], linewidth=2, marker="o", markersize=3)
        ax.set_yscale("symlog", linthresh=1)
        ax.set_title(name, color=INK, fontsize=10, loc="left")
        _card_ticks(ax, cmp)
    _all_zero(axes, [s.coords[c]["max_ulp"] for s in cmp.steps for c in PHASE_SPACE], 10)
    for ax in axes[:, 0]:
        ax.set_ylabel("max ULP (0 = bit-identical)", color=INK2, fontsize=8)
    fig.suptitle(f"{title}: largest per-particle difference at each snapshot",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    files.append("max_ulp_by_step.png")
    fig.savefig(outdir / files[-1], dpi=120, facecolor="white")
    plt.close(fig)

    # 1b. max |difference| / rms per coordinate (scale-aware; small multiples)
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.2), sharex=True, sharey=True)
    for ax, name in zip(axes.flat, PHASE_SPACE):
        y = [s.coords[name]["max_norm"] for s in cmp.steps]
        _style(ax)
        ax.plot(x, y, color=SERIES[0], linewidth=2, marker="o", markersize=3)
        ax.set_yscale("symlog", linthresh=1e-17)
        ax.set_title(name, color=INK, fontsize=10, loc="left")
        _card_ticks(ax, cmp)
    _all_zero(axes, [s.coords[c]["max_norm"] for s in cmp.steps for c in PHASE_SPACE], 1e-15)
    for ax in axes[:, 0]:
        ax.set_ylabel("max |difference| / rms", color=INK2, fontsize=8)
    fig.suptitle(f"{title}: largest difference at the scale of the beam",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    files.append("max_norm_by_step.png")
    fig.savefig(outdir / files[-1], dpi=120, facecolor="white")
    plt.close(fig)

    # 1c. combined tolerance: max excess per coordinate, line at 1 = tolerance (D14)
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.2), sharex=True, sharey=True)
    for ax, name in zip(axes.flat, PHASE_SPACE):
        y = [s.coords[name]["max_excess"] for s in cmp.steps]
        _style(ax)
        ax.axhline(1, color=INK2, linewidth=1, linestyle="--")
        ax.plot(x, y, color=SERIES[0], linewidth=2, marker="o", markersize=3)
        ax.set_yscale("symlog", linthresh=1e-3)
        ax.set_title(name, color=INK, fontsize=10, loc="left")
        _card_ticks(ax, cmp)
    axes[0, -1].text(0.98, 0.5, "tolerance", transform=axes[0, -1].get_yaxis_transform(),
                     ha="right", va="bottom", color=INK2, fontsize=8)
    _all_zero(axes, [s.coords[c]["max_excess"] for s in cmp.steps for c in PHASE_SPACE], 10)
    for ax in axes[:, 0]:
        ax.set_ylabel("min(rel/rtol, |diff|/(atol rms))", color=INK2, fontsize=8)
    st = cmp.steps[0]
    fig.suptitle(f"{title}: combined tolerance (rtol {st.rtol:g} or atol {st.atol:g} x rms), "
                 f"worst particle", color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    files.append("excess_by_step.png")
    fig.savefig(outdir / files[-1], dpi=120, facecolor="white")
    plt.close(fig)

    # 2. relative difference of beam moments, by plane (3 series: slots 1-3, labelled)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.4), sharex=True, sharey=True)
    groups = {"centroid": ["mean_x", "mean_y", "mean_phi"],
              "rms size": ["rms_x", "rms_y", "rms_phi"],
              "rms emittance": ["emit_x", "emit_y", "emit_z"]}
    for ax, (gname, names) in zip(axes, groups.items()):
        _style(ax)
        for color, plane, m in zip(SERIES, ("x", "y", "z"), names):
            ax.plot(x, [s.moment_rel(m) for s in cmp.steps], color=color, linewidth=2,
                    label=plane)
        ax.set_yscale("symlog", linthresh=1e-16)
        ax.set_title(gname, color=INK, fontsize=10, loc="left")
        _card_ticks(ax, cmp)
    _all_zero(axes, [s.moment_rel(m) for s in cmp.steps for ns in groups.values() for m in ns],
              1e-14)
    axes[0].set_ylabel("relative difference", color=INK2, fontsize=8)
    axes[-1].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.suptitle(f"{title}: beam moments, relative difference test vs reference",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    files.append("moments_by_step.png")
    fig.savefig(outdir / files[-1], dpi=120, facecolor="white")
    plt.close(fig)

    # 3. ULP histogram at the last snapshot (one panel per coordinate)
    last = cmp.steps[-1]
    labels = ulp_histogram_labels()
    used = max(int(np.flatnonzero(last.coords[c]["hist"]).max(initial=0)) for c in PHASE_SPACE) + 1
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.2), sharex=True, sharey=True)
    for ax, name in zip(axes.flat, PHASE_SPACE):
        h = last.coords[name]["hist"][:used]
        _style(ax)
        ax.bar(np.arange(used), h, color=SERIES[0], width=0.8)
        ax.set_yscale("symlog", linthresh=1)
        ax.set_title(name, color=INK, fontsize=10, loc="left")
        ax.set_xticks(np.arange(used), labels[:used], rotation=60, fontsize=7)
    for ax in axes[:, 0]:
        ax.set_ylabel("particles", color=INK2, fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("ULP distance", color=INK2, fontsize=8)
    fig.suptitle(f"{title}: ULP distribution at {last.label}", color=INK, fontsize=11,
                 x=0.01, ha="left")
    fig.tight_layout()
    files.append("ulp_hist_last.png")
    fig.savefig(outdir / files[-1], dpi=120, facecolor="white")
    plt.close(fig)
    return files


def _fmt(v: float) -> str:
    return "0" if v == 0 else f"{v:.2e}"


def write_report(cmp: RunComparison, outdir: Path | str, title: str, description: str = "",
                 criterion: dict | None = None, plots: bool = True) -> Path:
    """Write ``report.md``, ``steps.csv`` and the PNG plots into ``outdir``.
    ``criterion``: keyword arguments of ``RunComparison.passes`` (e.g. ``{"max_ulp": 0}``)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    write_csv(cmp, outdir / "steps.csv")
    files = plot_report(cmp, outdir, title) if plots and cmp.steps else []
    last = cmp.steps[-1]
    L = [f"# {title}", "", "*Generated by `xtravel.compare.write_report`.*", ""]
    if description:
        L += [description, ""]
    if criterion is not None:
        st = cmp.steps[0] if cmp.steps else None
        crit = ", ".join(
            (f"every value within relative {st.rtol:g} OR {st.atol:g} x rms (D14)" if k == "combined"
             else f"{k} <= {v}") for k, v in criterion.items() if v is not None and v is not False)
        verdict = "**PASS**" if cmp.passes(**criterion) else "**FAIL**"
        L += [f"Criterion: {crit}, identical loss set, same snapshots. Result: {verdict}", ""]
    st = cmp.steps[0]
    L += ["## Summary", "",
          f"- Snapshots compared: {len(cmp.steps)}; missing in test: {len(cmp.missing_in_test)}, "
          f"missing in reference: {len(cmp.missing_in_ref)}",
          f"- Largest difference over all snapshots: {cmp.max_ulp} ULP, relative {_fmt(cmp.max_rel)}, "
          f"|difference| / rms {_fmt(cmp.max_norm)}",
          f"- Combined tolerance (D14: relative <= {st.rtol:g} OR |difference| <= {st.atol:g} x rms): "
          f"{cmp.n_out} particle-coordinate values outside over all snapshots; worst excess "
          f"{cmp.max_excess:.3g} (<= 1 is within)",
          f"- Loss sets identical at every snapshot: {'yes' if cmp.loss_sets_equal else '**no**'}",
          f"- Beam scalars (P0, RFPHI, WC), max ULP over all snapshots: {cmp.max_scalar_ulp}",
          f"- Lost particles' rows bit-identical at every snapshot: "
          f"{'yes' if cmp.dead_rows_identical else '**no**'}",
          f"- Particles: {last.n}; alive at the end: reference {last.n_alive_ref}, "
          f"test {last.n_alive_test}", ""]
    if not cmp.loss_sets_equal:
        bad = next(s for s in cmp.steps if not s.loss_set_equal)
        L += [f"First loss-set difference at {bad.label}: lost only in reference "
              f"{bad.lost_only_ref[:10].tolist()}, only in test {bad.lost_only_test[:10].tolist()}, "
              f"different card {bad.lost_card_differs[:10].tolist()}", ""]
    L += [f"## Final state ({last.label})", "",
          "| coordinate | max ULP | max abs | max rel | max abs / rms | excess (D14) | outside | bit-identical | worst particle (ULP) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for c in COMPARED:
        d = last.coords[c]
        L.append(f"| {c} | {d['max_ulp']} | {_fmt(d['max_abs'])} | {_fmt(d['max_rel'])} | "
                 f"{_fmt(d['max_norm'])} | {d['max_excess']:.3g} | {d['n_out']} | "
                 f"{100 * d['identical']:.2f} % | {d['worst'] if d['worst'] >= 0 else '-'} |")
    L += ["", "| scalar | reference | test | ULP |", "|---|---|---|---|"]
    for s, (r, t, u) in last.scalars.items():
        L.append(f"| {s} | {r!r} | {t!r} | {u} |")
    L += ["", "| moment | relative difference |", "|---|---|"]
    for m in ("mean_x", "mean_y", "mean_phi", "rms_x", "rms_y", "rms_phi",
              "emit_x", "emit_y", "emit_z"):
        L.append(f"| {m} | {_fmt(last.moment_rel(m))} |")
    L += ["", "## Element by element", "",
          "Largest ULP over all coordinates, and the first snapshot where any difference appears:", ""]
    first = next((s for s in cmp.steps if s.max_ulp), None)
    L += [f"- first difference: {first.label if first else 'none'}", ""]
    for f in files:
        L += [f"![{f}]({f})", ""]
    L += ["Per-snapshot numbers: `steps.csv`.", ""]
    path = outdir / "report.md"
    path.write_text("\n".join(L))
    return path
