"""M0.6 comparison library: ULP arithmetic, loss sets, moments, run pairing, report."""
import numpy as np
import pytest

from xtravel.reference.compare import (ATOL, RTOL, Snapshot, compare_runs, compare_snapshots, moments,
                             relative_difference, ulp_distance, ulp_histogram,
                             ulp_histogram_labels, write_report)


def test_ulp_distance_known_values():
    one = np.float64(1.0)
    assert ulp_distance(one, one) == 0
    assert ulp_distance(one, np.nextafter(one, 2)) == 1
    assert ulp_distance(one, np.nextafter(one, 0)) == 1
    step = one
    for _ in range(5):
        step = np.nextafter(step, 2)
    assert ulp_distance(one, step) == 5 == ulp_distance(step, one)
    # across zero: smallest subnormals of opposite sign are 3 ULP apart (-d, -0, +0, +d)
    tiny = np.nextafter(0.0, 1.0)
    assert ulp_distance(-tiny, tiny) == 3
    assert ulp_distance(0.0, -0.0) == 1          # bits differ
    assert ulp_distance(-2.0, -2.0) == 0
    assert ulp_distance(np.nan, 1.0) == np.iinfo(np.uint64).max
    # extremes do not overflow
    big = np.finfo(np.float64).max
    assert ulp_distance(-big, big) == 2 * (0x7FEFFFFFFFFFFFFF) + 1


def test_relative_difference():
    assert relative_difference(0.0, 0.0) == 0
    assert relative_difference(1.0, 0.0) == 1
    assert relative_difference(2.0, 1.0) == 0.5


def test_ulp_histogram_bins():
    labels = ulp_histogram_labels()
    assert labels[:5] == ["0", "1", "2", "3-4", "5-8"]
    h = ulp_histogram(np.array([0, 0, 1, 2, 3, 4, 5, 8, 9, 2 ** 40], dtype=np.uint64))
    assert h[:6].tolist() == [2, 1, 1, 2, 2, 1]
    assert h[-1] == 1 and h.sum() == 10


def beam(n=1000, seed=1):
    rng = np.random.default_rng(seed)
    c = np.zeros((n, 9))
    c[:, :6] = rng.normal(size=(n, 6)) * [1e-3, 1e-3, 1e-3, 1e-3, 0.1, 1e-3]
    c[:, 7], c[:, 8] = -1.0, 0.938
    return c


def test_identical_snapshots():
    c = beam()
    s = compare_snapshots(Snapshot((1, 1, 0), c), Snapshot((1, 1, 0), c.copy()))
    assert s.max_ulp == 0 and s.max_rel == 0 and s.loss_set_equal
    assert all(d["identical"] == 1 for d in s.coords.values())


def test_perturbation_is_located():
    a = beam()
    b = a.copy()
    v = b[123, 1]
    for _ in range(7):
        v = np.nextafter(v, np.inf)
    b[123, 1] = v
    s = compare_snapshots(Snapshot((1, 1, 0), a), Snapshot((1, 1, 0), b))
    assert s.coords["xp"]["max_ulp"] == 7 and s.coords["xp"]["worst"] == 123
    assert s.coords["x"]["max_ulp"] == 0 and s.max_ulp == 7
    assert s.coords["xp"]["identical"] == pytest.approx(999 / 1000)
    d = s.coords["xp"]
    assert d["max_norm"] == pytest.approx(d["max_abs"] / a[:, 1].std())
    assert s.coords["charge"]["max_norm"] == 0      # rms 0 and no difference


def test_loss_sets():
    a, b = beam(), beam()
    a[5, 6] = 12          # lost at card 12 in both
    b[5, 6] = 12
    a[7, 6] = 3           # lost only in ref
    b[9, 6] = 4           # lost only in test
    a[11, 6], b[11, 6] = 5, 6      # lost in both, different card
    b[7, 0] = 99.0        # coordinates of particles dead on either side are not compared
    s = compare_snapshots(Snapshot((1, 1, 0), a), Snapshot((1, 1, 0), b))
    assert s.lost_only_ref.tolist() == [7]
    assert s.lost_only_test.tolist() == [9]
    assert s.lost_card_differs.tolist() == [11]
    assert not s.loss_set_equal
    assert s.max_ulp == 0


def test_moments_analytic():
    # x = a cos t, x' = b sin t on a uniform grid of t: rms a/sqrt2, b/sqrt2, emittance a b / 2
    t = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    c = np.zeros((t.size, 9))
    c[:, 0], c[:, 1] = 2e-3 + 3e-3 * np.cos(t), 4e-3 * np.sin(t)
    c[:, 2], c[:, 3] = 1e-3 * np.cos(t), 1e-3 * np.cos(t)     # fully correlated: emittance 0
    c[:, 4], c[:, 5] = np.cos(t), 2e-3 * np.sin(t)
    c[-1, 6] = 7          # a dead particle is excluded
    c[-1, :6] = 1e6
    m = moments(c)
    assert m["n_alive"] == t.size - 1
    c = c[:-1]
    assert m["mean_x"] == pytest.approx(c[:, 0].mean())
    m = moments(np.vstack([c]))
    assert m["rms_x"] == pytest.approx(3e-3 / np.sqrt(2), rel=1e-3)
    assert m["emit_x"] == pytest.approx(3e-3 * 4e-3 / 2, rel=1e-3)
    assert m["emit_y"] == pytest.approx(0, abs=1e-12)
    assert m["emit_z"] == pytest.approx(2e-3 / 2, rel=1e-3)


def test_compare_runs_pairing_and_criteria(tmp_path):
    a = beam()
    ref = [Snapshot((0, 0, 0), a), Snapshot((1, 1, 0), a, {"p0": 1.0}),
           Snapshot((2, 2, 1), a), Snapshot((2, 1, 0), a)]
    b = a.copy()
    b[0, 4] = np.nextafter(b[0, 4], np.inf)
    test = [Snapshot((0, 0, 0), a.copy()), Snapshot((1, 1, 0), a.copy(), {"p0": 1.0}),
            Snapshot((2, 1, 0), b), Snapshot((3, 1, 0), a.copy())]
    cmp = compare_runs(ref, test)
    assert [s.key for s in cmp.steps] == [(0, 0, 0), (1, 1, 0), (2, 1, 0)]
    assert cmp.missing_in_test == [(2, 2, 1)] and cmp.missing_in_ref == [(3, 1, 0)]
    assert cmp.max_ulp == 1
    assert not cmp.passes(max_ulp=1)          # missing snapshots always fail
    same = compare_runs(ref[:2] + ref[3:], test[:3])
    assert same.passes(max_ulp=1) and not same.passes(max_ulp=0)
    assert same.passes(max_rel=1e-15)
    assert same.passes(max_norm=1e-15) and not same.passes(max_norm=1e-30)
    path = write_report(same, tmp_path / "rep", "test run", criterion={"max_ulp": 0})
    text = path.read_text()
    assert "**FAIL**" in text and "first difference: card 2" in text
    for f in ("steps.csv", "max_ulp_by_step.png", "max_norm_by_step.png", "excess_by_step.png",
              "moments_by_step.png", "ulp_hist_last.png"):
        assert (tmp_path / "rep" / f).stat().st_size > 0
    rows = (tmp_path / "rep" / "steps.csv").read_text().splitlines()
    assert len(rows) == 4 and rows[0].startswith("step,ncard,kind,isc")


def test_combined_tolerance_is_an_or():
    # three particles in x: small relative error on a large value, small rms-scaled error on a
    # value near zero, and one that fails both
    n = 1000
    a = beam(n)
    rms = a[:, 0].std()
    a[0, 0], a[1, 0], a[2, 0] = 10 * rms, 1e-30, 10 * rms
    b = a.copy()
    b[0, 0] *= 1 + 0.5 * RTOL                  # rel 5e-13, |d|/rms 5e-12 : within (rel)
    b[1, 0] = 0.5 * ATOL * rms                 # rel 1,     |d|/rms ~5e-12 : within (abs)
    b[2, 0] *= 1 + 3 * RTOL                    # rel 3e-12, |d|/rms 3e-11 : outside
    s = compare_snapshots(Snapshot((1, 1, 0), a), Snapshot((1, 1, 0), b))
    d = s.coords["x"]
    assert d["n_out"] == 1 and s.n_out == 1
    rms_ref = a[:, 0].std()                     # the outliers raise the rms used by compare
    rel2 = abs(b[2, 0] - a[2, 0]) / abs(b[2, 0])
    expected = min(rel2 / RTOL, abs(b[2, 0] - a[2, 0]) / rms_ref / ATOL)
    assert d["max_excess"] == pytest.approx(expected, rel=1e-9) and expected > 1
    assert d["max_rel"] > 0.9                  # the near-zero particle alone would fail on rel
    loose = compare_snapshots(Snapshot((1, 1, 0), a), Snapshot((1, 1, 0), b), rtol=1e-11)
    assert loose.n_out == 0 and loose.max_excess <= 1
    run = compare_runs([Snapshot((1, 1, 0), a)], [Snapshot((1, 1, 0), b)])
    assert not run.passes(combined=True)
    assert compare_runs([Snapshot((1, 1, 0), a)], [Snapshot((1, 1, 0), b)],
                        rtol=1e-11).passes(combined=True)


def test_nan_handling():
    nan = float("nan")
    a = np.array([nan, nan, 1.0, 1.0])
    b = np.array([-nan, 1.0, nan, 1.0])
    assert ulp_distance(a, b).tolist() == [0, 2**64 - 1, 2**64 - 1, 0]
    assert relative_difference(a, b).tolist() == [0.0, np.inf, np.inf, 0.0]
