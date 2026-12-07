"""Tests for the gauge utilities in clawpack.pyclaw.gauges"""

import os
import warnings

import numpy as np
import pytest

from clawpack.pyclaw import gauges


def _write_gauge(path, gauge_id, num_eqn=2, t=None):
    if t is None:
        t = np.linspace(0.0, 1.0, 3)
    gauge = gauges.GaugeSolution()
    gauge.id = gauge_id
    gauge.location = (0.0, 0.0)
    gauge.level = np.ones(len(t), dtype=int)
    gauge.t = np.asarray(t, dtype=float)
    gauge.q = np.arange(num_eqn * len(t), dtype=float).reshape((num_eqn, len(t)))
    gauge.write(str(path))


def _two_paths(tmp_path):
    paths = [tmp_path / "a", tmp_path / "b"]
    for path in paths:
        path.mkdir()
    return paths


@pytest.fixture
def plt():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    yield plt
    plt.close("all")


def test_find_gauge_ids(tmp_path):
    # 5-digit padded ids, an id longer than 5 digits, and non-gauge files
    for gauge_id in (12, 1, 1234567):
        _write_gauge(tmp_path, gauge_id)
    (tmp_path / "gauge_notes.txt").write_text("not a gauge\n")
    (tmp_path / "gauges.data").write_text("not a gauge\n")

    assert gauges.find_gauge_ids(tmp_path) == [1, 12, 1234567]

    # Long ids must round trip through the reader with the found id
    gauge = gauges.GaugeSolution(gauge_id=1234567, path=str(tmp_path))
    assert gauge.id == 1234567


# --- GaugeSolution.read error messages -----------------------------------

def test_read_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError, match="gauge00003.txt"):
        gauges.GaugeSolution(gauge_id=3, path=str(tmp_path))


def test_read_id_mismatch_message(tmp_path):
    _write_gauge(tmp_path, 2)
    os.rename(tmp_path / "gauge00002.txt", tmp_path / "gauge00009.txt")
    with pytest.raises(ValueError) as excinfo:
        gauges.GaugeSolution(gauge_id=9, path=str(tmp_path))
    assert str(excinfo.value).startswith("Gauge id 9 requested")
    assert "contains gauge id 2" in str(excinfo.value)


# --- compare_gauges -------------------------------------------------------

def test_compare_gauges_bad_fields(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    _write_gauge(a, 1, num_eqn=2)
    _write_gauge(b, 1, num_eqn=3)

    # Field 2 exists only in the second path
    with pytest.raises(ValueError, match="out of range"):
        gauges.compare_gauges([str(a), str(b)], 1, fields=[0, 2])


def test_compare_gauges_fields_int(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    for path in (a, b):
        _write_gauge(path, 1)
    fig = gauges.compare_gauges([a, b], 1, fields=1)
    # One field: values and difference
    assert len(fig.axes) == 2
    assert fig.axes[0].get_ylabel() == "q[1, :]"


def test_compare_gauges_fields_bad_string(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    for path in (a, b):
        _write_gauge(path, 1)
    with pytest.raises(ValueError, match="'all'"):
        gauges.compare_gauges([a, b], 1, fields="h")


def test_compare_gauges_all_uses_common_fields(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    _write_gauge(a, 1, num_eqn=3)
    _write_gauge(b, 1, num_eqn=2)
    with pytest.warns(UserWarning, match="only the first 2 are plotted"):
        fig = gauges.compare_gauges([a, b], 1)
    assert len(fig.axes) == 2 * 2


def test_compare_gauges_same_times_plots_difference(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    for path in (a, b):
        _write_gauge(path, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fig = gauges.compare_gauges([a, b], 1)
    assert len(fig.axes) == 2 * 2
    # Identical data, so the plotted difference is exactly zero
    np.testing.assert_array_equal(fig.axes[1].lines[0].get_ydata(), 0.0)


@pytest.mark.parametrize("t_b", [
    [0.0, 5.0, 10.0],         # same length, different times
    [0.0, 0.25, 0.5, 1.0],    # different length
    [0.0, 0.5, 1.0 + 1e-15],  # differ in the last bits only
])
def test_compare_gauges_different_times(tmp_path, plt, t_b):
    a, b = _two_paths(tmp_path)
    _write_gauge(a, 1, t=[0.0, 0.5, 1.0])
    _write_gauge(b, 1, t=t_b)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fig = gauges.compare_gauges([a, b], 1)
    # One warning per gauge, not per field, and no difference panels
    assert [str(w.message) for w in caught] == [
        "Gauge 1 output times differ between %s and %s; the difference is "
        "not plotted." % (a, b)]
    assert len(fig.axes) == 2


def test_compare_gauges_no_data(tmp_path, plt):
    # A header-only .txt file without its .bin file has no data
    a, b = _two_paths(tmp_path)
    _write_gauge(a, 1)
    (b / "gauge00001.txt").write_text(
        "# gauge_id= 1 location=( 0.0 0.0 ) num_eqn= 2\n"
        "# Columns: level time q(1 ... num_eqn)\n")
    with pytest.warns(UserWarning, match="did not find"):
        with pytest.raises(ValueError, match="has no data"):
            gauges.compare_gauges([a, b], 1)


# --- command line interface -----------------------------------------------

def test_main_saves_plots(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    for path in (a, b):
        for gauge_id in (1, 12):
            _write_gauge(path, gauge_id)
    out = tmp_path / "plots"
    assert gauges.main([str(a), str(b), "-o", str(out)]) == 0
    assert sorted(os.listdir(out)) == ["gauge00001.png", "gauge00012.png"]


def test_main_skips_missing_gauges(tmp_path, plt):
    a, b = _two_paths(tmp_path)
    for gauge_id in (1, 2):
        _write_gauge(a, gauge_id)
    _write_gauge(b, 1)
    out = tmp_path / "plots"
    with pytest.warns(UserWarning, match="Skipping gauge 2"):
        status = gauges.main([str(a), str(b), "-o", str(out)])
    assert status == 0
    assert os.listdir(out) == ["gauge00001.png"]

    # Gauges named with --id are skipped in the same way
    with pytest.warns(UserWarning, match="Skipping gauge 2"):
        status = gauges.main([str(a), str(b), "-n", "1", "2", "-o", str(out)])
    assert status == 0


def test_main_nothing_compared(tmp_path, plt, capsys):
    a, b = _two_paths(tmp_path)
    _write_gauge(a, 1)
    with pytest.warns(UserWarning, match="Skipping gauge 1"):
        status = gauges.main([str(a), str(b), "-o", str(tmp_path / "plots")])
    assert status == 1
    assert "No gauges were compared" in capsys.readouterr().err


def test_main_no_gauge_files(tmp_path, plt, capsys):
    a, b = _two_paths(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        gauges.main([str(a), str(b)])
    assert excinfo.value.code == 2
    assert "no gauge files" in capsys.readouterr().err


# --- conversion from the old fort.gauge format ----------------------------

def _write_old_gauge_file(path, num_eqn=4):
    # Columns: gauge id, level, t, q(1:num_eqn)
    rows = []
    for gauge_id in (1, 2):
        for t in (0.0, 0.5, 1.0):
            q = [gauge_id + t + k for k in range(num_eqn)]
            rows.append([gauge_id, 1, t] + q)
    np.savetxt(path, np.array(rows))


def test_convert_gauges(tmp_path, capsys):
    old = tmp_path / "fort.gauge"
    _write_old_gauge_file(old)
    out = tmp_path / "new"
    out.mkdir()
    gauges.convert_gauges(str(old), str(out))
    assert "WARNING" not in capsys.readouterr().out
    assert gauges.find_gauge_ids(out) == [1, 2]
    for gauge_id in (1, 2):
        assert gauges.compare_old_gauges(str(old), str(out), gauge_id)


def test_compare_old_gauges_plot_many_fields(tmp_path, plt):
    old = tmp_path / "fort.gauge"
    _write_old_gauge_file(old, num_eqn=4)
    out = tmp_path / "new"
    out.mkdir()
    gauges.convert_gauges(str(old), str(out))
    assert gauges.compare_old_gauges(str(old), str(out), 1, plot=True)
