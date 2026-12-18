import numpy as np
import pandas as pd
import pytest

pytest.importorskip("cyclophaser")

from sacatalogue.phases import load_params, phases_for_points, track_phases  # noqa: E402

# Package defaults are params-track except boundary_padding (see the module docstring).
PARAMS = {"boundary_padding": "edge"}


def synthetic(n=120, tid=20010001):
    t = pd.date_range("2001-01-01", periods=n, freq="h")
    x = np.linspace(0, 1, n)
    mag = 2 + 4 * np.exp(-((x - 0.45) / 0.2) ** 2) + 0.05 * np.sin(x * 40)
    return pd.DataFrame({"track_id": tid, "time": t, "vor42": mag})


def test_positive_magnitude_gives_intensification_before_decay():
    df = synthetic()
    p = track_phases(pd.DatetimeIndex(df["time"]), df["vor42"].to_numpy(), PARAMS)
    order = list(pd.unique(p.dropna()))
    assert "intensification" in order and "decay" in order
    assert order.index("intensification") < order.index("decay")
    assert p.iloc[-1] == "decay"


def test_table_one_row_per_point_and_failures_recorded():
    pts = pd.concat([synthetic(tid=1), synthetic(n=2, tid=2)], ignore_index=True)
    table, failures = phases_for_points(pts, PARAMS)
    assert len(table) == len(pts)
    assert list(table.columns) == ["track_id", "time", "phase"]
    assert table[table.track_id == 1]["phase"].notna().all()
    # a 2-point track either fails (recorded) or is labelled; never silently dropped
    assert len(table[table.track_id == 2]) == 2
    assert all(set(f) == {"track_id", "error"} for f in failures)


def test_load_params_rejects_unknown_and_controlled(tmp_path):
    ok = tmp_path / "ok.yaml"
    ok.write_text("boundary_padding: edge\nuse_filter: auto\n")
    assert load_params(ok) == {"boundary_padding": "edge", "use_filter": "auto"}
    nested = tmp_path / "nested.yaml"
    nested.write_text("determine_periods:\n  boundary_padding: edge\n")
    assert load_params(nested) == {"boundary_padding": "edge"}
    for bad in ("boundary_paddin: edge\n", "plot: true\n", "hemisphere: northern\n"):
        f = tmp_path / "bad.yaml"
        f.write_text(bad)
        with pytest.raises(ValueError):
            load_params(f)


def test_load_params_preset_sections(tmp_path):
    f = tmp_path / "preset.yaml"
    f.write_text("metadata:\n  cyclophaser_version: 2.0.0\n  cyclones_used: ['1']\n"
                 "filter_params:\n  use_filter: true\n  boundary_padding: edge\n"
                 "phase_params:\n  threshold_mature_distance: 0.18\n")
    assert load_params(f) == {"use_filter": True, "boundary_padding": "edge",
                              "threshold_mature_distance": 0.18}
    f.write_text("filter_params:\n  cutoff_high: 18\nphase_params:\n  cutoff_high: 18\n")
    with pytest.raises(ValueError):
        load_params(f)
    f.write_text("filter_params:\n  cutoff_high: 18\nother: 1\n")
    with pytest.raises(ValueError):
        load_params(f)


def test_real_params_track_preset_runs():
    from pathlib import Path
    preset = Path(__file__).resolve().parents[1] / "config" / "cyclophaser_params-track.yaml"
    if not preset.exists():
        pytest.skip("preset not in this checkout")
    params = load_params(preset)
    assert params["boundary_padding"] == "edge"
    df = synthetic()
    p = track_phases(pd.DatetimeIndex(df["time"]), df["vor42"].to_numpy(), params)
    order = list(pd.unique(p.dropna()))
    assert order.index("intensification") < order.index("decay")
