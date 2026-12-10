"""Tests of the parameter loader (clicktrain-annotation/scripts/params.py): checking, presets, derived values.

Run (from the improvements folder):  python3 -I -B -m pytest -q -p no:cacheprovider regression/tests/test_params.py
"""
import json, os, sys, textwrap
import numpy as np
import pytest

sys.dont_write_bytecode = True
SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "clicktrain-annotation", "scripts")
sys.path.insert(0, SCRIPTS)
import params as prm  # noqa: E402

D3_SENSORS = """
[[array.sensors]]
channel = 3
position_m = [0.0900, -0.0519615, 0.0]
[[array.sensors]]
channel = 4
position_m = [0.0, 0.1039230, 0.0]
[[array.sensors]]
channel = 5
position_m = [-0.0900, -0.0519615, 0.0]
"""


def write(tmp_path, body, name="params.toml"):
    p = tmp_path / name
    p.write_text(textwrap.dedent(body))
    return str(p)


def generic(tmp_path, array_extra="", sensors=D3_SENSORS, more=""):
    return write(tmp_path, f"""
preset = "generic"
[inputs]
features_csv = "f.csv"
labels_txt = "l.txt"
[array]
sample_rate_hz = 192000.0
sound_speed_m_s = 1540.0
ref_channel = 5
{array_extra}
{sensors}
{more}
""")


def sensors_toml(chans, pos):
    return "\n".join(f"[[array.sensors]]\nchannel = {c}\nposition_m = {list(map(float, p))}" for c, p in zip(chans, pos))


def test_d3_preset_literal_values(tmp_path):
    P = prm.load_params(write(tmp_path, """
preset = "d3_dolphin_pool"
[inputs]
features_csv = "f.csv"
labels_txt = "l.txt"
"""))
    d = P["_d"]
    assert d["tdoa_channels"] == [3, 4] and d["ref"] == 5 and d["K"] == 2
    assert d["max_tdoa"] == [22.4, 22.4] and d["edge"] == 28.9 and d["triangle_maxt"] == 22.4
    assert d["direction_weight"] == 1.0 and d["baseline_rank"] == 2
    assert list(d["ch_tol0"]) == [0.6, 0.6] and list(d["ch_grow"]) == [0.015, 0.015]
    assert list(d["ch_cap"]) == [2.5, 2.5] and list(d["ch_crate"]) == [0.04, 0.04]
    assert list(d["sig_steps"]) == [0.04, 0.04]          # decimal differences: the literals light used
    assert d["dmin_s"] == 1.0e-3 and d["dmax_s"] == 0.25 and d["echo_dmin_s"] == 0.0003 and d["echo_dmax_s"] == 0.030
    assert d["echo_step_s"] == 0.00025 and d["echo_drift"] == 0.006 and d["rate_half_s"] == 0.05
    assert P["acceptance"]["timing_threshold"] == 3.0 and P["cues"]["mode"] == "preset"
    assert os.path.isfile(os.path.join(P["work_dir"], "params_resolved.json"))
    json.load(open(os.path.join(P["work_dir"], "params_resolved.json")))


def test_exact_unit_conversions():
    assert prm.ms(0.3) == 0.0003 and prm.ms(1.0) == 0.001 and prm.ms(0.25) == 0.00025 and prm.ms(30.0) == 0.03
    assert prm.dec_diff(0.08, 0.12) == 0.04 and (0.12 - 0.08) != 0.04


def test_generic_minimal_and_paths(tmp_path):
    P = prm.load_params(generic(tmp_path))
    assert P["inputs"]["features_csv"] == str(tmp_path / "f.csv")      # relative to the parameter file
    assert P["cues"]["mode"] == "auto" and P["_d"]["cues_source"].startswith("fallback")
    assert P["_d"]["timing_threshold_source"].startswith("fallback") and P["acceptance"]["timing_threshold"] == 3.0
    M = P["_d"]["max_tdoa"]
    assert np.allclose(M, 0.18 / 1540.0 * 192000.0, atol=1e-3)


@pytest.mark.parametrize("body,msg", [
    ("[species]\nfoo = 1\n", "unknown key species.foo"),
    ("[arrays]\nsample_rate_hz = 1\n", "unknown section [arrays]"),
    ("[species]\nmin_train_clicks = 5.5\n", "species.min_train_clicks"),
    ("[species]\nclick_interval_ms = \"1-250\"\n", "species.click_interval_ms"),
    ("[cues]\nmode = \"magic\"\n", "cues.mode"),
    ("[decisions]\nbursts_are_trains = \"yes\"\n", "decisions.bursts_are_trains"),
])
def test_rejects_unknown_keys_and_wrong_types(tmp_path, body, msg):
    with pytest.raises(SystemExit) as e:
        prm.load_params(generic(tmp_path, more=body))
    assert msg in str(e.value)


def test_rejects_unknown_array_key(tmp_path):
    with pytest.raises(SystemExit) as e:
        prm.load_params(generic(tmp_path, array_extra="foo = 1"))
    assert "unknown key array.foo" in str(e.value)


def test_missing_required(tmp_path):
    p = write(tmp_path, """
preset = "generic"
[inputs]
features_csv = "f.csv"
labels_txt = "l.txt"
""")
    with pytest.raises(SystemExit) as e:
        prm.load_params(p)
    for k in ("array.sample_rate_hz", "array.sound_speed_m_s", "array.ref_channel", "array.sensors"):
        assert k in str(e.value)


def test_bad_preset_and_geometry(tmp_path):
    with pytest.raises(SystemExit) as e:
        prm.load_params(write(tmp_path, 'preset = "nope"\n'))
    assert "does not exist" in str(e.value)
    with pytest.raises(SystemExit) as e:          # reference not among the sensors
        prm.load_params(generic(tmp_path, sensors=sensors_toml([1, 2], [[0, 0, 0], [0.2, 0, 0]])))
    assert "ref_channel 5 is not one of the sensors" in str(e.value)
    with pytest.raises(SystemExit) as e:          # triangle rule needs 3 sensors
        prm.load_params(generic(tmp_path, array_extra='check = "triangle"',
                                sensors=sensors_toml([1, 2, 3, 5], [[0, 0, 0], [0.2, 0, 0], [0, 0.2, 0], [0, 0, 0.2]])))
    assert "triangle" in str(e.value)
    with pytest.raises(SystemExit) as e:
        prm.load_params(generic(tmp_path, array_extra="max_tdoa_samples = [20.0]"))
    assert "max_tdoa_samples has 1 values for 2 TDOA channels" in str(e.value)


def test_direction_weight_by_rank(tmp_path):
    # 2 sensors: K = 1, rank 1 -> 1
    P = prm.load_params(generic(tmp_path, sensors=sensors_toml([1, 5], [[0.3, 0, 0], [0, 0, 0]])))
    assert P["_d"]["K"] == 1 and P["_d"]["direction_weight"] == 1.0
    # planar ring of 8: K = 7, rank 2 -> 2/7
    ang = np.arange(8) * 2 * np.pi / 8
    pos = [[0.25 * np.cos(a), 0.25 * np.sin(a), 0.0] for a in ang]
    P = prm.load_params(generic(tmp_path, sensors=sensors_toml([1, 2, 3, 4, 6, 7, 8, 5], pos)))
    assert P["_d"]["K"] == 7 and P["_d"]["baseline_rank"] == 2 and abs(P["_d"]["direction_weight"] - 2 / 7) < 1e-12
    # tetrahedron: K = 3, rank 3 -> 1
    P = prm.load_params(generic(tmp_path, sensors=sensors_toml([1, 2, 3, 5], [[0, 0, 0], [0.25, 0, 0], [0, 0.25, 0], [0, 0, 0.25]])))
    assert P["_d"]["baseline_rank"] == 3 and P["_d"]["direction_weight"] == 1.0


def test_baseline_scaling(tmp_path):
    # a 4x larger array: growth and cap 4x, chance rate / 4, noise base unchanged
    big = sensors_toml([3, 4, 5], [[0.36, -0.207846, 0], [0, 0.415692, 0], [-0.36, -0.207846, 0]])
    P = prm.load_params(generic(tmp_path, sensors=big))
    d = P["_d"]; f = np.asarray(d["max_tdoa"]) / prm.REF_M
    assert np.allclose(f, 4 * 0.18 / 1540 * 192000 / 22.4, rtol=1e-4)
    assert np.allclose(d["ch_tol0"], 0.6) and np.allclose(d["ch_grow"], 0.015 * f) and np.allclose(d["ch_cap"], 2.5 * f)
    assert np.allclose(d["ch_crate"], 0.04 / f)


def test_template_lists_every_key():
    txt = prm.template()
    for sec, keys in prm.SCHEMA.items():
        assert f"[{sec}]" in txt
        for k in keys:
            assert k in txt


def test_calibration_file_applied_with_dependents(tmp_path):
    p = generic(tmp_path)
    P0 = prm.load_params(p)
    d0 = P0["_d"]
    os.makedirs(P0["work_dir"], exist_ok=True)
    cal = dict(tdoa_channels=d0["tdoa_channels"], per_channel=dict(tol0=[1.5, 0.3], crate=[0.02, 0.05]),
               cues=dict(level_scale_db=0.6, xcorr_match_prob=[0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99]))
    with open(os.path.join(P0["work_dir"], "calibration.json"), "w") as f:
        json.dump(cal, f)
    P = prm.load_params(p)
    d = P["_d"]
    assert d["cues_source"].startswith("calibrated")
    assert np.allclose(d["ch_tol0"], [1.5, 0.3]) and np.allclose(d["ch_crate"], [0.02, 0.05])
    f = np.asarray(d["max_tdoa"]) / prm.REF_M
    assert np.allclose(d["ch_cap"], np.maximum([1.5, 0.3], P["cues"]["tdoa_tol_cap"] * f))   # follows the new base
    assert np.allclose(d["ch_jump"], np.maximum(P["cleanup"]["split_jump"] * f, 2.5 * np.array([1.5, 0.3])))
    assert P["cues"]["level_scale_db"] == 0.6 and P["cues"]["xcorr_match_prob"][0] == 0.2
    # calibrate.py reads the fallback values, not the calibrated ones
    Pf = prm.load_params(p, write_resolved=False, use_calibration=False)
    assert np.allclose(Pf["_d"]["ch_tol0"], d0["ch_tol0"]) and Pf["cues"]["level_scale_db"] == P0["cues"]["level_scale_db"]
    # a calibration made for other channels stops the job
    cal["tdoa_channels"] = [9, 8]
    with open(os.path.join(P0["work_dir"], "calibration.json"), "w") as f:
        json.dump(cal, f)
    with pytest.raises(SystemExit):
        prm.load_params(p)
