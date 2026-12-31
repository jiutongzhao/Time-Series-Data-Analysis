"""Run the selected, self-contained notebook cells and gallery examples offline."""
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
from unittest.mock import patch

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def run(source):
    namespace = {}
    with patch.object(plt, "show"):
        exec(source, namespace)
    plt.close("all")
    return namespace


def check_chapter(number, figure, mapping):
    name = f"chap{number}"
    entry = mapping[f"figure_{figure}.png"]
    assert entry["notebook"] == f"{name}.ipynb"
    notebook = json.loads((ROOT / entry["notebook"]).read_text(encoding="utf-8"))
    source = "".join(notebook["cells"][entry["cell"]]["source"]).rstrip()
    assert source == entry["code"] and source in (ROOT / f"{name}.qmd").read_text(encoding="utf-8")
    values = run(source)
    assert Path(f"Figure/figure_{figure}.png").stat().st_size > 0
    return values


def check_examples():
    payload = (ROOT / "js/figure_code_map.js").read_text(encoding="utf-8")
    mapping = json.loads(payload.split("window.__figureCodeMap = ")[1].rstrip(";\n"))
    ecg = check_chapter(2, "ecg_leakage", mapping)
    k = ecg["bin60"]
    assert ecg["hann"][k] > 17 and ecg["notched"][k] < 0.1
    gibbs = check_chapter(4, "gibbs", mapping)
    assert np.isclose((gibbs["peak"] - 1) / 2, 0.0895, atol=0.0001)
    climate = check_chapter(5, "mei_ar1", mapping)
    assert np.isclose(climate["acf"][12], 0.115, atol=0.001)
    adc = check_chapter(5, "adc_ecg", mapping)
    assert np.isclose(adc["rms"], 11.72, atol=0.01)
    counts = check_chapter(5, "m82_counts", mapping)
    assert len(counts["arrival"]) == 4516 and np.isclose(counts["fano"], 1.056, atol=0.001)
    matched = check_chapter(6, "matched_filter", mapping)
    assert matched["mf"].argmax() == matched["i0"] == 5400
    colored = check_chapter(6, "matched_color", mapping)
    assert colored["lags"][colored["white"].argmax()] == colored["start"] == 1450
    assert colored["lags"][colored["raw"].argmax()] == 174
    dwt = check_chapter(7, "ecg_dwt", mapping)
    assert dwt["rmse"](dwt["estimate"]) < 0.06 < dwt["rmse"](dwt["noisy"])
    wave = check_chapter(8, "mms_chorus", mapping)
    assert np.allclose(wave["S"], wave["S"].conj().T)
    assert wave["f"][wave["i"]] == 176 and wave["t"][wave["j"]] == 2.125
    assert np.isclose(wave["angle"](wave["normal"]), 11.3, atol=0.1)
    event = check_chapter(9, "gw_delay", mapping)
    assert event["k"] == 30 and event["event"].max() > 0.7 > event["control"].max()

    plane = check_chapter(10, "projection_slice", mapping)
    assert np.max(abs(plane["projection"] - plane["abel"])) < 1e-10
    assert np.max(abs(plane["slice_1d"] - plane["slice_2d"])) < 1e-10
    assert np.max(abs(plane["hankel"] - plane["exact"])[plane["k"] < 5]) < 1e-8
    views = check_chapter(10, "radon_views", mapping)
    assert np.allclose(views["errors"], [0.0821, 0.013], atol=0.001)
    sphere = check_chapter(10, "sphere_modes", mapping)
    assert np.allclose(sphere["power"][[2, 5]], [1, 0.25])
    assert np.max(abs(sphere["restored"] - sphere["sky"])) < 1e-10

    for slug in ("space_links", "windowing", "stft_cwt", "coherence", "kalman_gps_imu",
                 "gearbox", "cuckoo", "sunspot", "mains_hum", "exoplanet"):
        page = (ROOT / "gallery" / f"{slug}.qmd").read_text(encoding="utf-8")
        blocks = re.findall(r"^```python\n(.*?)^```", page, re.M | re.S)
        assert blocks, slug
        values = run("\n".join(blocks))
        if slug == "coherence":
            assert np.array_equal(values["years"], np.arange(1851, 1998))
            assert np.argmax(values["Cxy"][1:]) + 1 == 13
        if slug == "mains_hum":
            residual = values["clean"] - values["reference"]
            assert np.linalg.norm(residual) < np.linalg.norm(values["noisy"] - values["reference"])
        if slug == "exoplanet":
            assert len(values["rv"]) == 256 and abs(values["period"] - 4.2306) < 0.0001
        if slug == "space_links":
            for _, fs, start, shift in values["links"]:
                lag, freq, power, threshold = values["search"](fs, start, shift)
                assert (lag, freq) == (start, shift) and power.max() > threshold
                _, _, zero, cut = values["search"](fs, start, shift, compensate=False)
                assert zero.max() < cut
        print(f"Passed {slug}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as workspace:
        os.chdir(workspace)
        Path("Figure").mkdir()
        Path("Data").mkdir()
        for name in ("GW150914_H1_4096_32s.txt.gz", "GW150914_L1_4096_32s.txt.gz",
                     "ecg.dat", "m82_seconds.txt", "mms1_chorus.npz", "UID_0113357_RVC_001.tbl.txt",
                     "mei.csv", "jao.txt", "jbaltic.txt", "kalman_gps_imu.npz",
                     "gearbox_spectraquest.npz", "indian_cuckoo_short.wav", "SN_d_tot_V2.0.txt"):
            shutil.copyfile(ROOT / "Data" / name, Path("Data") / name)
        check_examples()
