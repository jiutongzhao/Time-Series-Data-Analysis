"""Rebuild the two compact observation files from downloaded satellite data.

See Data/SOURCES.md for the original filenames. Only this preparation step
requires cdflib. Run from the repository root with the download directory.
"""
import sys
from pathlib import Path

import cdflib
import numpy as np
from astropy.io import fits


def prepare(directory):
    with fits.open(directory / "chandra_test.fits") as hdus:
        assert hdus[1].header["OBS_ID"] == "10027"
        start, stop = hdus["GTI"].data[0]
        times = hdus["EVENTS"].data["time"] - start
        assert stop - start > 928
        keep = (times >= 0) & (times < 928)
        np.savetxt("Data/m82_seconds.txt", times[keep], fmt="%.8f",
                   header="Chandra 10027, seconds from GTI start, [0,928)")

    scm = cdflib.CDF(directory / "mms1_scm_brst_l2_scb_20180619024733_v2.2.0.cdf")
    fgm = cdflib.CDF(directory / "mms1_fgm_brst_l2_20180619024733_v5.143.0.cdf")
    samples = slice(141 * 8192, 145 * 8192)
    epoch = scm.varget("Epoch")[samples]
    assert np.all(np.isin(np.diff(epoch), [122071, 122072]))
    assert np.all(scm.varget("mms1_scm_qf_scm123_scb_brst_l2")[samples] == "GGG")
    wave = scm.varget("mms1_scm_acb_gse_scb_brst_l2")[samples]
    fg_time = fgm.varget("Epoch")
    within = (fg_time >= epoch[0]) & (fg_time <= epoch[-1])
    assert np.all(fgm.varget("mms1_fgm_flag_brst_l2")[within] == 0)
    field = fgm.varget("mms1_fgm_b_gse_brst_l2")[within, :3]
    np.savez_compressed("Data/mms1_chorus.npz", wave=wave, field=field, fs=8192,
                        utc=cdflib.cdfepoch.to_datetime(epoch[:1])[0],
                        field_time=(fg_time[within] - epoch[0]) * 1e-9)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
