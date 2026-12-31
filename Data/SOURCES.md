# Observation sources

## ECG

[ecg.dat](https://raw.githubusercontent.com/scipy/dataset-ecg/main/ecg.dat) is the unmodified [SciPy ECG example](https://docs.scipy.org/doc/scipy/reference/generated/scipy.datasets.electrocardiogram.html). It contains five minutes of lead MLII from record 208 of the [MIT–BIH Arrhythmia Database on PhysioNet](https://physionet.org/content/mitdb/1.0.0/), from 19:35 to 24:35, sampled at 360 Hz. Subtract 1024 and divide by 200 for millivolts. Chapters 2, 5 and 7 use the same codes. The coarser quantizer and the added disturbance in the denoising experiment are simulated.

Credit G. B. Moody and R. G. Mark, *The impact of the MIT-BIH Arrhythmia Database* (2001), [database DOI](https://doi.org/10.13026/C2F305), and Goldberger et al., [PhysioNet](https://doi.org/10.1161/01.CIR.101.23.e215) (2000). The database is distributed under the [Open Data Commons Attribution License v1.0](https://opendatacommons.org/licenses/by/1-0/).

## 51 Peg

[UID_0113357_RVC_001.tbl.txt](https://exoplanetarchive.ipac.caltech.edu/data/ExoData/0113/0113357/data/UID_0113357_RVC_001.tbl) is the original Lick Observatory radial velocity table from Butler et al. (2006), ApJ 646, 505. The NASA Exoplanet Archive is operated by the California Institute of Technology under contract with NASA. The gallery reads the Julian dates, relative velocities and uncertainties for all 256 observations.

## Chandra

The M82 example uses Chandra X-ray Observatory ACIS observation 10027 from the Chandra Data Archive, via the [Stingray test event file](https://raw.githubusercontent.com/StingraySoftware/stingray/39eb1a2079ab3b05257175e59a49d73dc36331ca/stingray/tests/data/chandra_test.fits). See [Stingray's MIT notice](stingray-license.txt). The compact file `m82_seconds.txt` retains the 4,516 event times in the first 928 seconds of the first good time interval, measured relative to its start.

## Magnetospheric Multiscale

We thank NASA's MMS mission, the search-coil and fluxgate magnetometer teams and the [MMS Science Data Center](https://lasp.colorado.edu/mms/sdc/public/about/how-to/). The file `mms1_chorus.npz` contains a four-second burst interval beginning near 02:49:54 UTC on 19 June 2018, in the [chorus interval discussed in this study](https://doi.org/10.1029/2021GL092850). Wave and background vectors are in GSE coordinates, in nT. The two instruments retain their own cadences.

- [mms1_scm_brst_l2_scb_20180619024733_v2.2.0.cdf](https://lasp.colorado.edu/mms/sdc/public/files/api/v1/download/science?file=mms1_scm_brst_l2_scb_20180619024733_v2.2.0.cdf)
- [mms1_fgm_brst_l2_20180619024733_v5.143.0.cdf](https://lasp.colorado.edu/mms/sdc/public/files/api/v1/download/science?file=mms1_fgm_brst_l2_20180619024733_v5.143.0.cdf)

## Rebuilding the compact files

Download the two CDF files and `chandra_test.fits` above into one directory. From the repository root, run the following commands with that directory's path. Only this step needs cdflib.

```sh
python -m pip install astropy cdflib
python tools/prepare_observations.py /path/to/downloads
```
