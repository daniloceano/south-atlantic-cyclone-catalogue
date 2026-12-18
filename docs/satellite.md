# Satellite imagery

Front CM-05. Each catalogue cyclone gets satellite images centred on its position every
12 hours (00 and 12 UTC), in three products:

| Product | Name | 2018–2020 (GOES-16 ABI) | 1980–2017 (GridSat-B1) |
|---|---|---|---|
| `ir` | Enhanced infrared | band 13 (10.3 µm) | `irwin_cdr` (11 µm) |
| `wv` | Water vapour | band 09 (6.9 µm) | `irwvp` (6.7 µm) |
| `tc` | True colour (12 UTC only) | bands 01–03 + synthetic green | — (not in this record) |

Cyclones of 1979 get no image. Decisions of D. Couto de Souza, 2026-12-17 (see the
monitor repository, `docs/live/CM-05/TASKS.md`).

**Status (2026-12-18): provenance only.** No image has been made yet: the download machine
on the Swell network was not reachable through an already open session, and the mandate
forbids opening a new login. Colour tables, crop code, sample measurements and the size
projection come in the next step.

## Sources

Both are registered in `metadata/sources.json` (`goes16_abi`, `gridsat_b1`; still
`pending` until images exist). Checked on 2026-12-18 by listing the archives (no data
downloaded).

### GOES-16 ABI (2018–2020)

- **Product:** ABI Level 2 Cloud and Moisture Imagery, full disk. Two forms exist:
  per-band `ABI-L2-CMIPF` and all-band `ABI-L2-MCMIPF` (16 bands at 2 km).
- **Archive:** NOAA Open Data Dissemination on AWS, bucket `noaa-goes16`
  (<https://registry.opendata.aws/noaa-goes/>), anonymous access.
- **Terms of use** (as stated by NOAA on the registry page): the data are open to the
  public and can be used as desired; NOAA requests attribution for use or dissemination
  of unaltered NOAA data; no statement or implication of endorsement by or affiliation
  with NOAA; modified data may not be presented as original, unaltered NOAA data. The
  images here are modified (cropped, re-coloured) and are labelled as derived from
  GOES-16 ABI data, courtesy of NOAA.
- **How far back:** the bucket starts on 2017-02-28 (day 059). GOES-16 was in its test
  position (89.5° W) until it became GOES-East (75.2° W) on 2017-12-18, so only
  2018 onwards is used. Scan mode 3 (15-minute full disk) until 2019-04-02, mode 6
  (10-minute) after; the scan starting at the nominal hour is used.
- **Sizes** (2018-06-15 12 UTC, full disk): CMIPF band 01 56.7 MB, 02 363.0 MB (0.5 km),
  03 67.9 MB, 09 18.4 MB, 13 27.3 MB; MCMIPF 354.6 MB.
  Lighter choice per time: **00 UTC** CMIPF bands 09 + 13 (~46 MB); **12 UTC** MCMIPF
  (~355 MB) rather than CMIPF 01+02+03+09+13 (~533 MB). To be confirmed by the sample.
- **Alternative looked at:** the CPTEC/INPE archive
  (`ftp.cptec.inpe.br/goes/goes16/retangular/chNN/`, 2017–2025, ~13 MB per band file)
  is lighter but covers only CPTEC's South America rectangle; cyclones beyond it would
  lack images. Kept as a fallback if AWS turns out slow from the download machine.

### GridSat-B1 (1980–2017)

- **Dataset:** NOAA Climate Data Record of Gridded Satellite Data from ISCCP B1
  (GridSat-B1) Infrared Channel Brightness Temperature, version 2 (v02r01), 0.07°,
  3-hourly. DOI [10.7289/V59P2ZKR](https://doi.org/10.7289/V59P2ZKR) (resolves to NCEI
  record `gov.noaa.ncdc:C00829`).
- **Citation:** Knapp, K. R., S. Ansari, C. L. Bain, M. A. Bourassa, M. J. Dickinson,
  C. Funk, C. N. Helms, C. C. Hennon, C. D. Holmes, G. J. Huffman, J. P. Kossin,
  H.-T. Lee, A. Loew, and G. Magnusdottir, 2011: Globally gridded satellite (GridSat)
  observations for climate studies. *Bull. Amer. Meteor. Soc.*, 92, 893–907,
  doi:[10.1175/2011BAMS3039.1](https://doi.org/10.1175/2011BAMS3039.1).
- **Terms of use:** NOAA CDR Use Agreement
  ([UseAgreement_01B-02.pdf](https://www.ncei.noaa.gov/pub/data/sds/cdr/CDRs/Geostationary_IR_Channel_Brightness_Temperature/UseAgreement_01B-02.pdf)).
- **Access:** NCEI HTTPS folder
  `https://www.ncei.noaa.gov/data/geostationary-ir-channel-brightness-temperature-gridsat-b1/access/YYYY/GRIDSAT-B1.YYYY.MM.DD.HH.v02r01.nc`,
  mirrored on AWS (`noaa-cdr-gridsat-b1-pds`, `data/YYYY/…`). NCEI lists a THREDDS server
  for subsetting; it timed out on 2026-12-18. One global file is ~47–58 MB.
- **How far back:** folders 1980 to 2026; 1980 has 2,905 of 2,920 three-hourly files,
  1995 and 2017 are complete.
- **Quality** (NCEI known issues): `irwin_cdr` is the only CDR-quality variable; `irwvp`
  has post-calibration but gaps and calibration issues remain; early data may have
  navigation errors (images may sit slightly off the coastlines).

## Credit

The image code will adapt [`Victorrani/sat_goes`](https://github.com/Victorrani/sat_goes)
(MIT License, Copyright (c) 2026 Victor Ranieri; read at commit `0828382`). Every adapted
file will keep that copyright and licence notice.
