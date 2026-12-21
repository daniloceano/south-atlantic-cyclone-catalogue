# Satellite imagery

Front CM-05 (values: CM-10, see "Values instead of colours"). Each catalogue cyclone gets satellite images centred on its position every
12 hours (00 and 12 UTC), in three products:

| Product | Name | 2018–2020 (GOES-16 ABI) | 1980–2017 (GridSat-B1) |
|---|---|---|---|
| `ir` | Enhanced infrared | band 13 (10.3 µm) | `irwin_cdr` (11 µm) |
| `wv` | Water vapour | band 09 (6.9 µm) | `irwvp` (6.7 µm) |
| `tc` | True colour (12 UTC only) | bands 01–03 + synthetic green | — (not in this record) |

Cyclones of 1979 get no image. Decisions of D. Couto de Souza, 2026-12-17 (see the
monitor repository, `docs/live/CM-05/TASKS.md`).

**Status (2026-12-18):** code, colour tables, legend and a measured sample of 40 cyclones
done; full run started on Swell the same day (see "Run" below). Satellite data are read
on Swell directly from the archives (decision of the front's child, 2026-12-18; Swell
reaches both archives over HTTPS).

## Images

- **Times:** every track point at **00 and 12 UTC** (the catalogue is hourly, so these
  points exist exactly). `ir` and `wv` at both, `tc` at 12 UTC only (00 UTC is night).
- **Source by cyclone:** genesis in **2018–2020 → GOES-16**, **1980–2017 → GridSat-B1**,
  1979 → none. The source follows the genesis year, so every image of a cyclone has the
  same look (a cyclone of late 2017 that lasts into 2018 keeps GridSat).
- **Crop:** plate carrée, **30° × 30° centred on the track position** at that time
  (`lon`, `lat` of `catalogue_points.parquet`), **512 × 512 px** (0.0586° per pixel),
  row 0 = north. Across ±180° the longitudes wrap; the index keeps the box unwrapped
  (`west` may be below −180, `east` above 180).
- **Sampling:** each crop is sampled at 1024 × 1024 points by nearest neighbour on the
  satellite grid (GOES-R ABI fixed grid, computed from the file's
  `goes_imager_projection` and `x`/`y` packing; GridSat regular 0.07° grid), coloured,
  drawn with coastlines and grid, and reduced 2 × 2 (box average) to 512 × 512.
- **Decoration:** Natural Earth 1:50m land outlines (`ne_50m_land.geojson`, the
  catalogue's copy, v5.1.2) in gold, a light 10° grid in semi-transparent white. No
  title, no colour bar.
- **No data → transparent:** outside the GOES disk, GOES pixels seen at a view zenith
  angle above **87°** (the full-disk image is ragged near the limb: fill values mixed
  with data from about 88°, checked on 2019-07-10 12 UTC), GridSat south of 70° S (the
  grid covers 70° S–70° N), and fill values.
- **WebP**, quality 75, method 6; RGB when every pixel has data, RGBA otherwise.
- **Paths:** `data/processed/satellite/{product}/{year}/{track_id}_{YYYYMMDDHH}.webp`
  (`year` = year of the image time).

### Products and colour tables

| Product | GOES-16 (2018–2020) | GridSat-B1 (1980–2017) | Table |
|---|---|---|---|
| `ir` enhanced infrared | ABI band 13 (10.3 µm), `CMI_C13` | `irwin_cdr` (11 µm) | greys from +40 °C (black) to −30 °C (light grey); colours below −30 °C |
| `wv` water vapour | ABI band 09 (6.9 µm), `CMI_C09` | `irwvp` (6.7 µm) | dry (warm) dark brown → moist (cold) white → blue |
| `tc` true colour | ABI bands 01, 02, 03 (`CMI_C01..03`, 2 km in `MCMIPF`) | — | red = B02, green = 0.45·B02 + 0.1·B03 + 0.45·B01, blue = B01, clipped to 0–1, gamma 2 (as `sat_goes`) |

Brightness temperatures are converted from K to °C (−273.15). Stops, warm to cold (the
order the site draws them; linear RGB interpolation between stops, end colours beyond
the range; two stops at −30 °C make a sharp step):

| `ir` °C | 40 | −30 | −30 | −40 | −50 | −60 | −70 | −80 | −90 | −100 |
|---|---|---|---|---|---|---|---|---|---|---|
| colour | `#000000` | `#dcdcdc` | `#9fe8ff` | `#2f8fff` | `#00b33c` | `#ffee00` | `#ff7f00` | `#d40000` | `#ff4dff` | `#ffffff` |

| `wv` °C | −5 | −20 | −30 | −40 | −50 | −60 | −70 | −80 |
|---|---|---|---|---|---|---|---|---|
| colour | `#2b1600` | `#6b3d14` | `#b07a40` | `#e8d5b5` | `#ffffff` | `#a6d4f2` | `#3d8fd6` | `#0b3d91` |

The tables live in `src/sacatalogue/satellite/colours.py` and are written to
`data/processed/satellite_legend.json`, which the site draws as the colour bar:

```json
{"products": {"ir": {"label": "Enhanced infrared (GOES-16 10.3 µm / GridSat 11 µm)", "units": "°C",
                     "stops": [[40.0, "#000000"], [-30.0, "#dcdcdc"], [-30.0, "#9fe8ff"], ...]},
              "wv": {"label": "Water vapour (GOES-16 6.9 µm / GridSat 6.7 µm)", "units": "°C", "stops": [...]},
              "tc": {"label": "True colour (GOES-16, 12 UTC)", "units": null}}}
```

The two eras use the same tables, but the instruments differ (channel centres 10.3 vs
11 µm and 6.9 vs 6.7 µm, 2 km vs 0.07° pixels, GridSat `irwvp` with known calibration
issues), so a 1995 and a 2019 image read alike without being strictly comparable.

### Index

`data/processed/satellite_index.parquet`, one row per expected image (made or not):

| Column | Meaning |
|---|---|
| `track_id`, `time` | Catalogue identifier and the 00/12 UTC point (unchanged). |
| `product` | `ir`, `wv` or `tc`. |
| `file` | Path relative to `data/processed` (starts with `satellite/`); null when not made. |
| `source` | `goes16` or `gridsat_b1`. |
| `source_file` | Archive file read (GOES `OR_ABI-L2-MCMIPF-…nc`, GridSat `GRIDSAT-B1.….nc`). |
| `lon_c`, `lat_c` | Crop centre = track position. |
| `west`, `east`, `south`, `north` | Crop box (degrees; west/east unwrapped). |
| `bytes` | WebP size. |
| `status` | `ok`; `outside_disk` (no GOES pixel within 87° view zenith: cyclone over the Indian or Pacific Ocean); `no_data` (every pixel missing); `not_in_file` (GridSat file without that channel, e.g. no water-vapour satellite in some early years); `missing_scan` (no GOES full-disk scan starting at the nominal hour); `missing_file` (GridSat file absent). |

### How the data are read

Nothing raw is written to disk. Both archives serve netCDF-4 (HDF5) over HTTPS with byte
ranges:

- **GOES-16:** for each time, the full-disk `ABI-L2-MCMIPF` scan whose start time is the
  nominal hour (`_sYYYYDDDHH00…`) is listed on AWS `noaa-goes16`; the chunk index
  (226 × 226 px chunks, deflate) of the bands needed is read through `h5py` on an
  `fsspec` HTTP file (64 kB blocks, ~2.5 MB per time); only the chunks that the crops
  of the cyclones present at that time touch are fetched (adjacent ranges merged) and
  decompressed. `MCMIPF` with range reads replaces the per-band `CMIPF` files planned
  in mandate 01: one listing and one index per time for all bands, and only the
  needed chunks (in the sample ~4.8 MB per time against ~46 MB for `CMIPF` 09 + 13 and
  ~355 MB for a whole `MCMIPF`).
- **GridSat-B1:** each variable is a single chunk (the whole 0.07° field, ~6 MB
  compressed); only `irwin_cdr` and `irwvp` are fetched (~12 MB per time against
  ~47–58 MB for the file). Mirror: AWS `noaa-cdr-gridsat-b1-pds`, faster from Swell
  than NCEI HTTPS (same 1995 time: 5.4 s against 19.7 s).
- **Parallelism and retries:** 6 worker processes, one connection each (at most 6
  parallel downloads); every request retries with exponential back-off (2 s doubling
  to 120 s, 6 tries); a time that still fails is listed in `failed.jsonl` and retried
  by the next run.
- **Restartable:** one index part per time in `satellite_work/parts/`; a time with a
  part is skipped and an image that exists is not made again.

Code: `src/sacatalogue/satellite/` (`colours`, `geometry`, `render`, `remote`),
`scripts/satellite/make_satellite_images.py`, tests `tests/test_satellite.py`
(synthetic arrays only; includes the GOES-R Product User Guide navigation example).
Extra dependencies: `pip install -e ".[satellite]"`.

Sample images (2 per product, from the sample below) are in `docs/figures/satellite/`.

## Sample and projection (2026-12-18)

Measured on Swell with `make_satellite_images.py sample --workers 6 --conns 1` (6
parallel downloads), then `project`. Raw numbers: `data/processed/satellite_sample_work/`
(`metrics.jsonl`, `sample_run.json`, `projection.json`) on Swell.

- **Cyclones** (seed 20261218): 20 of 2018–2020 and 20 of 1980–2017, 5 per period
  1980–89, 1990–99, 2000–09, 2010–17: 19800765, 19840585, 19850119, 19850459, 19870303,
  19900750, 19900850, 19930085, 19970326, 19970718, 20030650, 20050690, 20050703,
  20060144, 20090276, 20150748, 20160529, 20170031, 20170596, 20170815 (GridSat);
  20180256, 20180515, 20180521, 20180567, 20180584, 20180646, 20180743, 20180748,
  20180876, 20190387, 20190402, 20191110, 20200064, 20200264, 20200504, 20200580,
  20200692, 20200882, 20201096, 20201121 (GOES-16).
- **Run:** 309 times, 584 images, 11.5 MB of images; 605 s wall for the first 300 times
  plus 14 s for 9 GridSat times of 1980/1985 that failed at first (their file has an
  empty `irwvp`; fixed by the `not_in_file` status, rerun without failures). 2.5 GB read
  in 605 s: **4.1 MB/s with 6 connections** (~0.7 MB/s each; GOES reads are many small
  ranges, so latency-bound).

| Measured per time | GOES-16 | GridSat-B1 |
|---|---:|---:|
| times / crops in the sample | 165 / 170 | 144 / 144 |
| images made (`ir` / `wv` / `tc`) | 122 / 122 / 61 | 144 / 135 / — |
| not made | 48 / 48 / 23 `outside_disk` | 9 `wv` `not_in_file` |
| mean image size `ir` / `wv` / `tc` (kB) | 24.6 / 12.6 / 13.6 | 20.6 / 14.1 / — |
| read per time (MB; of which chunk index) | 4.8 (2.6) | 12.1 (0.14) |
| download time per time (s, one connection) | 13.4 | 6.4 |
| wall time per time (s) | 15.1 | 7.7 |
| CPU per time (s) | 2.4 | 1.8 |
| image drawing per crop (s, wall) | 1.6 | 1.2 |

GOES crops without an image are cyclones that had moved east of about 10° E or west of
the disk (Indian or Pacific Ocean); the GridSat ones are times without a water-vapour
channel in the file.

**Projection for the whole catalogue** (exact counts of times and crops from the plan;
GOES bytes from the chunks each time's crops need, computed from the geometry, times the
measured mean bytes per chunk; image sizes and the share of crops with an image from
the sample):

| | GOES-16 | GridSat-B1 | Total |
|---|---:|---:|---:|
| times (00/12 UTC) | 2,205 | 27,769 | 29,974 |
| crops (track × time) | 15,497 | 186,021 | 201,518 |
| images expected | 27,889 | 360,415 | **388,304** |
| images (GB) | 0.49 | 6.29 | **6.8** |
| read and discarded (GB) | 30.2 | 335.7 | **0.37 TB** |
| days with 6 parallel downloads | 0.21 | 0.79 | **≈ 1.0** |

Limits of the mandate: images ≤ 30 GB (6.8), free space in the target filesystem
(`/home` on Swell, 884.5 GB free) ≥ 3 × images plus scratch (nothing raw is written to
disk), time ≤ 7 days (≈ 1). All three hold, so the full run was started. The estimate
of 2026-12-17 (~22 GB, with ~50–60 kB per image assumed) is replaced by these measured
sizes (12–25 kB).

## Run (2026-12-18)

Started 2026-12-18 13:23 UTC on Swell, detached in `tmux` session `cm05sat`:
`python scripts/satellite/make_satellite_images.py run --workers 6 --conns 1`, log
`/home/danilocs/cm05_tmp/satellite_run.log`. GOES-16 times first (in time order), then
GridSat from 2017 backwards. Progress:
`python scripts/satellite/make_satellite_images.py progress` (in the catalogue clone,
env `sacat312`). At the end the script writes `satellite_index.parquet`; rerunning
`run` retries any failed time and skips the rest.

## Values instead of colours (CM-10, 2026-12-21)

Front CM-10 stores the **infrared and water-vapour crops as the measured brightness
temperature** instead of coloured images, so the site colours them in the browser (any
colour map), shows the value under the cursor and draws an exact legend. True colour is
an RGB composite and stays the CM-05 WebP image. The CM-05 images stay where they are
until Danilo accepts the new viewer (their removal needs his explicit authorisation).

### What is stored

Same plan, times, sources and crops as the CM-05 images (30° × 30° plate carrée centred
on the track position, 512 × 512 pixels, row 0 = north), one file per crop:

`data/processed/satellite_values/{product}/{year}/{track_id}_{YYYYMMDDHH}.u8.gz`

| Item | Value |
|---|---|
| Body | 512 × 512 unsigned bytes, row-major (row 0 north, column 0 west), no header |
| Compression | gzip (RFC 1952), level 9, `mtime` 0 (same bytes on every run) |
| No data | byte **0** (outside the GOES disk or beyond 87° view zenith, outside the GridSat grid, fill values) |
| Value of bytes 1–255 | `T (°C) = vmin + (b − 1) · (vmax − vmin) / 254`, **vmin = −110 °C, vmax = +55 °C** for both products |
| Resolution in temperature | 165 / 254 ≈ **0.65 K**: a stored value is within ±0.33 K of the source value |
| Out of range | clipped to byte 1 or 255 and counted in the index (`n_clip_lo`, `n_clip_hi`) |
| Units | °C (the site's unit; K = °C + 273.15) |

The encoding is also written to `satellite_legend.json` (key `encoding`), which the site
reads, so it can change without changing the site code. The same scheme (8-bit linear
brightness temperature, 0 = no data, −110 to +55 °C) is the one polarwx.com uses for its
storm-centred GOES boxes, decoded in the browser.

**Physical conversion.** None beyond the sources': GOES `CMI_C13` / `CMI_C09` and
GridSat `irwin_cdr` / `irwvp` are brightness temperatures in K stored as packed
integers; they are unpacked with the file's `scale_factor`, `add_offset` and
`_FillValue` (`remote.read_chunks`, unchanged from CM-05) and converted to °C (−273.15).
No calibration, limb or parallax correction is added.

**Sampling.** GOES-16: nearest ABI pixel at 1024 × 1024 points, then the 2 × 2 mean to
512 × 512 (ABI pixels are finer than the 512 grid; these are the very samples the CM-05
colours came from). GridSat-B1: nearest 0.07° point at 512 × 512 (the grid is coarser
than the 512 grid, so a mean would only mix duplicated points). GOES times use the
full-disk scan recorded in the CM-05 index, so a value crop and its CM-05 image come from
the same file.

**Index** `satellite_values_index.parquet`: the CM-05 index columns (`file` now points to
the `.u8.gz`, `bytes` its size, same `status` values) plus `n_valid`, `n_clip_lo`,
`n_clip_hi`, `vmin_obs`, `vmax_obs` (°C, before encoding).

### Choice of format (sample of 2026-12-21)

Measured in a cloud session on 26 real crops (3 GOES-16 times of 2018–2019, 3 GridSat
times of 1985, 1997, 2005; positions from the site's older track file), read from the
same AWS archives with this code. Mean size per crop:

| Crop | CM-05 WebP (coloured, lossy) | **8-bit + gzip (chosen)** | 8-bit PNG | 8-bit lossless WebP | 16-bit PNG |
|---|---:|---:|---:|---:|---:|
| GOES-16 `ir` | 24.1 kB | **123.5 kB** | 93.1 | 82.4 | 316 |
| GOES-16 `wv` | 14.1 kB | **69.5 kB** | 55.5 | 46.1 | 265 |
| GridSat `ir` | 25.6 kB | **81.0 kB** | 74.1 | 64.3 | 153 |
| GridSat `wv` | 25.3 kB | **57.7 kB** | 59.0 | 47.4 | 128 |

Largest difference from the source value: 0.325 K (= half a step); no pixel outside
−110…+55 °C (observed −87.6 to +41.3 °C).

Why plain bytes + gzip and not PNG/WebP, although those are 10–35 % smaller: reading
pixel values back from an image needs a canvas, and several browsers alter canvas
read-back on purpose (Brave, Firefox with fingerprinting resistance, Safari private
browsing add noise), which would corrupt the value under the cursor. Bytes + gzip are
inflated by the browser itself (`DecompressionStream`, or transparently when the server
sends `Content-Encoding: gzip`) and read exactly. 16 bits would be 2–4 times larger for a
precision (0.01 K) the map cannot show. 256 × 256 pixels would match the CM-05 sizes but
lose detail the current images show, so 512 is kept.

**Projection for the whole catalogue** (CM-05 counts of `ok` crops × the sample means):
GOES `ir` 10,957 × 124 kB + `wv` 10,957 × 70 kB ≈ 2.1 GB; GridSat `ir` 180,218 × 81 kB +
`wv` 164,636 × 58 kB ≈ 24.1 GB; **≈ 26 GB** in ~372,000 files (CM-05 `ir` + `wv` images:
6.8 GB). Reading is the same as CM-05 (≈ 0.34 TB read and discarded, ≈ 1 day with 6
connections); drawing coastlines and WebP encoding are gone, so CPU per crop is lower.

![The same crops coloured two ways in the browser](figures/satellite/cm10_values_two_colour_maps.webp)

*Top: GOES-16 `ir`, 2019-01-08 00 UTC; bottom: GridSat `wv`, 1997-01-12 00 UTC; left with
the CM-05 tables, right with a plain grey scale, from the same stored values.*

### Run and checks

Code: `src/sacatalogue/satellite/values.py`, `scripts/satellite/make_satellite_values.py`
(reuses the CM-05 plan, reading and restart logic), tests
`tests/test_satellite_values.py`.

```text
python scripts/satellite/make_satellite_values.py sample   # CM-05 sample cyclones; sizes vs their WebP
python scripts/satellite/make_satellite_values.py run      # all times, restartable (parts per time)
python scripts/satellite/make_satellite_values.py check    # rows = plan × 2, files on disk, sizes, clipping, status vs CM-05
python scripts/satellite/make_satellite_values.py verify   # re-read random crops from the archives: |error| ≤ half a step, same no-data mask
```

Results go to `satellite_values_checks.json`.

## Sources

Both are registered in `metadata/sources.json` (`goes16_abi`, `gridsat_b1`). Archives
checked on 2026-12-18 by listing them; data read on Swell from 2026-12-18.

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
  Whole files would be ~46 MB per time at 00 UTC (CMIPF 09 + 13) and ~355 MB at 12 UTC
  (MCMIPF). **Used:** `MCMIPF` at both times with range reads of only the needed chunks
  (sample: ~4.8 MB per time, index included; see "How the data are read").
- **Alternative looked at:** the CPTEC/INPE archive
  (`ftp.cptec.inpe.br/goes/goes16/retangular/chNN/`, 2017–2025, ~13 MB per band file)
  is lighter but covers only CPTEC's South America rectangle; cyclones beyond it would
  lack images. Not used (AWS is reachable from Swell).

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
  **Used:** the AWS mirror (faster from Swell), range reads of `irwin_cdr` and `irwvp`.
- **How far back:** folders 1980 to 2026; 1980 has 2,905 of 2,920 three-hourly files,
  1995 and 2017 are complete.
- **Quality** (NCEI known issues): `irwin_cdr` is the only CDR-quality variable; `irwvp`
  has post-calibration but gaps and calibration issues remain; early data may have
  navigation errors (images may sit slightly off the coastlines).

## Credit

The true-colour recipe (synthetic green, gamma 2) and the idea of the infrared
enhancement (greys for warm tops, colours for cold tops) are adapted from
[`Victorrani/sat_goes`](https://github.com/Victorrani/sat_goes) (`produto_plot.py`,
MIT License, Copyright (c) 2026 Victor Ranieri; read at commit `0828382`).
`src/sacatalogue/satellite/colours.py`, the adapted file, keeps that copyright and
licence notice. Images derived from GOES-16 ABI data, courtesy of NOAA; GridSat-B1:
Knapp et al. (2011), NOAA CDR Program.
