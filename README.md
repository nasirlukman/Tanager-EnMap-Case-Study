# Comparing Tanager-1 and EnMAP for mineral mapping

[![tests](https://github.com/nasirlukman/Tanager-EnMap-Case-Study/actions/workflows/tests.yml/badge.svg)](https://github.com/nasirlukman/Tanager-EnMap-Case-Study/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

> **This repository is part of my submission to the
> [2026 Tanager Open Data Competition](https://learn.planet.com/2026-Tanager-Open-Data-Competition.html)**
> by Planet. The write-up of the submission is the blog post
> [Comparing Tanager-1 and EnMAP Hyperspectral Imagery for Mineral Mapping](https://nasirlukman.github.io/blog/2026/tanager-1-enmap-comparison/).

Find coincident Tanager-1 and EnMAP hyperspectral scenes, bring them to a
common footing and compare how the two sensors see the same minerals: spectral
shape, spectral roughness (noise) and absorption-feature depth.

The repository holds all the code behind that post: from finding the overlapping
scenes to the figures and tables.

<p align="center">
  <img src="figures/continuum_removed.png" width="85%" alt="Continuum-removed VNIR and SWIR spectra of the disposal area from Tanager-1 and EnMAP, every pixel plus the mean">
</p>
<p align="center"><em>Continuum-removed spectra of the study area: goethite features in the VNIR and
the kaolinite Al-OH doublet in the SWIR. EnMAP is visibly rougher around 900–1000 nm.</em></p>

## What it does

1. **Find overlaps** (`tanager_enmap.overlaps`). Queries Planet's open Tanager-1
   STAC catalogue and the DLR EnMAP (and optionally NASA EMIT) STAC APIs, and
   returns every pair of intersecting scenes with the overlap polygon and area,
   time separation, cloud cover, and the differences in sun elevation and
   off-nadir angle, so comparable pairs can be filtered.
2. **Download** (`tanager_enmap.download`). Fetches Tanager-1 assets from the
   open catalogue. EnMAP scenes are ordered from DLR's
   [EOWEB](https://eoweb.dlr.de) portal.
3. **Preprocess** (`tanager_enmap.preprocess`). Reads only the window covering
   the AOI, masks cloud, cirrus, shadow, no-data and bad bands, scales to
   reflectance and writes GeoTIFFs with wavelengths in the band descriptions.
   `to_envi` exports to ENVI format for tools such as HypPy.
4. **Compare** (`tanager_enmap.spectra`, `plotting`, `interactive`). Point and
   polygon sampling, water-vapour masking, spectral roughness, continuum
   removal, absorption depth, static figures, and a click-on-the-map spectrum
   explorer for Jupyter.

## Quick start

```bash
git clone https://github.com/nasirlukman/Tanager-EnMap-Case-Study.git
cd Tanager-EnMap-Case-Study
pip install -e ".[interactive]"     # or: conda env create -f environment.yml
pytest                              # optional
```

```python
from tanager_enmap import overlaps, download, preprocess
import tanager_enmap as te

pairs = overlaps.find_overlaps(["tanager", "enmap"], tanager_collection="energy-mining")
best = overlaps.filter_overlaps(pairs, max_cloud=30, max_delta_sun_elev=15, max_delta_off_nadir=15)

download.download_tanager_scene("20250911_191547_88_4001", "data/salt_lake/TANAGER",
                                collection="energy-mining")
tanager = preprocess.preprocess_tanager("data/salt_lake/TANAGER", "aoi/salt_lake_overlap.geojson")
enmap = preprocess.preprocess_enmap("data/salt_lake/ENMAP", "aoi/salt_lake_overlap.geojson")

import geopandas as gpd
polygon = gpd.read_file("aoi/salt_lake_disposal_area.geojson").geometry.iloc[0]
pixels = {"Tanager-1": te.extract_polygon(tanager, polygon), "EnMAP": te.extract_polygon(enmap, polygon)}
te.roughness_table(pixels)
```

## Notebooks

| Notebook | What it does | Needs |
|---|---|---|
| [01_find_and_prepare_scenes](notebooks/01_find_and_prepare_scenes.ipynb) | Overlap search and filtering, download, preprocessing, ENVI export | Internet, ~3 GB per Tanager-1 scene |
| [02_compare_spectra](notebooks/02_compare_spectra.ipynb) | Sample-point and polygon spectra, roughness, continuum removal, absorption depth (executed, with outputs) | The two preprocessed GeoTIFFs |

Imagery is not stored in the repository. Notebook 1 writes it to `data/`
(ignored by git); set `TANAGER_ENMAP_DATA` to use another folder. See
[data/README.md](data/README.md) for the expected layout.

## Results (Salt Lake City study area)

Tanager-1 `20250911_191547_88_4001` and EnMAP `DT0000148670_20250823T185008Z_006`:
19 days apart, sun elevation differing by 5.5° and off-nadir angle by 3.6°.
Statistics over 34 Tanager-1 and 36 EnMAP pixels in a disposal area north of the
Bingham Canyon mine (`aoi/salt_lake_disposal_area.geojson`).

**Spectral roughness** (variance of the first difference of the mean spectrum,
[results/spectral_roughness.csv](results/spectral_roughness.csv)):

| Window | Tanager-1 | EnMAP | EnMAP / Tanager-1 |
|---|---|---|---|
| VNIR 418–1327 nm | 8.8e-6 | 8.6e-5 | 9.8× |
| SWIR1 1460–1769 nm | 8.6e-6 | 3.8e-5 | 4.5× |
| SWIR2 1977–2445 nm | 6.4e-5 | 2.5e-4 | 3.9× |

**Absorption depth** (mean `1 − CR`,
[results/absorption_depth.csv](results/absorption_depth.csv)):

| Feature | Tanager-1 | EnMAP |
|---|---|---|
| Al-OH, kaolinite ~2205 nm | 0.249 | 0.234 |
| Al-OH, kaolinite ~2165 nm | 0.149 | 0.161 |
| Fe³⁺, goethite ~950 nm | 0.146 | 0.164 |
| Fe³⁺, goethite ~670 nm | 0.075 | 0.024 |
| Fe³⁺, goethite ~495 nm | 0.215 | 0.157 |

Both sensors capture the same mineralogy. Tanager-1 spectra are markedly
smoother, and most features are deeper in Tanager-1; the exception at 950 nm
falls where EnMAP is noisiest. The Minimum Wavelength Mapper comparison over
Cuprite, Nevada, in the blog post was run in
[HypPy](https://github.com/wimhbakker/hyppy) on files exported with
`preprocess.to_envi`.

### Notes on reproducing the blog post

- Continuum removal uses 400–1300 nm (VNIR) and 2000–2300 nm (SWIR). These
  ranges reproduce the published figures; the VNIR range must extend past
  1000 nm for the hull to span the whole broad 950 nm band.
- The depth table in the original notebook reported the median for EnMAP but
  the mean for Tanager-1. The table here reports both statistics for both
  sensors; the conclusions are unchanged.
- The preprocessing was rewritten to read only the AOI window, which makes it
  much faster; its output is identical to the original notebook's, pixel for
  pixel.

## Repository layout

```
tanager_enmap/       Python package
  overlaps.py        STAC search for coincident scenes, filtering, map
  download.py        Tanager-1 download from the open catalogue
  preprocess.py      Tanager-1 / EnMAP clipping, masking, scaling; ENVI export
  spectra.py         sampling, roughness, continuum removal, absorption depth
  plotting.py        static figures
  interactive.py     ipyleaflet + plotly spectrum explorer, polygon drawing
aoi/                 the overlap, the analysed polygon and the sample points
notebooks/           data preparation (01) and comparison (02)
results/             tables produced by notebook 02
figures/             figures produced by notebook 02
tests/               pytest suite (synthetic data, mocked STAC)
```

## Data and credits

Tanager-1 imagery: Planet Labs, from the open
[Tanager core imagery catalogue](https://www.planet.com/data/stac/tanager-core-imagery/catalog.json).
EnMAP imagery: © DLR, from [EOWEB](https://eoweb.dlr.de). Check each provider's
licence before redistributing imagery or derived products.

## License

[MIT](LICENSE)
