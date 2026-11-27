import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely.geometry import box

import tanager_enmap as te
from tanager_enmap import spectra


@pytest.fixture
def wavelengths():
    return np.arange(400.0, 2500.0, 10.0)


def gaussian_absorption(wl, centre, width, depth, base=0.5, slope=0.0):
    continuum = base + slope * (wl - wl[0])
    return continuum * (1 - depth * np.exp(-0.5 * ((wl - centre) / width) ** 2))


def test_continuum_removal_recovers_depth(wavelengths):
    y = gaussian_absorption(wavelengths, 2200.0, 15.0, 0.3, slope=1e-4)
    df = pd.DataFrame([y], columns=wavelengths)
    cr = te.continuum_removal(df, 2000, 2400)
    depth, band = spectra.feature_depth(cr, 2200.0)
    assert band == 2200.0
    assert depth.iloc[0] == pytest.approx(0.3, abs=0.01)
    assert cr.max().max() <= 1 + 1e-12


def test_continuum_removal_skips_missing_bands(wavelengths):
    y = gaussian_absorption(wavelengths, 900.0, 60.0, 0.2)
    y[5] = np.nan
    cr = te.continuum_removal(pd.DataFrame([y], columns=wavelengths), 400, 1300)
    assert np.isnan(cr.iloc[0, 5])
    assert np.isfinite(cr.iloc[0].drop(cr.columns[5])).all()


def test_roughness_scales_with_noise(wavelengths):
    rng = np.random.default_rng(0)
    smooth = 0.3 + 1e-4 * (wavelengths - wavelengths[0])
    a = pd.DataFrame(smooth + rng.normal(0, 0.001, (20, wavelengths.size)), columns=wavelengths)
    b = pd.DataFrame(smooth + rng.normal(0, 0.01, (20, wavelengths.size)), columns=wavelengths)
    table = te.roughness_table({"A": a, "B": b})
    assert (table["ratio B/A"] > 10).all()


def test_mask_water_vapor(wavelengths):
    df = pd.DataFrame([np.ones(wavelengths.size)], columns=wavelengths)
    out = te.mask_water_vapor(df)
    assert out[1400.0].isna().all() and out[1900.0].isna().all()
    assert out[1500.0].notna().all()


def test_raster_sampling_round_trip(tmp_path, wavelengths):
    # small synthetic GeoTIFF in UTM with wavelength band descriptions
    nb, h, w = 5, 6, 8
    wl = wavelengths[:nb]
    data = np.arange(nb * h * w, dtype="float32").reshape(nb, h, w) / 1000
    transform = from_origin(400000, 4500000, 30, 30)
    path = tmp_path / "cube.tif"
    with rasterio.open(path, "w", driver="GTiff", height=h, width=w, count=nb, dtype="float32",
                       crs="EPSG:32612", transform=transform, nodata=np.nan) as dst:
        dst.write(data)
        for i, x in enumerate(wl, start=1):
            dst.set_band_description(i, f"{x:.2f} nm")
    assert np.allclose(te.band_wavelengths(path), wl)

    import pyproj
    to_wgs = pyproj.Transformer.from_crs("EPSG:32612", "EPSG:4326", always_xy=True)
    lon, lat = to_wgs.transform(400000 + 30 * 2.5, 4500000 - 30 * 1.5)   # centre of row 1, col 2
    pts = pd.DataFrame({"lat": [lat], "lon": [lon]})
    assert np.allclose(te.sample_points(path, pts).iloc[0].to_numpy(), data[:, 1, 2])

    # polygon covering the centres of rows 1-2 and cols 2-3 -> 4 pixels
    x0, y0 = to_wgs.transform(400000 + 30 * 2.1, 4500000 - 30 * 2.9)
    x1, y1 = to_wgs.transform(400000 + 30 * 3.9, 4500000 - 30 * 1.1)
    px = te.extract_polygon(path, box(x0, y0, x1, y1))
    assert len(px) == 4
