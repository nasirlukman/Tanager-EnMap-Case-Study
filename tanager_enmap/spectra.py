"""Spectral comparison metrics: sampling, roughness, continuum removal, absorption depth.

Spectra are handled as DataFrames with one row per pixel (or point) and one
column per band, the column labels being wavelengths in nm.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pyproj
import rasterio
from rasterio.mask import mask as rio_mask
from scipy.spatial import ConvexHull
import shapely

from .preprocess import band_wavelengths

__all__ = [
    "WATER_VAPOR_WINDOWS",
    "SPECTRAL_WINDOWS",
    "TARGET_FEATURES",
    "CR_REGIONS",
    "mask_water_vapor",
    "sample_points",
    "extract_polygon",
    "spectral_roughness",
    "roughness_table",
    "continuum_removal",
    "feature_depth",
    "depth_table",
]

#: Strong atmospheric water-vapour absorption, masked before plotting and analysis (nm).
WATER_VAPOR_WINDOWS = ((1350.0, 1450.0), (1780.0, 1968.0))

#: Spectral regions used for the roughness comparison (nm).
SPECTRAL_WINDOWS = {
    "VNIR (418–1327 nm)": (418.0, 1327.0),
    "SWIR1 (1460–1769 nm)": (1460.0, 1769.0),
    "SWIR2 (1977–2445 nm)": (1977.0, 2445.0),
}

#: Absorption features compared in the blog post: name -> (Tanager band, EnMAP band, region) in nm.
TARGET_FEATURES = {
    "Al-OH, kaolinite (~2205 nm)": (2206.2, 2207.9, "swir"),
    "Al-OH, kaolinite (~2165 nm)": (2166.4, 2165.5, "swir"),
    "Fe3+, goethite (~950 nm)": (956.5, 951.4, "vnir"),
    "Fe3+, goethite (~670 nm)": (665.9, 679.7, "vnir"),
    "Fe3+, goethite (~495 nm)": (495.9, 496.5, "vnir"),
}

#: Wavelength ranges used for continuum removal (nm). The VNIR range extends to
#: 1300 nm so the hull spans the whole broad Fe3+ band near 950 nm.
CR_REGIONS = {"vnir": (400.0, 1300.0), "swir": (2000.0, 2300.0)}


def _in_windows(wavelengths, windows):
    wl = np.asarray(wavelengths, dtype=float)
    out = np.zeros(wl.shape, dtype=bool)
    for lo, hi in windows:
        out |= (wl >= lo) & (wl <= hi)
    return out


def mask_water_vapor(spectra: pd.DataFrame, windows=WATER_VAPOR_WINDOWS) -> pd.DataFrame:
    """Set the bands inside the water-vapour windows to NaN."""
    out = spectra.copy()
    out.loc[:, _in_windows(out.columns, windows)] = np.nan
    return out


def _clean(values: np.ndarray) -> np.ndarray:
    values = values.astype(float)
    values[values <= -9990] = np.nan
    return values


def sample_points(tif_path, points: pd.DataFrame) -> pd.DataFrame:
    """Spectra at points given as a DataFrame with ``lat`` and ``lon`` columns (EPSG:4326)."""
    wl = band_wavelengths(tif_path)
    with rasterio.open(tif_path) as src:
        to_src = pyproj.Transformer.from_crs("EPSG:4326", src.crs, always_xy=True)
        xs, ys = to_src.transform(points["lon"].to_numpy(), points["lat"].to_numpy())
        values = np.array([_clean(v) for v in src.sample(zip(xs, ys))])
    return pd.DataFrame(values, index=points.index, columns=wl)


def extract_polygon(tif_path, polygon) -> pd.DataFrame:
    """All valid pixels whose centres fall inside a polygon (shapely, EPSG:4326)."""
    wl = band_wavelengths(tif_path)
    with rasterio.open(tif_path) as src:
        to_src = pyproj.Transformer.from_crs("EPSG:4326", src.crs, always_xy=True).transform
        cube, _ = rio_mask(src, [shapely.transform(polygon, lambda xy: np.column_stack(to_src(xy[:, 0], xy[:, 1])))],
                           crop=True, nodata=np.nan)
    pixels = _clean(cube.reshape(cube.shape[0], -1).T)
    return pd.DataFrame(pixels, columns=wl).dropna(how="all").reset_index(drop=True)


def spectral_roughness(spectra: pd.DataFrame, start_nm: float, end_nm: float) -> float:
    """Variance of the first difference of the mean spectrum in ``[start_nm, end_nm]``.

    A simple proxy for high-frequency spectral noise: lower means smoother.
    Pixels with any missing band in the window are dropped first.
    """
    wl = spectra.columns.astype(float)
    window = spectra.loc[:, (wl >= start_nm) & (wl <= end_nm)].dropna(axis=0, how="any")
    if window.empty:
        return np.nan
    return float(np.var(np.diff(window.mean().to_numpy())))


def roughness_table(spectra: dict, windows=SPECTRAL_WINDOWS, reference: str | None = None) -> pd.DataFrame:
    """Roughness for several sensors (``{"Tanager-1": df, "EnMAP": df}``) and windows."""
    table = pd.DataFrame({name: {w: spectral_roughness(df, *rng) for w, rng in windows.items()}
                          for name, df in spectra.items()})
    names = list(spectra)
    reference = reference or names[0]
    for other in names:
        if other != reference:
            table[f"ratio {other}/{reference}"] = table[other] / table[reference]
    return table


def _continuum(wl: np.ndarray, y: np.ndarray) -> np.ndarray:
    pts = np.column_stack([wl, y])
    vertices = ConvexHull(pts).vertices
    # walk the hull from the first to the last band along its upper side
    order = np.roll(vertices[::-1], -int(np.argmin(vertices[::-1])))
    upper = order[: int(np.argmax(order)) + 1]
    return np.interp(wl, wl[upper], y[upper])


def continuum_removal(spectra: pd.DataFrame, start_nm: float | None = None, end_nm: float | None = None) -> pd.DataFrame:
    """Divide every spectrum by its upper convex hull (continuum), optionally within a range.

    Missing bands are skipped when fitting the hull and stay NaN.
    """
    wl_all = spectra.columns.astype(float)
    keep = np.ones(len(wl_all), dtype=bool)
    if start_nm is not None:
        keep &= wl_all >= start_nm
    if end_nm is not None:
        keep &= wl_all <= end_nm
    sub = spectra.loc[:, keep]
    wl = sub.columns.to_numpy(dtype=float)
    out = np.full(sub.shape, np.nan)
    for i, y in enumerate(sub.to_numpy(dtype=float)):
        ok = np.isfinite(y)
        if ok.sum() >= 3:
            out[i, ok] = y[ok] / _continuum(wl[ok], y[ok])
    return pd.DataFrame(out, index=sub.index, columns=sub.columns)


def feature_depth(cr: pd.DataFrame, wavelength: float) -> tuple[pd.Series, float]:
    """Absorption depth ``1 - CR`` at the band closest to ``wavelength``; returns depths and the band used."""
    wl = cr.columns.to_numpy(dtype=float)
    band = cr.columns[int(np.argmin(np.abs(wl - wavelength)))]
    return 1.0 - cr[band], float(band)


def depth_table(cr: dict, features=TARGET_FEATURES, sensors=("Tanager-1", "EnMAP")) -> tuple[pd.DataFrame, dict]:
    """Depth statistics per feature and sensor.

    ``cr`` maps ``(sensor, region)`` to a continuum-removed DataFrame, e.g.
    ``{("Tanager-1", "swir"): df, ...}``. Returns the summary table and the
    per-pixel depths ``{feature: {sensor: Series}}``.
    """
    rows, depths = [], {}
    for feature, (*targets, region) in features.items():
        depths[feature] = {}
        for sensor, target in zip(sensors, targets):
            d, band = feature_depth(cr[(sensor, region)], target)
            d = d.dropna()
            depths[feature][sensor] = d
            rows.append({"feature": feature, "sensor": sensor, "band (nm)": round(band, 1),
                         "mean": d.mean(), "median": d.median(), "std": d.std(),
                         "min": d.min(), "max": d.max(), "n pixels": d.size})
    return pd.DataFrame(rows), depths
