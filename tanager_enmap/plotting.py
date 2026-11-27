"""Static (matplotlib) figures for the sensor comparison."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import rasterio

from .preprocess import band_wavelengths

__all__ = ["rgb_composite", "plot_rgb_pair", "plot_point_spectra", "plot_pixel_spectra",
           "plot_continuum_removed", "plot_depth_histograms"]

COLORS = {"Tanager-1": "tab:blue", "EnMAP": "tab:red"}


def rgb_composite(tif_path, rgb_nm=(640.0, 550.0, 460.0), percentiles=(2, 98)) -> np.ndarray:
    """True-colour composite from the bands nearest to ``rgb_nm``, contrast-stretched."""
    wl = band_wavelengths(tif_path)
    bands = [int(np.nanargmin(np.abs(wl - t))) + 1 for t in rgb_nm]
    with rasterio.open(tif_path) as src:
        rgb = np.moveaxis(src.read(bands).astype("float32"), 0, -1)
    valid = np.isfinite(rgb).all(axis=-1)
    lo, hi = np.nanpercentile(rgb[valid], percentiles)
    out = np.clip((rgb - lo) / (hi - lo), 0, 1)
    out[~valid] = 1.0
    return out


def plot_rgb_pair(paths: dict, axes=None, **kwargs):
    if axes is None:
        _, axes = plt.subplots(1, len(paths), figsize=(6 * len(paths), 5))
    for ax, (name, path) in zip(np.atleast_1d(axes), paths.items()):
        with rasterio.open(path) as src:
            b = src.bounds
        ax.imshow(rgb_composite(path, **kwargs), extent=(b.left, b.right, b.bottom, b.top))
        ax.set_title(name)
        ax.set_axis_off()
    return axes


def plot_point_spectra(spectra: dict, ncols: int = 5, ylim=(0, 0.8)):
    """One panel per sample point; ``spectra`` maps sensor name -> DataFrame (rows = points)."""
    first = next(iter(spectra.values()))
    n = len(first)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.4 * ncols, 2.8 * nrows), sharex=True, sharey=True)
    for ax, point in zip(axes.flat, first.index):
        for name, df in spectra.items():
            ax.plot(df.columns, df.loc[point], lw=1.1, color=COLORS.get(name), label=name)
        ax.set_title(f"Point {point}", fontsize=10)
        ax.set_ylim(*ylim)
        ax.grid(alpha=0.3)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("Wavelength (nm)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Reflectance")
    axes.flat[0].legend(fontsize=8)
    fig.tight_layout()
    return fig


def plot_pixel_spectra(spectra: dict, ylim=(0, 0.8)):
    """Every pixel (thin grey) and the mean spectrum, one panel per sensor."""
    fig, axes = plt.subplots(1, len(spectra), figsize=(6.5 * len(spectra), 4), sharey=True)
    for ax, (name, df) in zip(np.atleast_1d(axes), spectra.items()):
        ax.plot(df.columns, df.T.to_numpy(), color="k", lw=0.5, alpha=0.25)
        ax.plot(df.columns, df.mean(), color=COLORS.get(name), lw=2, label=f"Mean ({len(df)} pixels)")
        ax.set(title=name, xlabel="Wavelength (nm)", ylim=ylim)
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right")
    np.atleast_1d(axes)[0].set_ylabel("Reflectance")
    fig.tight_layout()
    return fig


def plot_continuum_removed(cr: dict, regions=("vnir", "swir"), sensors=("Tanager-1", "EnMAP"), ylim=(0.4, 1.05)):
    """Grid of continuum-removed spectra: rows = regions, columns = sensors."""
    fig, axes = plt.subplots(len(regions), len(sensors), figsize=(6.5 * len(sensors), 3.6 * len(regions)),
                             sharey=True, squeeze=False)
    for r, region in enumerate(regions):
        for c, sensor in enumerate(sensors):
            ax = axes[r, c]
            df = cr[(sensor, region)]
            ax.plot(df.columns, df.T.to_numpy(), color="k", lw=0.5, alpha=0.25)
            ax.plot(df.columns, df.mean(), color=COLORS.get(sensor), lw=2, marker="o", ms=2.5)
            ax.axhline(1.0, color="k", ls="--", lw=0.8)
            ax.set(title=f"{sensor} {region.upper()}", ylim=ylim)
            ax.grid(alpha=0.3)
        axes[r, 0].set_ylabel("Continuum removed")
    for ax in axes[-1]:
        ax.set_xlabel("Wavelength (nm)")
    fig.tight_layout()
    return fig


def plot_depth_histograms(depths: dict, ncols: int = 3, bins: int = 15):
    """Histogram of per-pixel absorption depth for every feature and sensor."""
    n = len(depths)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.6 * ncols, 3.2 * nrows), squeeze=False)
    for ax, (feature, per_sensor) in zip(axes.flat, depths.items()):
        values = np.concatenate([v.to_numpy() for v in per_sensor.values()])
        edges = np.histogram_bin_edges(values, bins=bins)
        for sensor, v in per_sensor.items():
            ax.hist(v, bins=edges, alpha=0.6, color=COLORS.get(sensor), label=sensor)
        ax.set(title=feature, xlabel="Absorption depth (1 − CR)")
        ax.grid(alpha=0.3)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel("Pixels")
    axes.flat[0].legend()
    fig.tight_layout()
    return fig
