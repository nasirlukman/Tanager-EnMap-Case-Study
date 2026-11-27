"""Compare Tanager-1 and EnMAP hyperspectral imagery for mineral mapping.

Code accompanying the blog post
https://nasirlukman.github.io/blog/2026/tanager-1-enmap-comparison/
written for the 2026 Tanager Open Data Competition.
"""

from .preprocess import band_wavelengths, preprocess_enmap, preprocess_tanager, to_envi
from .spectra import (
    continuum_removal,
    depth_table,
    extract_polygon,
    mask_water_vapor,
    roughness_table,
    sample_points,
    spectral_roughness,
)

__version__ = "1.0.0"

__all__ = [
    "band_wavelengths",
    "continuum_removal",
    "depth_table",
    "extract_polygon",
    "mask_water_vapor",
    "preprocess_enmap",
    "preprocess_tanager",
    "roughness_table",
    "sample_points",
    "spectral_roughness",
    "to_envi",
]
