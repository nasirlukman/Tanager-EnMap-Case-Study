"""Bring Tanager-1 and EnMAP L2A surface reflectance onto a common footing.

Both functions read only the window that covers the area of interest, mask
invalid pixels (cloud, cirrus, shadow, fill values), scale reflectance to 0–1,
set pixels outside the AOI polygon to NaN and write a float32 GeoTIFF whose
band descriptions hold the band-centre wavelengths (``"2206.20 nm"``).
"""

from __future__ import annotations

import logging
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import geopandas as gpd
import h5py
import numpy as np
import rasterio
from rasterio.mask import raster_geometry_mask

log = logging.getLogger(__name__)

__all__ = [
    "preprocess_tanager",
    "preprocess_enmap",
    "read_enmap_wavelengths",
    "band_wavelengths",
    "to_envi",
]

TANAGER_SR_DATASET = "HDFEOS/GRIDS/HYP/Data Fields/surface_reflectance"
_FILL_VALUES = (-9999, -32768)


def _aoi_shapes(aoi, crs):
    gdf = gpd.read_file(aoi) if isinstance(aoi, (str, Path)) else aoi
    if not isinstance(gdf, gpd.GeoDataFrame):
        gdf = gpd.GeoDataFrame(geometry=[gdf], crs="EPSG:4326")
    return [geom.__geo_interface__ for geom in gdf.to_crs(crs).geometry]


def _write(out_path, cube, wavelengths, crs, transform):
    profile = {"driver": "GTiff", "height": cube.shape[1], "width": cube.shape[2], "count": cube.shape[0],
               "dtype": "float32", "crs": crs, "transform": transform, "nodata": np.nan,
               "compress": "deflate", "tiled": True, "predictor": 3}
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(out_path, "w", **profile) as dst:
        dst.write(cube.astype("float32"))
        for i, wl in enumerate(wavelengths, start=1):
            dst.set_band_description(i, f"{wl:.2f} nm")
    log.info("wrote %s %s", out_path, cube.shape)
    return out_path


def preprocess_tanager(scene_dir, aoi, out_path=None) -> Path:
    """Clip and mask a Tanager-1 ortho surface-reflectance scene.

    Needs ``*_ortho_sr_hdf5.h5`` and ``*_ortho_beta_udm.tif`` in ``scene_dir``.
    UDM bands 1–3 flag cloud, cirrus and no-data; bands flagged as bad in the
    HDF5 ``good_wavelengths`` attribute are set to NaN.

    Parameters
    ----------
    aoi
        Path to a vector file or a GeoDataFrame / shapely geometry (EPSG:4326).
    out_path
        Output GeoTIFF; defaults to ``<scene_dir>/TANAGER_preprocessed.tif``.
    """
    scene_dir = Path(scene_dir)
    h5_path = next(scene_dir.glob("*_ortho_sr_hdf5.h5"))
    udm_path = next(scene_dir.glob("*_ortho_beta_udm.tif"))

    with rasterio.open(udm_path) as udm:
        outside, transform, window = raster_geometry_mask(udm, _aoi_shapes(aoi, udm.crs), crop=True)
        cloud, cirrus, nodata = udm.read([1, 2, 3], window=window)
        crs = udm.crs
    invalid = outside | (cloud != 0) | (cirrus != 0) | (nodata != 0)
    rows, cols = (slice(int(s.start), int(s.stop)) for s in window.toslices())

    with h5py.File(h5_path, "r") as f:
        ds = f[TANAGER_SR_DATASET]
        wavelengths = np.asarray(ds.attrs["wavelengths"], dtype=float)
        good = np.asarray(ds.attrs["good_wavelengths"]).astype(bool)
        cube = ds[:, rows, cols].astype("float32")

    for fill in _FILL_VALUES:
        cube[cube == fill] = np.nan
    cube[:, invalid] = np.nan
    cube[~good] = np.nan
    log.info("Tanager: %d valid pixels in AOI", int((~invalid).sum()))
    return _write(out_path or scene_dir / "TANAGER_preprocessed.tif", cube, wavelengths, crs, transform)


def read_enmap_wavelengths(metadata_xml) -> np.ndarray:
    """Band-centre wavelengths (nm) from an EnMAP ``*-METADATA.XML`` file."""
    root = ET.parse(metadata_xml).getroot()
    return np.array([float(e.text) for e in root.iter() if e.tag.endswith("wavelengthCenterOfBand")])


def preprocess_enmap(scene_dir, aoi, out_path=None, scale: float = 10000.0) -> Path:
    """Clip and mask an EnMAP L2A scene.

    Needs ``*SPECTRAL_IMAGE.TIF``, ``*METADATA.XML`` and the
    ``*QL_QUALITY_CLOUD``, ``*QL_QUALITY_CLOUDSHADOW`` and ``*QL_QUALITY_CIRRUS``
    masks in ``scene_dir``. Reflectance is divided by ``scale``.
    """
    scene_dir = Path(scene_dir)
    img_path = next(scene_dir.glob("*SPECTRAL_IMAGE.TIF"))
    wavelengths = read_enmap_wavelengths(next(scene_dir.glob("*METADATA.XML")))

    with rasterio.open(img_path) as src:
        outside, transform, window = raster_geometry_mask(src, _aoi_shapes(aoi, src.crs), crop=True)
        cube = src.read(window=window).astype("float32")
        crs = src.crs
    if cube.shape[0] != wavelengths.size:
        raise ValueError(f"{cube.shape[0]} bands in image but {wavelengths.size} wavelengths in metadata")

    invalid = outside.copy()
    for name in ("CLOUD", "CLOUDSHADOW", "CIRRUS"):
        with rasterio.open(next(scene_dir.glob(f"*QL_QUALITY_{name}.TIF"))) as q:
            invalid |= q.read(1, window=window) != 0

    cube[cube == -32768] = np.nan
    cube /= scale
    cube[:, invalid] = np.nan
    log.info("EnMAP: %d valid pixels in AOI", int((~invalid).sum()))
    return _write(out_path or scene_dir / "ENMAP_preprocessed.tif", cube, wavelengths, crs, transform)


def band_wavelengths(tif_path) -> np.ndarray:
    """Wavelengths parsed from the band descriptions (``"<value> nm"``) of a GeoTIFF."""
    with rasterio.open(tif_path) as src:
        out = []
        for desc in src.descriptions:
            match = re.search(r"([\d.]+)\s*nm", str(desc), re.IGNORECASE)
            if match is None:
                raise ValueError(f"no wavelength in band description {desc!r}")
            out.append(float(match.group(1)))
    return np.array(out)


def to_envi(tif_path, out_path=None) -> tuple[Path, Path]:
    """Convert a preprocessed GeoTIFF to ENVI format with a wavelength header.

    Useful for tools that read ENVI files, such as HypPy (used for the
    Minimum Wavelength Mapper in the blog post).
    """
    tif_path = Path(tif_path)
    img_path = Path(out_path) if out_path else tif_path.with_suffix(".img")
    hdr_path = img_path.with_suffix(".hdr")
    wavelengths = band_wavelengths(tif_path)
    with rasterio.open(tif_path) as src:
        profile = src.profile.copy()
        profile.pop("nodata", None)
        for key in ("compress", "tiled", "blockxsize", "blockysize", "predictor"):
            profile.pop(key, None)
        profile.update(driver="ENVI", interleave="bsq")
        with rasterio.open(img_path, "w", **profile) as dst:
            for b in range(1, src.count + 1):
                data = src.read(b)
                data[data == -32768] = np.nan
                dst.write(data, b)
    lines = [ln for ln in hdr_path.read_text().splitlines(keepends=True)
             if not ln.strip().startswith("data ignore value")]
    lines += ["data ignore value = NaN\n", "wavelength units = Nanometers\n",
              "wavelength = {\n" + ",\n".join(f"  {wl:.2f}" for wl in wavelengths) + "\n}\n"]
    hdr_path.write_text("".join(lines))
    return img_path, hdr_path
