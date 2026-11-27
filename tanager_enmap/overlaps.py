"""Find coincident Tanager-1, EnMAP and EMIT acquisitions through their STAC catalogues.

The search starts from the first dataset in ``datasets`` (Tanager-1 by
default), then, for every scene found, queries the next dataset for scenes
whose footprints intersect it, and so on. Each result row describes one chain
of intersecting scenes with its exact overlap polygon, area, time separation
and differences in sun elevation and off-nadir angle.
"""

from __future__ import annotations

import logging
import math
from typing import Iterable

import geopandas as gpd
import pandas as pd
import pystac
from pystac_client import Client
from pystac_client.stac_api_io import StacApiIO
from shapely.geometry import shape
from shapely.geometry.base import BaseGeometry
from urllib3.util.retry import Retry

log = logging.getLogger(__name__)

__all__ = ["STAC_ENDPOINTS", "TANAGER_ROOT", "find_overlaps", "filter_overlaps", "overlap_map"]

#: Planet's open Tanager-1 catalogue; sub-collections such as ``energy-mining`` live below it.
TANAGER_ROOT = "https://www.planet.com/data/stac/tanager-core-imagery"

#: STAC APIs and collections used for EnMAP and EMIT.
STAC_ENDPOINTS = {
    "enmap": {"url": "https://geoservice.dlr.de/eoc/ogc/stac/v1/", "collection": "ENMAP_HSI_L2A"},
    "emit": {"url": "https://cmr.earthdata.nasa.gov/stac/LPCLOUD", "collection": "EMITL2ARFL.v001"},
}

_ORDER = ("tanager", "enmap", "emit")


def _to_float(value):
    try:
        return float(value) if value is not None else None
    except (TypeError, ValueError):
        return None


def _utc(value) -> pd.Timestamp:
    ts = pd.Timestamp(value)
    return ts.tz_convert("UTC") if ts.tzinfo else ts.tz_localize("UTC")


def _item_time(item: pystac.Item) -> pd.Timestamp:
    return _utc(item.datetime or item.properties.get("datetime") or item.properties.get("start_datetime"))


def _scene_record(prefix: str, item: pystac.Item) -> dict:
    """Acquisition metadata of one STAC item, with keys prefixed by the dataset name."""
    p = item.properties
    sun_elev = _to_float(p.get("view:sun_elevation", p.get("enmap:sunElevationAngle")))
    sun_az = _to_float(p.get("view:sun_azimuth", p.get("enmap:sunAzimuthAngle")))
    off_nadir = _to_float(p.get("view:off_nadir"))
    if off_nadir is None and "enmap:acrossOffNadirAngle" in p:
        across = _to_float(p.get("enmap:acrossOffNadirAngle")) or 0.0
        along = _to_float(p.get("enmap:alongOffNadirAngle")) or 0.0
        off_nadir = math.hypot(across, along)
    cloud = _to_float(p.get("cloud_percent", p.get("eo:cloud_cover")))
    return {
        f"{prefix}_id": item.id,
        f"{prefix}_datetime": _item_time(item).isoformat(),
        f"{prefix}_cloud": 100.0 if cloud is None else cloud,
        f"{prefix}_sun_elev": None if sun_elev is None else round(sun_elev, 2),
        f"{prefix}_sun_az": None if sun_az is None else round(sun_az, 2),
        f"{prefix}_off_nadir": None if off_nadir is None else round(off_nadir, 2),
    }


def _tanager_items(collection: str | None):
    url = f"{TANAGER_ROOT}/catalog.json" if collection is None else f"{TANAGER_ROOT}/{collection}/collection.json"
    try:
        node = pystac.read_file(url)
    except Exception as exc:  # network errors, missing sub-collection
        raise RuntimeError(f"Could not open the Tanager catalogue at {url}") from exc
    return node.get_items(recursive=True)


def find_overlaps(
    datasets: Iterable[str] = ("tanager", "enmap"),
    datetime_range: str = "2025-01-01T00:00:00Z/2026-12-31T23:59:59Z",
    aoi: BaseGeometry | None = None,
    tanager_collection: str | None = None,
    progress: bool = True,
) -> gpd.GeoDataFrame:
    """Overlapping acquisitions of two or three hyperspectral missions.

    Parameters
    ----------
    datasets
        Any combination of ``"tanager"``, ``"enmap"`` and ``"emit"``; the first
        in that order is the base dataset.
    datetime_range
        ISO 8601 interval ``"start/end"``.
    aoi
        Optional area of interest (shapely geometry, EPSG:4326). Overlaps are
        clipped to it.
    tanager_collection
        Tanager sub-collection, e.g. ``"energy-mining"``. ``None`` searches the
        whole open catalogue (slow).

    Returns
    -------
    GeoDataFrame (EPSG:4326) with one row per chain of intersecting scenes,
    the overlap polygon, ``overlap_area_sqkm``, ``max_cloud_cover``,
    ``time_range_days``, ``delta_sun_elev`` and ``delta_off_nadir``.
    """
    datasets = [d for d in _ORDER if d in set(datasets)]
    if len(datasets) < 2:
        raise ValueError("give at least two of 'tanager', 'enmap', 'emit'")
    if progress:
        from tqdm.auto import tqdm
    else:
        def tqdm(x, **_):
            return x

    retry = Retry(total=5, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    clients = {d: Client.open(STAC_ENDPOINTS[d]["url"], stac_io=StacApiIO(max_retries=retry))
               for d in datasets if d != "tanager"}
    start, end = (_utc(t) for t in datetime_range.split("/"))

    # ---- base dataset ---------------------------------------------------
    base, rest = datasets[0], datasets[1:]
    if base == "tanager":
        items = list(_tanager_items(tanager_collection))
    else:
        bbox = list(aoi.bounds) if aoi is not None else [-180, -90, 180, 90]
        items = list(clients[base].search(collections=[STAC_ENDPOINTS[base]["collection"]],
                                          bbox=bbox, datetime=datetime_range).items())
    matches = []
    for item in tqdm(items, desc=f"{base} scenes"):
        when = _item_time(item)
        geom = shape(item.geometry)
        if not start <= when <= end or (aoi is not None and not aoi.intersects(geom)):
            continue
        matches.append({**_scene_record(base, item),
                        "geometry": geom if aoi is None else geom.intersection(aoi)})
    log.info("%d %s scenes in range", len(matches), base)

    # ---- intersect with the other datasets ------------------------------
    for dataset in rest:
        collection = STAC_ENDPOINTS[dataset]["collection"]
        extended = []
        for match in tqdm(matches, desc=f"intersecting {dataset}"):
            try:
                found = list(clients[dataset].search(collections=[collection], bbox=list(match["geometry"].bounds),
                                                     datetime=datetime_range).items())
            except Exception as exc:  # keep going if one query fails
                log.warning("query for %s failed: %s", dataset, exc)
                continue
            for item in found:
                geom = shape(item.geometry)
                if match["geometry"].intersects(geom):
                    extended.append({**match, **_scene_record(dataset, item),
                                     "geometry": match["geometry"].intersection(geom)})
        matches = extended
        if not matches:
            log.warning("no overlaps left after intersecting %s", dataset)
            return gpd.GeoDataFrame(geometry=[], crs="EPSG:4326")

    # ---- summary columns ------------------------------------------------
    gdf = gpd.GeoDataFrame(matches, geometry="geometry", crs="EPSG:4326")

    def spread(suffix):
        cols = [f"{d}_{suffix}" for d in datasets]
        return gdf[cols].max(axis=1) - gdf[cols].min(axis=1)

    times = gdf[[f"{d}_datetime" for d in datasets]].apply(pd.to_datetime, utc=True, format="ISO8601")
    gdf["overlap_area_sqkm"] = (gdf.to_crs(epsg=6933).area / 1e6).round(2)
    gdf["max_cloud_cover"] = gdf[[f"{d}_cloud" for d in datasets]].max(axis=1)
    gdf["time_range_days"] = ((times.max(axis=1) - times.min(axis=1)).dt.total_seconds() / 86400).round(2)
    gdf["delta_sun_elev"] = spread("sun_elev").round(2)
    gdf["delta_off_nadir"] = spread("off_nadir").round(2)
    return gdf[[c for c in gdf.columns if c != "geometry"] + ["geometry"]]


def filter_overlaps(gdf: gpd.GeoDataFrame, max_cloud: float = 30, max_delta_sun_elev: float = 15,
                    max_delta_off_nadir: float = 15, min_area_sqkm: float = 0) -> gpd.GeoDataFrame:
    """Keep comparable overlaps and sort them by time separation."""
    keep = ((gdf["max_cloud_cover"] < max_cloud) & (gdf["delta_sun_elev"] < max_delta_sun_elev)
            & (gdf["delta_off_nadir"] < max_delta_off_nadir) & (gdf["overlap_area_sqkm"] >= min_area_sqkm))
    return gdf[keep].sort_values("time_range_days")


def overlap_map(gdf: gpd.GeoDataFrame, index, zoom: int = 12, height: str = "500px"):
    """Interactive ipyleaflet map of one overlap polygon on satellite imagery."""
    import ipyleaflet
    import ipywidgets as widgets

    row = gdf.loc[[index]]
    centroid = row.to_crs(epsg=6933).centroid.to_crs(epsg=4326).iloc[0]
    m = ipyleaflet.Map(center=[centroid.y, centroid.x], zoom=zoom,
                       basemap=ipyleaflet.basemaps.Esri.WorldImagery,
                       layout=widgets.Layout(height=height, width="100%"))
    layer = ipyleaflet.GeoJSON(data=row[["overlap_area_sqkm", "geometry"]].__geo_interface__,
                               style={"color": "#00FFFF", "fillColor": "#00FFFF", "fillOpacity": 0.3, "weight": 2})
    r = row.iloc[0]
    layer.popup = widgets.HTML(
        f"<b>Overlap {index}</b><br>Area: {r['overlap_area_sqkm']} km²<br>"
        f"Time gap: {r['time_range_days']} days<br>Max cloud: {r['max_cloud_cover']} %")
    m.add_layer(layer)
    m.add_control(ipyleaflet.LayersControl())
    return m
