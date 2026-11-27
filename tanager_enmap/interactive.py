"""Interactive Jupyter tools (need ``ipyleaflet``, ``ipywidgets`` and ``plotly``).

* :func:`spectra_explorer` – click on a satellite basemap to plot the spectra
  of two preprocessed images at that location side by side.
* :func:`draw_polygon` – draw an AOI polygon on a map and read it back.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pyproj
import rasterio

from .preprocess import band_wavelengths
from .spectra import WATER_VAPOR_WINDOWS, _in_windows, sample_points

__all__ = ["spectra_explorer", "draw_polygon"]


def _bounds_wgs84(tif_path):
    with rasterio.open(tif_path) as src:
        t = pyproj.Transformer.from_crs(src.crs, "EPSG:4326", always_xy=True)
        b = src.bounds
        (lon0, lon1), (lat0, lat1) = t.transform([b.left, b.right], [b.bottom, b.top])
    return (lat0, lon0), (lat1, lon1)


def spectra_explorer(paths: dict, zoom: int = 13, height: str = "400px"):
    """Map + spectrum plot; click the map to compare the spectra of every image in ``paths``.

    ``paths`` maps a label to a preprocessed GeoTIFF, e.g.
    ``{"Tanager-1": "TANAGER_preprocessed.tif", "EnMAP": "ENMAP_preprocessed.tif"}``.
    """
    import ipyleaflet
    import ipywidgets as widgets
    import plotly.graph_objects as go

    colors = ["blue", "red", "green", "orange"]
    (lat0, lon0), (lat1, lon1) = _bounds_wgs84(next(iter(paths.values())))
    m = ipyleaflet.Map(center=[(lat0 + lat1) / 2, (lon0 + lon1) / 2], zoom=zoom,
                       basemap=ipyleaflet.basemaps.Esri.WorldImagery,
                       layout=widgets.Layout(height=height, width="100%"))
    m.add_layer(ipyleaflet.Rectangle(bounds=((lat0, lon0), (lat1, lon1)), color="yellow", weight=2, fill_opacity=0.05))
    marker = ipyleaflet.Marker(location=[(lat0 + lat1) / 2, (lon0 + lon1) / 2], visible=False, draggable=False)
    m.add_layer(marker)

    wls = {name: band_wavelengths(p) for name, p in paths.items()}
    fig = go.FigureWidget()
    for (name, wl), color in zip(wls.items(), colors):
        fig.add_trace(go.Scatter(x=wl, y=np.full(wl.size, np.nan), name=name, line=dict(color=color, width=1.5),
                                 hovertemplate="<b>%{x:.1f} nm</b><br>%{y:.3f}<extra></extra>"))
    fig.update_layout(title="Click inside the yellow box", xaxis_title="Wavelength (nm)",
                      yaxis_title="Reflectance", yaxis_range=[0, 1], template="plotly_white",
                      height=350, margin=dict(l=40, r=20, t=40, b=30))

    def on_click(**kwargs):
        if kwargs.get("type") != "click":
            return
        lat, lon = kwargs["coordinates"]
        marker.location, marker.visible = [lat, lon], True
        point = pd.DataFrame({"lat": [lat], "lon": [lon]})
        with fig.batch_update():
            fig.layout.title.text = f"Surface reflectance at {lat:.5f}, {lon:.5f}"
            for trace, (name, path) in zip(fig.data, paths.items()):
                y = sample_points(path, point).iloc[0].to_numpy()
                y[_in_windows(wls[name], WATER_VAPOR_WINDOWS)] = np.nan
                trace.y = np.where(np.isfinite(y), y, None)

    m.on_interaction(on_click)
    return widgets.VBox([m, fig], layout=widgets.Layout(width="100%"))


def draw_polygon(center, zoom: int = 14, height: str = "400px"):
    """Map with a polygon draw tool.

    Returns ``(map, get_polygon)``; after drawing, ``get_polygon()`` gives the
    last polygon as a shapely geometry (EPSG:4326).
    """
    import ipyleaflet
    import ipywidgets as widgets
    from shapely.geometry import shape

    m = ipyleaflet.Map(center=list(center), zoom=zoom, basemap=ipyleaflet.basemaps.Esri.WorldImagery,
                       layout=widgets.Layout(height=height, width="100%"))
    draw = ipyleaflet.DrawControl(polygon={"shapeOptions": {"color": "#00FFFF", "fillOpacity": 0.3}},
                                  polyline={}, circlemarker={})
    m.add_control(draw)

    def get_polygon():
        if not draw.last_draw or not draw.last_draw.get("geometry"):
            raise RuntimeError("draw a polygon on the map first")
        return shape(draw.last_draw["geometry"])

    return m, get_polygon
