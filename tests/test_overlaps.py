import pystac
import pytest
from datetime import datetime, timezone
from shapely.geometry import box, mapping

from tanager_enmap import overlaps


def make_item(item_id, geom, when, **props):
    return pystac.Item(id=item_id, geometry=mapping(geom), bbox=list(geom.bounds),
                       datetime=when, properties=props)


class FakeSearch:
    def __init__(self, items):
        self._items = items

    def items(self):
        return iter(self._items)


class FakeClient:
    def __init__(self, items):
        self.items = items

    def search(self, collections, bbox, datetime):
        q = box(*bbox)
        return FakeSearch([i for i in self.items if box(*i.bbox).intersects(q)])


def test_find_overlaps_summary(monkeypatch):
    t = datetime(2025, 9, 11, 19, 15, tzinfo=timezone.utc)
    e = datetime(2025, 8, 23, 18, 50, tzinfo=timezone.utc)
    tanager = [make_item("T1", box(0, 0, 1, 1), t, cloud_percent=3, **{"view:sun_elevation": 53.6, "view:off_nadir": 15.4})]
    enmap = [
        make_item("E1", box(0.5, 0.5, 2, 2), e, **{"eo:cloud_cover": 13, "enmap:sunElevationAngle": "59.06",
                                                   "enmap:acrossOffNadirAngle": "11.0", "enmap:alongOffNadirAngle": "4.24"}),
        make_item("E2", box(5, 5, 6, 6), e, **{"eo:cloud_cover": 0}),   # does not overlap
    ]
    monkeypatch.setattr(overlaps, "_tanager_items", lambda collection: iter(tanager))
    monkeypatch.setattr(overlaps.Client, "open", staticmethod(lambda url, stac_io=None: FakeClient(enmap)))

    gdf = overlaps.find_overlaps(["tanager", "enmap"], progress=False)
    assert len(gdf) == 1
    row = gdf.iloc[0]
    assert row["enmap_id"] == "E1"
    assert row["max_cloud_cover"] == 13
    assert row["time_range_days"] == pytest.approx(19.02, abs=0.01)
    assert row["delta_sun_elev"] == pytest.approx(5.46, abs=0.01)
    assert row["delta_off_nadir"] == pytest.approx(15.4 - 11.79, abs=0.01)
    assert row.geometry.equals(box(0.5, 0.5, 1, 1))
    assert row["overlap_area_sqkm"] > 0

    kept = overlaps.filter_overlaps(gdf, max_cloud=10)
    assert kept.empty
