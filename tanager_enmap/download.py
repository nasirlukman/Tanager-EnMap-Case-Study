"""Download Tanager-1 scenes from Planet's open STAC catalogue.

EnMAP L2A products are ordered and downloaded through the DLR EOWEB portal
(https://eoweb.dlr.de); that step is manual.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pystac
import requests

from .overlaps import TANAGER_ROOT

log = logging.getLogger(__name__)

__all__ = ["find_tanager_item", "download_tanager_scene", "PREPROCESSING_ASSETS"]

#: Assets needed by :func:`tanager_enmap.preprocess.preprocess_tanager`.
PREPROCESSING_ASSETS = ("ortho_sr_hdf5", "ortho_beta_udm")


def find_tanager_item(scene_id: str, collection: str | None = None) -> pystac.Item:
    """Locate a Tanager-1 scene in the open catalogue by its ID (e.g. ``20250911_191547_88_4001``)."""
    url = f"{TANAGER_ROOT}/catalog.json" if collection is None else f"{TANAGER_ROOT}/{collection}/collection.json"
    for item in pystac.read_file(url).get_items(recursive=True):
        if item.id == scene_id:
            return item
    raise LookupError(f"scene {scene_id} not found under {url}")


def download_tanager_scene(scene_id: str, out_dir, assets=PREPROCESSING_ASSETS, collection: str | None = None,
                           overwrite: bool = False, chunk_size: int = 1 << 20) -> list[Path]:
    """Download the given assets of one Tanager-1 scene.

    Parameters
    ----------
    assets
        Asset keys to fetch; ``None`` downloads everything (about 4 GB per
        scene). The default fetches only what the preprocessing needs.
    collection
        Sub-collection to search (e.g. ``"energy-mining"``), which is much
        faster than searching the whole catalogue.
    """
    from tqdm.auto import tqdm

    item = find_tanager_item(scene_id, collection)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for key, asset in item.assets.items():
        if assets is not None and key not in assets:
            continue
        url = asset.get_absolute_href()
        path = out_dir / url.split("?")[0].rsplit("/", 1)[-1]
        paths.append(path)
        if path.exists() and not overwrite:
            log.info("skipping existing %s", path.name)
            continue
        with requests.get(url, stream=True, timeout=60) as r:
            r.raise_for_status()
            total = int(r.headers.get("content-length", 0)) or None
            tmp = path.with_suffix(path.suffix + ".part")
            with open(tmp, "wb") as f, tqdm(total=total, unit="B", unit_scale=True, desc=path.name) as bar:
                for chunk in r.iter_content(chunk_size=chunk_size):
                    f.write(chunk)
                    bar.update(len(chunk))
            tmp.replace(path)
    return paths
