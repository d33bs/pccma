#!/usr/bin/env python3
"""Make aligned dashboard JPEGs from saved CellProfiler outline TIFFs (no instances inferred)."""

import argparse
import gzip
import hashlib
from pathlib import Path
import re
import shutil
import tempfile

import numpy as np
import pandas as pd
import tifffile
from crop_warehouse import FINAL_PROFILE_KEY, GEOMETRY_COLUMNS, encode_jpeg, require_unique_keys
from nucleocentric_crops import crop_with_padding


CENTER_COLUMNS = [f"Metadata_Nuclei_Location_Center_{axis}" for axis in "XY"]
SIZE = "Metadata_Nucleocentric_Crop_Size"
COLORS = {"Cells": (255, 145, 48), "Nuclei": (56, 230, 255)}


def component(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", value):
        raise ValueError(f"Invalid path component: {value!r}")
    return value


def read_mask(path):
    """Interpret each nonzero saved outline pixel as foreground, at its original location."""
    image = tifffile.imread(path)
    if image.ndim == 2:
        return image != 0
    if image.ndim == 3 and image.shape[-1] == 3:
        return np.any(image != 0, axis=-1)
    raise ValueError(f"Unexpected outline TIFF shape {image.shape}: {path}")


def geometry(record):
    values = [record[column] for column in [*GEOMETRY_COLUMNS, SIZE]]
    if not all(float(value).is_integer() for value in values):
        raise ValueError("Crop bounds and size must be integral")
    top, bottom, left, right, size = map(int, values)
    x, y = float(record[CENTER_COLUMNS[0]]) - left, float(record[CENTER_COLUMNS[1]]) - top
    if not (bottom - top == right - left == size and 0 <= x < size and 0 <= y < size):
        raise ValueError("Crop bounds, size or recorded center are inconsistent")
    return (top, bottom, left, right), (x, y), size


def build_mask_crops(crop_index, outlines, output, *, plate):
    """Write aligned mask derivatives and an exact object-key index to a new directory."""
    component(plate)
    outlines, output = Path(outlines), Path(output)
    if not outlines.is_dir():
        raise ValueError(f"Outline TIFF directory not found: {outlines}")
    if output.exists() or output.is_symlink():
        raise ValueError(f"Refusing to replace existing output: {output}")
    crops = pd.read_parquet(crop_index, columns=FINAL_PROFILE_KEY + GEOMETRY_COLUMNS + CENTER_COLUMNS +
                           [SIZE, "Metadata_cell_line"], filters=[("Metadata_Plate", "==", plate)])
    if crops.empty:
        raise ValueError(f"No crop-index rows for plate {plate}")
    require_unique_keys(crops, FINAL_PROFILE_KEY, "Crop index")
    if crops["Metadata_cell_line"].isna().any():
        raise ValueError("Crop index has missing cell-line names")

    output.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f".{output.name}.partial-", dir=output.parent))
    rows, hashes = [], {}
    try:
        fields = crops.groupby(["Metadata_cell_line", "Metadata_Well", "Metadata_Site"], sort=True)
        for (line, well, site), field in fields:
            component(line)
            component(well)
            if not float(site).is_integer() or site < 1:
                raise ValueError(f"Invalid site: {site}")
            masks, source = {}, {}
            for name in COLORS:
                relative = Path(f"{plate}_{line}") / f"{name}Outlines_{plate}_{well}_{site:d}.tiff"
                path = outlines / relative
                source[f"{name}_source_tiff"] = relative.as_posix() if path.is_file() else None
                source[f"{name}_source_sha256"] = None
                if path.is_file():
                    masks[name] = read_mask(path)
                    with path.open("rb") as handle:
                        source[f"{name}_source_sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
            if len({mask.shape for mask in masks.values()}) > 1:
                raise ValueError(f"Mismatched source mask dimensions: {plate}/{well}/{site}")
            status = {0: "missing_source", 2: "both"}.get(len(masks), next(iter(masks), "").lower() + "_only")
            for record in field.to_dict("records"):
                box, (x, y), size = geometry(record)
                row = {key: record[key] for key in FINAL_PROFILE_KEY}
                relative = None
                if masks:
                    # Generate colors from the original pixels only. Keep open edges, touching
                    # outlines, and neighbors. Black crop padding is not new mask foreground.
                    rgb = np.zeros((size, size, 3), dtype=np.uint8)
                    for name, mask in masks.items():
                        cropped, _ = crop_with_padding(mask, box, pad_value=False)
                        rgb[cropped] = np.maximum(rgb[cropped], COLORS[name])
                    nucleus = record["Metadata_Nuclei_Number_Object_Number"]
                    cell = record["Metadata_Cells_Number_Object_Number"]
                    identifier = f"{plate}_{well}_f{site:02d}_nuc{nucleus:04d}_cell{cell:04d}"
                    relative = f"crops/{plate}/{line}/{well}/f{site:02d}/{identifier}_segmentation.jpg"
                    target = work / relative
                    target.parent.mkdir(parents=True, exist_ok=True)
                    jpeg = encode_jpeg(rgb, quality=100)
                    with target.open("xb") as handle:
                        handle.write(jpeg)
                    hashes[relative] = hashlib.sha256(jpeg).hexdigest()
                rows.append({**row, **source, "crop_center_x": x, "crop_center_y": y,
                             "segmentation_jpeg": relative, "mask_status": status})
        if not hashes:
            raise ValueError(f"No CellProfiler outline TIFFs matched crop-index fields on {plate}")
        index = pd.DataFrame(rows)
        index.to_parquet(work / "segmentation_index.parquet", index=False)
        with gzip.open(work / "jpg-sha256.txt.gz", "wt", encoding="utf-8") as manifest:
            for path, digest in sorted(hashes.items()):
                manifest.write(f"{digest}  {path}\n")
        if output.exists() or output.is_symlink():
            raise ValueError(f"Output appeared during build: {output}")
        work.rename(output)
    finally:
        if work.exists():
            shutil.rmtree(work)
    return index["mask_status"].value_counts().to_dict()


def main():
    """Generate the mask JPEG and index for one plate."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--crop-index", type=Path, required=True)
    parser.add_argument("--outlines", type=Path, required=True)
    parser.add_argument("--plate", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(build_mask_crops(args.crop_index, args.outlines, args.output, plate=args.plate))


if __name__ == "__main__":
    main()
