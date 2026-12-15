"""Crop actual TIFF pixels without interpreting or assigning instance IDs."""

import gzip
import hashlib
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from PIL import Image
import tifffile


def test_generation_preserves_original_mask_pixels_and_crop_center(tmp_path):
    outlines = tmp_path / "outlines"
    field = outlines / "P1_DAOY"
    field.mkdir(parents=True)
    nuclei = np.zeros((190, 180, 3), dtype=np.uint16)
    nuclei[20:25, :25, 1] = 1  # Even a nonzero value below eight-bit precision is a mask pixel.
    cells = np.zeros_like(nuclei)
    cells[35:76, 34:39, 1] = 32896
    for compartment, pixels in [("Nuclei", nuclei), ("Cells", cells)]:
        tifffile.imwrite(field / f"{compartment}Outlines_P1_C03_1.tiff", pixels, photometric="rgb")
    crop = dict(Metadata_Plate="P1", Metadata_Well="C03", Metadata_Site=1, Metadata_ImageNumber=7,
                Metadata_Nuclei_Number_Object_Number=3, Metadata_Cells_Number_Object_Number=2,
                Metadata_cell_line="DAOY", Metadata_Nuclei_Location_Center_X=12.125,
                Metadata_Nuclei_Location_Center_Y=24.5, Metadata_Nucleocentric_Crop_Size=224,
                Metadata_Nucleocentric_Crop_Minimum_X=-100, Metadata_Nucleocentric_Crop_Minimum_Y=-88,
                Metadata_Nucleocentric_Crop_Maximum_X=124, Metadata_Nucleocentric_Crop_Maximum_Y=136)
    tifffile.imwrite(field / "CellsOutlines_P1_C03_3.tiff", cells, photometric="rgb")
    index = tmp_path / "crops_index.parquet"
    pd.DataFrame([crop, dict(crop, Metadata_Site=2, Metadata_ImageNumber=8),
                  dict(crop, Metadata_Site=3, Metadata_ImageNumber=9)]).to_parquet(index)
    repo = Path(__file__).resolve().parents[2]
    out = tmp_path / "mask-warehouse"
    result = subprocess.run(
        [sys.executable, str(repo / "5b.segmentation_outlines/build_mask_crops.py"),
         "--crop-index", str(index), "--outlines", str(outlines), "--plate", "P1", "--output", str(out)],
        capture_output=True, text=True, timeout=30, env={**os.environ, "PYTHONPATH": str(repo / "utils")},
    )
    assert result.returncode == 0, result.stderr
    masks = pd.read_parquet(out / "segmentation_index.parquet").set_index("Metadata_Site")
    first = masks.loc[1]
    relative = first["segmentation_jpeg"]
    with Image.open(out / relative) as image:
        assert image.size == (224, 224)
        decoded = np.array(image)
    expected_nuclei = np.zeros((224, 224), dtype=bool)
    expected_nuclei[108:113, 100:125] = True
    expected_cells = np.zeros_like(expected_nuclei)
    expected_cells[123:164, 134:139] = True
    np.testing.assert_array_equal(decoded[..., 2] > 180, expected_nuclei)
    np.testing.assert_array_equal(decoded[..., 0] > 200, expected_cells)
    assert (first["crop_center_x"], first["crop_center_y"]) == (112.125, 112.5)
    assert first["mask_status"] == "both"
    assert masks.loc[2, "mask_status"] == "missing_source"
    assert pd.isna(masks.loc[2, "segmentation_jpeg"])
    assert masks.loc[3, "mask_status"] == "cells_only"
    cell_only = masks.loc[3, "segmentation_jpeg"]
    with Image.open(out / cell_only) as image:
        decoded = np.array(image)
    np.testing.assert_array_equal(decoded[..., 0] > 200, expected_cells)
    assert not (decoded[..., 2] > 180).any()
    with gzip.open(out / "jpg-sha256.txt.gz", "rt") as manifest:
        assert manifest.read().splitlines() == [
            f"{hashlib.sha256((out / filename).read_bytes()).hexdigest()}  {filename}"
            for filename in [relative, cell_only]
        ]
