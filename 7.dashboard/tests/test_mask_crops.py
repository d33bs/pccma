"""Exercise packaging and display of aligned mask JPEGs."""

import gzip
import hashlib
from io import BytesIO
from pathlib import Path
import zipfile

import duckdb
import pandas as pd
import pyarrow.parquet as pq
from PIL import Image, ImageDraw
from playwright.sync_api import expect

from test_browser import browser, origin, pointer_target, site  # noqa: F401
from test_build_report import builder, tables  # noqa: F401
from test_pages import make_config, pages, pilot  # noqa: F401


def write_mask_index(path, crops, warehouse):
    report = builder()
    rows = []
    for i, crop in enumerate(crops.to_dict("records")):
        relative = str(Path(crop["composite"]).with_name(f"mask-{i}.jpg"))
        size = crop["Metadata_Nucleocentric_Crop_Size"]
        image = Image.new("RGB", (size, size))
        last = min(45, size - 1)
        ImageDraw.Draw(image).rectangle((min(25, last), min(25, last), last, last), fill=(56, 230, 255))
        if size == 224:
            ImageDraw.Draw(image).rectangle((125, 25, 145, 45), fill=(255, 145, 48))
        image.save(warehouse / relative, quality=100, subsampling=0)
        rows.append({**{key: crop[key] for key in report.OBJECT_KEY}, "segmentation_jpeg": relative,
                     "crop_center_x": min(91.25, size - 2.75), "crop_center_y": min(80.5, size - 2.5),
                     "mask_status": "both"})
    pd.DataFrame(rows).to_parquet(path, index=False)
    return rows


def test_pages_round_trip_catalogs_mask_asset_and_marker(pilot, tmp_path):  # noqa: F811
    crops = pd.read_parquet(pilot["crop_index"]).iloc[:1]
    rows = write_mask_index(pilot["segmentation_index"], crops, pilot["warehouse"])
    with gzip.open(pilot["source_hashes"], "at") as stream:
        for row in rows:
            relative = row["segmentation_jpeg"]
            stream.write(f"{hashlib.sha256((pilot['warehouse'] / relative).read_bytes()).hexdigest()}  {relative}\n")
    archive = pilot["output"]
    descriptor = pages.package(**pilot)
    assert descriptor["expected"] == {"cells": 1, "assets": 7}
    config = make_config(tmp_path, archive, expected=descriptor["expected"])
    staged, output = tmp_path / "staged", tmp_path / "site"
    pages.stage(config=config, archive=archive, output=staged)
    result = pages.build(config=config, inputs=staged, output=output)
    assert result["images"]["files"] == 7
    relative = "assets/" + rows[0]["segmentation_jpeg"]
    assert (output / relative).is_file()
    with duckdb.connect(str(output / "data/pilot.duckdb"), read_only=True) as db:
        assert db.execute("SELECT crop_center_x, crop_center_y, mask_status FROM cells").fetchone() == (13.25, 13.5, "both")
        assert db.execute("SELECT path FROM image_assets WHERE channel = 'segmentation'").fetchone() == (relative,)
    with zipfile.ZipFile(output / result["example_warehouse"]["path"]) as example:
        root = "pccma-example-warehouse/"
        assert not [name for name in example.namelist() if name.endswith(".jpg")]
        segmentations = pq.read_table(BytesIO(example.read(root + "images/cell_segmentations/part-0000.parquet")))
        assert segmentations.num_rows == 1
        row = segmentations.to_pylist()[0]
        assert row["segmentation_jpeg"] == (output / relative).read_bytes()
        assert (row["mask_status"], row["crop_center_x"], row["crop_center_y"]) == ("both", 13.25, 13.5)
        crops = pq.read_table(BytesIO(example.read(root + "images/image_crops/part-0000.parquet")))
        assert "segmentation_jpeg" not in crops.column_names, "outlines are stored once, in their own table"
        assert "`images.cell_segmentations.segmentation_jpeg`" in example.read(root + "README.md").decode()
    assert result["example_warehouse"]["images"] == 7


def test_mask_and_center_toggle_in_hover_and_pin(browser, origin, site, tmp_path):  # noqa: F811
    _, original = site
    report = builder()
    warehouse = tmp_path / "warehouse"
    segmentation = tmp_path / "segmentation_index.parquet"
    index_path = tmp_path / "index.parquet"
    write_mask_index(segmentation, pd.read_parquet(index_path), warehouse)
    report.build_report(umap_path=tmp_path / "umap.parquet", index_path=index_path, warehouse=warehouse,
                        output=tmp_path / "masked", plate="P1", run_id=original["run_id"],
                        segmentation_index_path=segmentation)
    page = browser.new_page(viewport={"width": 1440, "height": 1100})
    page.goto(origin + "/masked/")
    for name in ("ER", "RNA", "AGP", "Mito"):
        page.locator(f"#channel-toggle-{name}").uncheck()
    pinned, hovered = pointer_target(page, 0), pointer_target(page, 1)
    page.mouse.click(pinned["x"], pinned["y"])
    page.mouse.move(hovered["x"], hovered["y"])
    toggle = page.locator("#segmentation-toggle")
    expect(toggle).to_be_checked()

    # Use the composited screen pixels, including the SVG over the channel canvas.
    render = page.locator("#crop-area canvas, #hover-preview canvas")
    colors = {"Nuclei outlines": (56, 230, 255), "Cell outlines": (255, 145, 48), "Nucleus center": (255, 52, 52)}
    samples = dict(zip(colors, [(32, 32), (132, 32), (91, 80)]))

    def assert_pixels(layers):
        expect(render).to_have_count(2)
        for canvas in render.all():
            with Image.open(BytesIO(canvas.screenshot(timeout=5000))) as image:
                def sample(x, y):
                    return image.getpixel((int(x * image.width / 224), int(y * image.height / 224)))[:3]

                plain = sample(60, 60)
                assert sample(98, 80) == plain  # the old crosshair arm is gone
                for layer, xy in samples.items():
                    expected = colors[layer] if layer in layers else plain
                    actual = sample(*xy)
                    assert all(abs(a - b) <= 3 for a, b in zip(actual, expected)), (layer, actual, expected)

    assert_pixels(colors)
    # Use the keyboard to leave the mouse over the hover comparison through each change.
    for layer in colors:
        control = page.get_by_role("checkbox", name=layer, exact=True)
        expect(control).to_be_checked()
        control.press("Space")
        assert_pixels(colors.keys() - {layer})
        control.press("Space")
    # The master preserves choices; the red dot works with both outlines off.
    for layer in ("Nuclei outlines", "Cell outlines"):
        page.get_by_role("checkbox", name=layer, exact=True).press("Space")
    assert_pixels({"Nucleus center"})
    toggle.press("Space")
    assert_pixels(set())
    toggle.press("Space")
    assert_pixels({"Nucleus center"})
    expect(page.locator("#cell-id")).to_have_text(pinned["id"])
    page.close()
