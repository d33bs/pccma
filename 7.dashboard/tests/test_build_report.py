"""Tests for the static report's exact cell-to-crop join."""

import importlib.util
import hashlib
import json
import re
from pathlib import Path
from urllib.parse import unquote

import duckdb
from PIL import Image
import pandas as pd
import pytest

MODULE = Path(__file__).parents[1] / "build_report.py"


def builder():
    assert MODULE.is_file(), "The static dashboard exporter has not been implemented"
    spec = importlib.util.spec_from_file_location("build_report", MODULE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def tables():
    umap = pd.DataFrame([
        {"Metadata_Plate": "P1", "Metadata_Well": "C03", "Metadata_Site": 1,
         "Metadata_Nuclei_Location_Center_X": 12.1234567890123,
         "Metadata_Nuclei_Location_Center_Y": 24.5, "Metadata_cell_line": "DAOY",
         "Metadata_time_point": 24, "cancer_group": "Medulloblastoma",
         "tissue_site": "Central nervous system", "umap_1": 1.25, "umap_2": -2.5,
         "cluster": 2},
        {"Metadata_Plate": "P2", "Metadata_Well": "C03", "Metadata_Site": 1,
         "Metadata_Nuclei_Location_Center_X": 90.,
         "Metadata_Nuclei_Location_Center_Y": 90., "Metadata_cell_line": "OTHER",
         "Metadata_time_point": 48, "cancer_group": "Other", "tissue_site": "Other",
         "umap_1": 999., "umap_2": 999., "cluster": 1},
    ])
    index = umap.iloc[[0]].drop(columns=["umap_1", "umap_2", "cluster", "cancer_group", "tissue_site"]).copy()
    index["Metadata_ImageNumber"] = 7
    index["Metadata_Nuclei_Number_Object_Number"] = 3
    index["Metadata_Cells_Number_Object_Number"] = 2
    index["Metadata_Nucleocentric_Crop_Size"] = 224
    for channel in ["DNA", "ER", "RNA", "AGP", "Mito", "composite"]:
        column = channel if channel == "composite" else f"grayscale_{channel}"
        index[column] = f"crops/P1/DAOY/C03/f01/P1_C03_f01_nuc0003_cell0002_{channel}.jpg"
    return umap, index


def test_exact_join_scopes_plate_and_preserves_coordinates(tables):
    umap, index = tables
    report = builder().prepare_data(umap, index, plate="P1", run_id="pilot")
    assert report["summary"]["umap_cells"] == 1
    assert report["summary"]["excluded_umap_rows"] == 1
    assert report["summary"]["timepoints"] == [24]
    assert report["summary"]["segmentation_cells"] == 0
    point = report["points"][0]
    assert point["cx"] == 12.1234567890123
    assert point["id"] == "P1_C03_f01_nuc0003_cell0002"
    assert (point["x"], point["y"], point["line"], point["cluster"]) == (1.25, -2.5, "DAOY", 2)
    assert point["images"]["DNA"] == "assets/" + index.iloc[0].grayscale_DNA
    assert point["nucleus_outline"] is None


def test_segmentation_join_adds_nucleus_outline_only_for_ok_status(tables):
    umap, index = tables
    module = builder()
    segmentation = pd.DataFrame([{
        **{key: index.iloc[0][key] for key in module.OBJECT_KEY},
        module.SEGMENTATION_STATUS_COLUMN: "ok",
        module.SEGMENTATION_X_COLUMN: [10.0, 20.0, 20.0, 10.0, 10.0],
        module.SEGMENTATION_Y_COLUMN: [10.0, 10.0, 20.0, 20.0, 10.0],
    }])
    report = module.prepare_data(umap, index, plate="P1", run_id="pilot", segmentation=segmentation)
    assert report["summary"]["segmentation_cells"] == 1
    outline = report["points"][0]["nucleus_outline"]
    assert outline == {"x": [10.0, 20.0, 20.0, 10.0, 10.0], "y": [10.0, 10.0, 20.0, 20.0, 10.0]}

    segmentation.loc[0, module.SEGMENTATION_STATUS_COLUMN] = "not_closed_at_center"
    report = module.prepare_data(umap, index, plate="P1", run_id="pilot", segmentation=segmentation)
    assert report["summary"]["segmentation_cells"] == 0
    assert report["points"][0]["nucleus_outline"] is None


def test_segmentation_join_requires_full_coverage_of_crop_index(tables):
    umap, index = tables
    module = builder()
    segmentation = pd.DataFrame([{
        **{key: index.iloc[0][key] for key in module.OBJECT_KEY},
        module.SEGMENTATION_STATUS_COLUMN: "ok", module.SEGMENTATION_X_COLUMN: [0.0],
        module.SEGMENTATION_Y_COLUMN: [0.0],
    }])
    segmentation.loc[0, "Metadata_Well"] = "C04"  # now matches no crop-index row
    with pytest.raises(ValueError, match="segmentation-index row"):
        module.prepare_data(umap, index, plate="P1", run_id="pilot", segmentation=segmentation)


@pytest.mark.parametrize("problem", [
    "missing_column", "null_key", "duplicate_index", "duplicate_umap", "missing_match",
    "rounded_coordinate", "nonfinite", "line_mismatch", "time_mismatch", "empty_plate",
    "absolute_path", "traversal", "url_path", "backslash", "duplicate_object",
])
def test_invalid_join_inputs_fail_closed(tables, problem):
    umap, index = tables
    if problem == "missing_column":
        umap = umap.drop(columns="cancer_group")
    elif problem == "null_key":
        index.loc[0, "Metadata_Well"] = None
    elif problem == "duplicate_index":
        index = pd.concat([index, index], ignore_index=True)
    elif problem == "duplicate_umap":
        umap = pd.concat([umap, umap.iloc[[0]]], ignore_index=True)
    elif problem == "missing_match":
        index.loc[0, "Metadata_Well"] = "C04"
    elif problem == "rounded_coordinate":
        index.loc[0, "Metadata_Nuclei_Location_Center_X"] = 12.123456789
    elif problem == "nonfinite":
        umap.loc[0, "umap_1"] = float("inf")
    elif problem == "line_mismatch":
        index.loc[0, "Metadata_cell_line"] = "WRONG"
    elif problem == "time_mismatch":
        index.loc[0, "Metadata_time_point"] = 48
    elif problem == "empty_plate":
        umap = umap.iloc[[1]]
    elif problem == "duplicate_object":
        second = index.copy()
        second["Metadata_Nuclei_Location_Center_X"] = 91.
        index = pd.concat([index, second], ignore_index=True)
    else:
        index.loc[0, "composite"] = {
            "absolute_path": "/etc/passwd", "traversal": "crops/../../private.jpg",
            "url_path": "https://other.example/crop.jpg", "backslash": "crops\\\\private.jpg",
        }[problem]
    with pytest.raises(ValueError):
        builder().prepare_data(umap, index, plate="P1", run_id="pilot")


@pytest.fixture
def build_inputs(tables, tmp_path):
    umap, index = tables
    umap_path, index_path = tmp_path / "umap.parquet", tmp_path / "index.parquet"
    umap.to_parquet(umap_path)
    index.to_parquet(index_path)
    warehouse = tmp_path / "warehouse"
    for col in ["composite"] + [f"grayscale_{ch}" for ch in ["DNA", "ER", "RNA", "AGP", "Mito"]]:
        path = warehouse / index.iloc[0][col]
        path.parent.mkdir(parents=True, exist_ok=True)
        Image.new("RGB" if col == "composite" else "L", (224, 224), 80).save(path, "JPEG")
    web_dir = tmp_path / "web"
    web_dir.mkdir()
    (web_dir / "template.html").write_text(
        '<!doctype html><style>__REPORT_CSS__</style>'
        '<script type="application/json" id="report-data">__REPORT_DATA__</script>'
        '<script>__REPORT_JS__</script>')
    (web_dir / "style.css").write_text("body {color: white}")
    (web_dir / "app.js").write_text("console.log('fixture only');")
    return {"umap_path": umap_path, "index_path": index_path, "warehouse": warehouse,
            "output": tmp_path / "site", "plate": "P1", "run_id": "pilot", "web_dir": web_dir}


def test_export_bundles_original_bytes_and_records_provenance(build_inputs):
    payload = builder().build_report(**build_inputs)
    site = build_inputs["output"]
    assert (site / ".nojekyll").is_file()
    assert payload["images"]["status"] == "bundled"
    assert payload["images"]["files"] == 6
    html = (site / "index.html").read_text()
    embedded = json.loads(re.search(r'id="report-data">(.*?)</script>', html, re.S)[1])
    assert embedded == payload
    assert str(build_inputs["warehouse"]) not in html
    manifest = json.loads((site / "manifest.json").read_text())
    assert len(manifest["assets"]) == 6
    for entry in manifest["assets"]:
        copied = (site / entry["path"]).read_bytes()
        original = (build_inputs["warehouse"] / entry["path"].removeprefix("assets/")).read_bytes()
        assert copied == original
        assert hashlib.sha256(copied).hexdigest() == entry["sha256"]
    assert payload["sources"]["umap"]["sha256"] == hashlib.sha256(build_inputs["umap_path"].read_bytes()).hexdigest()


@pytest.mark.parametrize("problem", ["missing", "corrupt", "wrong_size", "wrong_mode", "symlink"])
def test_incomplete_or_invalid_warehouse_leaves_no_published_output(build_inputs, problem):
    index = pd.read_parquet(build_inputs["index_path"])
    path = build_inputs["warehouse"] / index.iloc[0].composite
    if problem == "missing":
        path.unlink()
    elif problem == "corrupt":
        path.write_bytes(b"not a jpeg")
    elif problem == "wrong_size":
        Image.new("RGB", (160, 160)).save(path, "JPEG")
    elif problem == "wrong_mode":
        Image.new("L", (224, 224)).save(path, "JPEG")
    elif problem == "symlink":
        outside = build_inputs["output"].parent / "outside.jpg"
        outside.write_bytes(path.read_bytes())
        path.unlink()
        path.symlink_to(outside)
    with pytest.raises((ValueError, OSError)):
        builder().build_report(**build_inputs)
    assert not build_inputs["output"].exists()
    assert not build_inputs["output"].with_name(".site.partial").exists()


def test_unavailable_warehouse_requires_explicit_diagnostic_opt_in(build_inputs):
    build_inputs["warehouse"] = None
    with pytest.raises(ValueError, match="Warehouse is unavailable"):
        builder().build_report(**build_inputs)
    payload = builder().build_report(**build_inputs, allow_missing_images=True)
    assert payload["images"]["status"] == "unavailable"
    assert payload["images"]["files"] == 0
    assert payload["catalog"]["status"] == "omitted"
    assert "diagnostic" in payload["catalog"]["reason"]
    assert payload["example_warehouse"]["status"] == "omitted"
    manifest = json.loads((build_inputs["output"] / "manifest.json").read_text())
    assert manifest["catalog"] == payload["catalog"]
    assert manifest["example_warehouse"] == payload["example_warehouse"]
    assert not (build_inputs["output"] / "data").exists()
    assert all(point["images"] == {} for point in payload["points"])
    assert not (build_inputs["output"] / "assets").exists()


def test_diagnostic_opt_in_does_not_hide_partial_warehouse(build_inputs):
    index = pd.read_parquet(build_inputs["index_path"])
    (build_inputs["warehouse"] / index.iloc[0].composite).unlink()
    with pytest.raises(ValueError, match="Missing or unsafe"):
        builder().build_report(**build_inputs, allow_missing_images=True)


def test_existing_output_is_never_overwritten(build_inputs):
    build_inputs["output"].mkdir()
    sentinel = build_inputs["output"] / "keep.txt"
    sentinel.write_text("keep me")
    with pytest.raises(ValueError, match="Refusing to replace"):
        builder().build_report(**build_inputs)
    assert sentinel.read_text() == "keep me"


def test_script_text_in_metadata_cannot_escape_json_element(build_inputs):
    text = '</script><script>window.injected=true</script> __REPORT_JS__ & < >'
    for name in ["umap_path", "index_path"]:
        frame = pd.read_parquet(build_inputs[name])
        frame.loc[0, "Metadata_cell_line"] = text
        frame.to_parquet(build_inputs[name])
    payload = builder().build_report(**build_inputs)
    html = (build_inputs["output"] / "index.html").read_text()
    assert text not in html
    assert 'window.injected=true</script>' not in html
    embedded = json.loads(re.search(r'id="report-data">(.*?)</script>', html, re.S)[1])
    assert embedded["points"][0]["line"] == text
    assert embedded == payload


def test_cli_builds_from_absolute_inputs_and_reports_missing_assets(build_inputs):
    import subprocess
    import sys

    command = [sys.executable, str(MODULE), "--umap", str(build_inputs["umap_path"]),
               "--crop-index", str(build_inputs["index_path"]), "--plate", "P1",
               "--run-id", "pilot", "--output", str(build_inputs["output"]),
               "--allow-missing-images", "--web-dir", str(build_inputs["web_dir"])]
    result = subprocess.run(command, cwd=build_inputs["output"].parent, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert (build_inputs["output"] / "index.html").exists()
    assert json.loads(result.stdout)["images"]["status"] == "unavailable"
    failed = subprocess.run(command, capture_output=True, text=True, timeout=30)
    assert failed.returncode != 0
    assert "Refusing to replace" in failed.stderr
    assert "Traceback" not in failed.stderr


def test_oversized_static_site_fails_before_publication(build_inputs, monkeypatch):
    module = builder()
    monkeypatch.setattr(module, "MAX_SITE_BYTES", 100, raising=False)
    with pytest.raises(ValueError, match="size budget"):
        module.build_report(**build_inputs)
    assert not build_inputs["output"].exists()


def test_native_catalog_contains_only_plotted_cells_and_complete_asset_links(build_inputs):
    module = builder()
    # A warehouse row with no plotted UMAP point must not be packaged, nor
    # should its deliberately absent JPEGs be needed to build the pilot.
    index = pd.read_parquet(build_inputs["index_path"])
    unplotted = index.copy()
    unplotted["Metadata_Nuclei_Location_Center_X"] = 900.0
    unplotted["Metadata_Nuclei_Number_Object_Number"] = 9
    unplotted["Metadata_Cells_Number_Object_Number"] = 8
    for column in module.PATH_COLUMNS.values():
        unplotted[column] = unplotted[column].str.replace("nuc0003_cell0002", "nuc0009_cell0008")
    pd.concat([index, unplotted], ignore_index=True).to_parquet(build_inputs["index_path"])
    payload = module.build_report(**build_inputs)
    site = build_inputs["output"]
    catalog = site / "data/pilot.duckdb"
    manifest = json.loads((site / "manifest.json").read_text())
    entry = manifest["catalog"]
    assert entry == payload["catalog"]
    assert entry["path"] == "data/pilot.duckdb"
    assert entry["bytes"] == catalog.stat().st_size > 0
    assert entry["sha256"] == hashlib.sha256(catalog.read_bytes()).hexdigest()
    assert entry["tables"] == {"cells": 1, "image_assets": 6, "report_metadata": 10}
    assert entry["path_base"] == "bundle_root"
    assert not catalog.with_suffix(".duckdb.wal").exists()
    assert str(build_inputs["warehouse"]).encode() not in catalog.read_bytes()
    assert str(build_inputs["umap_path"].parent).encode() not in catalog.read_bytes()
    with duckdb.connect(str(catalog), read_only=True) as connection:
        assert connection.execute("SHOW TABLES").fetchall() == [
            ("cells",), ("image_assets",), ("report_metadata",)]
        columns = dict(connection.execute("SELECT column_name, data_type FROM information_schema.columns WHERE table_name = 'cells'").fetchall())
        assert columns == {
            "cell_id": "VARCHAR", "plate": "VARCHAR", "run_id": "VARCHAR", "cell_line": "VARCHAR",
            "cancer_group": "VARCHAR", "tissue_site": "VARCHAR", "well": "VARCHAR", "site": "BIGINT",
            "image_number": "BIGINT", "cell_number": "BIGINT", "nucleus_number": "BIGINT",
            "time_point": "BIGINT", "cluster": "BIGINT", "umap_1": "DOUBLE", "umap_2": "DOUBLE",
            "center_x": "DOUBLE", "center_y": "DOUBLE", "crop_center_x": "DOUBLE", "crop_center_y": "DOUBLE",
            "mask_status": "VARCHAR",
        }
        assert connection.execute("SELECT * FROM cells").fetchall() == [(
            "P1_C03_f01_nuc0003_cell0002", "P1", "pilot", "DAOY", "Medulloblastoma",
            "Central nervous system", "C03", 1, 7, 2, 3, 24, 2,
            1.25, -2.5, 12.1234567890123, 24.5, None, None, None)]
        rows = connection.execute("SELECT cell_id, channel, path, bytes, sha256 FROM image_assets").fetchall()
        assert len(rows) == 6
        assert {row[1] for row in rows} == set(module.CHANNELS)
        for cell_id, channel, path, size, digest in rows:
            assert cell_id == payload["points"][0]["id"]
            assert path == unquote(payload["points"][0]["images"][channel])
            data = (site / path).read_bytes()
            assert len(data) == size
            assert hashlib.sha256(data).hexdigest() == digest
        assert connection.execute("SELECT count(*) FROM image_assets ANTI JOIN cells USING (cell_id)").fetchall() == [(0,)]
        metadata = {key: json.loads(value) for key, value in connection.execute("SELECT * FROM report_metadata").fetchall()}
        assert metadata["scope"] == "plotted_pilot_cells_only"
        assert metadata["summary"] == payload["summary"]
        assert metadata["summary"]["warehouse_cells"] == 2
        assert metadata["summary"]["umap_cells"] == 1
        assert metadata["sources"] == payload["sources"]
        assert metadata["path_base"] == "bundle_root"
        assert metadata["duckdb_version"] == duckdb.__version__ == "1.4.5"
        assert not connection.execute("SELECT 1 FROM information_schema.columns WHERE data_type = 'BLOB'").fetchall()
        with pytest.raises(duckdb.InvalidInputException, match="read-only"):
            connection.execute("DELETE FROM report_metadata").fetchall()


def test_catalog_paths_are_bundle_relative_not_url_escaped(build_inputs):
    index = pd.read_parquet(build_inputs["index_path"])
    for column in builder().PATH_COLUMNS.values():
        old = build_inputs["warehouse"] / index.loc[0, column]
        index.loc[0, column] = index.loc[0, column].replace("DAOY/", "DAOY #µ%/")
        new = build_inputs["warehouse"] / index.loc[0, column]
        new.parent.mkdir(parents=True, exist_ok=True)
        old.rename(new)
    index.to_parquet(build_inputs["index_path"])
    payload = builder().build_report(**build_inputs)
    assert "%20%23%C2%B5%25" in payload["points"][0]["images"]["DNA"]
    with duckdb.connect(str(build_inputs["output"] / payload["catalog"]["path"]), read_only=True) as connection:
        paths = connection.execute("SELECT path FROM image_assets").fetchall()
    assert all("DAOY #µ%/" in path for (path,) in paths)
    assert all((build_inputs["output"] / path).is_file() for (path,) in paths)


@pytest.mark.parametrize("statement", [
    "INSERT INTO image_assets SELECT 'missing-cell', channel, 'assets/crops/other.jpg', bytes, sha256 FROM image_assets LIMIT 1",
    "INSERT INTO image_assets SELECT * FROM image_assets LIMIT 1",
    "UPDATE cells SET umap_1 = 'NaN'::DOUBLE",
    "UPDATE image_assets SET sha256 = 'not-a-sha256'",
])
def test_catalog_native_constraints_are_enforced(build_inputs, statement):
    payload = builder().build_report(**build_inputs)
    with duckdb.connect(str(build_inputs["output"] / payload["catalog"]["path"])) as connection:
        with pytest.raises(duckdb.ConstraintException):
            connection.execute(statement).fetchall()


@pytest.mark.parametrize("corruption", [
    "UPDATE cells SET umap_1 = 42.0",
    "DELETE FROM image_assets WHERE channel = 'DNA'",
    "UPDATE image_assets SET bytes = bytes + 1 WHERE channel = 'DNA'",
    "UPDATE report_metadata SET value = '\"wrong\"' WHERE key = 'scope'",
])
def test_catalog_readonly_readback_rejects_persisted_corruption(build_inputs, monkeypatch, corruption):
    module = builder()
    native_connect = duckdb.connect
    reads = []

    def connect(database, **kwargs):
        if kwargs.get("read_only"):
            reads.append(database)
            with native_connect(database) as connection:
                connection.execute(corruption).fetchall()
        return native_connect(database, **kwargs)

    monkeypatch.setattr(module.duckdb, "connect", connect)
    with pytest.raises(ValueError, match="Catalog read-back"):
        module.build_report(**build_inputs)
    assert len(reads) == 1
    assert not build_inputs["output"].exists()
    assert not build_inputs["output"].with_name(".site.partial").exists()


def test_catalog_bytes_count_toward_entire_site_budget(build_inputs, monkeypatch):
    module = builder()
    payload = module.build_report(**build_inputs)
    site = build_inputs["output"]
    measured_bytes = sum(path.stat().st_size for path in site.rglob("*") if path.is_file())
    noncatalog_bytes = measured_bytes - payload["catalog"]["bytes"]
    assert measured_bytes < module.MAX_SITE_BYTES
    # This permits every HTML/JPEG/manifest byte, but not the DuckDB file.
    monkeypatch.setattr(module, "MAX_SITE_BYTES", noncatalog_bytes)
    build_inputs["output"] = site.with_name("too-large")
    with pytest.raises(ValueError, match="size budget"):
        module.build_report(**build_inputs)
    assert not build_inputs["output"].exists()
    assert not site.with_name(".too-large.partial").exists()




def test_select_example_cells_is_balanced_deterministic_and_prefers_full_masks():
    module = builder()
    points = [{"id": f"{line}-{n}", "line": line, "mask_status": status}
              for line in ("B", "A") for n, status in enumerate(["cells_only", "both", "both", "nuclei_only"])]
    points.append({"id": "C-0", "line": "C"})  # no mask information at all
    chosen = module.select_example_cells(points)
    assert [p["id"] for p in chosen] == ["A-1", "A-2", "B-1", "B-2", "C-0"]
    assert module.select_example_cells(list(reversed(points))) == chosen
    assert [p["id"] for p in module.select_example_cells(points, per_line=1)] == ["A-1", "B-1", "C-0"]


ROLES = {"images.image_crops": "image_crops", "images.cell_segmentations": "annotations",
         "embeddings.cells_umap_by_cancer_group": "embeddings",
         "profiles.cellprofiler_single_cell_normalized": "profiles",
         "profiles.morphem_single_cell_normalized": "profiles"}
CELL = "P1_C03_f01_nuc0003_cell0002"
BOX_COLUMNS = [f"Metadata_{c}_AreaShape_BoundingBox{b}_{a}" for c in ("Nuclei", "Cells")
               for b in ("Minimum", "Maximum") for a in ("X", "Y")]


def assert_warehouse_layout(root, expected):
    """Namespace/table folders, canonical names and roles in the Parquet's own metadata (no JSON file)."""
    import pyarrow.parquet as pq

    found = {}
    for path in sorted(root.glob("*/*/part-*.parquet")):
        metadata = {key.decode(): value.decode() for key, value in pq.read_schema(path).metadata.items()}
        namespace, table = path.parent.parent.name, path.parent.name
        assert metadata["table_name"] == f"{namespace}.{table}"  # <warehouse_root>/<namespace>/<table>/
        assert metadata["warehouse_spec_version"] == "0.1.0"
        assert set(metadata["join_keys"].split(",")) <= set(pq.read_schema(path).names)
        found[metadata["table_name"]] = metadata["role"]
    assert found == {name: ROLES[name] for name in expected}
    return found


def object_key(**changes):
    return {"Metadata_Plate": "P1", "Metadata_Well": "C03", "Metadata_Site": 1, "Metadata_ImageNumber": 7,
            "Metadata_Nuclei_Number_Object_Number": 3, "Metadata_Cells_Number_Object_Number": 2, **changes}


@pytest.fixture
def plate_profiles(tmp_path):
    """Whole-plate-style profiles: extra cells, another plate, and private Image_* columns."""
    rows = [object_key(Metadata_Nuclei_Number_Object_Number=9, Metadata_Cells_Number_Object_Number=8),
            object_key(), object_key(Metadata_Plate="OTHER"), object_key(Metadata_ImageNumber=8)]
    cellprofiler = pd.DataFrame(rows).assign(
        Metadata_cell_line="DAOY", Nuclei_AreaShape_Area=[1.5, 2.5, 3.5, 4.5], Cells_AreaShape_Area=[5., 6., 7., 8.],
        Image_FileName_OrigDNA="secret.tiff", Image_PathName_OrigDNA="/private/lab/share/plate")
    morphem = pd.DataFrame(rows).assign(
        Metadata_cell_line="DAOY", Nucleocentric_MorphEm_Feature0_DNA=[.1, .2, .3, .4],
        Nucleocentric_MorphEm_Feature1_DNA=[1., 2., 3., 4.], Image_PathName_OrigDNA="/private/lab/share/plate",
        **{name: [10 + n, 11 + n, 12 + n, 13 + n] for n, name in enumerate(BOX_COLUMNS)})
    paths = {"cellprofiler": tmp_path / "BR_sc_normalized.parquet", "morphem": tmp_path / "BR_morphem_sc_normalized.parquet"}
    cellprofiler.to_parquet(paths["cellprofiler"], index=False)
    morphem.to_parquet(paths["morphem"], index=False)
    return paths


@pytest.fixture
def example_profiles(plate_profiles, tmp_path):
    """The packaged form: only the sample cells' rows, Image_* columns gone, source named in metadata."""
    import pyarrow.parquet as pq

    module = builder()
    points = [{"well": "C03", "site": 1, "image": 7, "nucleus": 3, "cell": 2}]
    packaged = {}
    for name, source in plate_profiles.items():
        table = module.example_profile_rows(source, points, "P1")
        packaged[name] = tmp_path / f"example_{name}.parquet"
        pq.write_table(table.replace_schema_metadata({"source_file": source.name, "source_sha256": "ab" * 32}),
                       packaged[name])
    return packaged


def test_example_profile_rows_reads_only_the_sample_cells_without_image_columns(plate_profiles):
    import pyarrow.parquet as pq

    module = builder()
    points = [{"well": "C03", "site": 1, "image": 7, "nucleus": 3, "cell": 2}]
    table = module.example_profile_rows(plate_profiles["cellprofiler"], points, "P1")
    assert table.num_rows == 1
    assert table["Nuclei_AreaShape_Area"].to_pylist() == [2.5]  # not the unplotted, other-plate or other-image rows
    assert not [name for name in table.column_names if name.startswith("Image_")]
    assert {"Metadata_cell_line", "Cells_AreaShape_Area"} <= set(table.column_names)
    with pytest.raises(ValueError, match="exactly one profile row"):
        module.example_profile_rows(plate_profiles["cellprofiler"], points + [dict(points[0], cell=99)], "P1")
    duplicated = plate_profiles["cellprofiler"].with_name("dup.parquet")
    frame = pd.read_parquet(plate_profiles["cellprofiler"])
    pd.concat([frame, frame.iloc[[1]]]).to_parquet(duplicated, index=False)
    with pytest.raises(ValueError, match="exactly one profile row"):
        module.example_profile_rows(duplicated, points, "P1")
    assert pq.read_schema(plate_profiles["cellprofiler"]).names != table.column_names


def test_example_warehouse_zip_has_spec_layout_with_jpegs_inside_parquet_and_no_json(
        build_inputs, tmp_path, monkeypatch):
    import zipfile

    import pyarrow.parquet as pq

    index = pd.read_parquet(build_inputs["index_path"])
    index["Source_TIFF_path"] = "/private/lab/share/plate.tiff"  # must never reach the download
    index.to_parquet(build_inputs["index_path"])
    payload = builder().build_report(**build_inputs)
    site = build_inputs["output"]
    entry = payload["example_warehouse"]
    manifest = json.loads((site / "manifest.json").read_text())
    assert manifest["example_warehouse"] == entry
    archive = site / entry["path"]
    assert entry["path"] == "data/pccma-example-warehouse.zip"
    assert entry["bytes"] == archive.stat().st_size > 0
    assert entry["sha256"] == hashlib.sha256(archive.read_bytes()).hexdigest()
    assert (entry["cells"], entry["cell_lines"], entry["images"], entry["tables"], entry["profiles"]) == (
        1, 1, 6, 3, False)
    with zipfile.ZipFile(archive) as zipped:
        assert zipped.testzip() is None
        names = zipped.namelist()
        assert not [name for name in names if name.endswith((".jpg", ".jpeg", ".json"))], "no loose JPEGs or JSON"
        zipped.extractall(tmp_path / "unzipped")
    root = tmp_path / "unzipped/pccma-example-warehouse"
    assert sorted(str(path.relative_to(root)) for path in root.rglob("*") if path.is_file()) == [
        "README.md", "embeddings/cells_umap_by_cancer_group/part-0000.parquet",
        "images/cell_segmentations/part-0000.parquet", "images/image_crops/part-0000.parquet"]
    assert_warehouse_layout(root, ["images.image_crops", "images.cell_segmentations",
                                   "embeddings.cells_umap_by_cancer_group"])
    # The stored image bytes are exactly the bytes the page serves.
    crops = pq.read_table(root / "images/image_crops/part-0000.parquet").to_pylist()
    assert len(crops) == 1
    row = crops[0]
    assert row["object_id"] == CELL and row["image_id"] == "P1_C03_f01"
    assert row["dataset_id"] == "pilot" and row["image_codec"] == "jpeg" and row["crop_size"] == 224
    assert row["Metadata_Nuclei_Location_Center_X"] == 12.1234567890123
    assert not {"segmentation_jpeg", "mask_status"} & set(row), "segmentations have their own table"
    for channel in ["composite", "DNA", "ER", "RNA", "AGP", "Mito"]:
        served = (site / "assets/crops/P1/DAOY/C03/f01" / f"P1_C03_f01_nuc0003_cell0002_{channel}.jpg").read_bytes()
        assert row[f"{channel}_jpeg"] == served
    segmentation = pq.read_table(root / "images/cell_segmentations/part-0000.parquet").to_pylist()
    assert [(r["object_id"], r["mask_status"], r["segmentation_jpeg"]) for r in segmentation] == [(CELL, None, None)]
    assert all(r[name] is None for r in segmentation for name in BOX_COLUMNS), "no profiles, so no boxes"
    umap = pq.read_table(root / "embeddings/cells_umap_by_cancer_group/part-0000.parquet").to_pylist()
    assert [(r["object_id"], r["umap_1"], r["umap_2"], r["cancer_group"]) for r in umap] == [
        (CELL, 1.25, -2.5, "Medulloblastoma")]
    everything = b"".join(path.read_bytes() for path in root.rglob("*") if path.is_file())
    for private in (b"/private/lab/share", str(tmp_path).encode(), b"Source_TIFF_path"):
        assert private not in everything
    # Every Python snippet in the README must run against the extracted folder.
    readme = (root / "README.md").read_text()
    assert "without profile inputs" in readme
    snippets = re.findall(r"```python\n(.*?)```", readme, re.S)
    assert len(snippets) == 2
    monkeypatch.chdir(root)
    namespace = {}
    exec(snippets[0].replace(".show()", ".fetchall()").replace("duckdb.sql(", "result = duckdb.sql(", 1), namespace)
    exec(snippets[1], {})
    assert namespace["result"] == [(CELL, "DAOY", None, len(row["DNA_jpeg"]), "Medulloblastoma", 1.25, -2.5)]


def test_example_warehouse_adds_profiles_and_cellprofiler_boxes_for_exactly_the_sample_cells(
        build_inputs, example_profiles, plate_profiles, tmp_path, monkeypatch):
    import zipfile

    import pyarrow.parquet as pq

    payload = builder().build_report(**build_inputs, example_profiles=example_profiles)
    site = build_inputs["output"]
    entry = payload["example_warehouse"]
    assert (entry["tables"], entry["profiles"], entry["files"]) == (5, True, 6)
    assert payload["sources"]["cellprofiler_profiles"]["name"] == "example_cellprofiler.parquet"
    assert json.loads((site / "manifest.json").read_text())["sources"] == payload["sources"]
    with zipfile.ZipFile(site / entry["path"]) as zipped:
        assert not [name for name in zipped.namelist() if name.endswith(".json")]
        zipped.extractall(tmp_path / "unzipped")
    root = tmp_path / "unzipped/pccma-example-warehouse"
    assert_warehouse_layout(root, list(ROLES))
    cellprofiler = pq.read_table(root / "profiles/cellprofiler_single_cell_normalized/part-0000.parquet")
    morphem = pq.read_table(root / "profiles/morphem_single_cell_normalized/part-0000.parquet")
    assert cellprofiler.column_names[:3] == ["dataset_id", "image_id", "object_id"]
    assert cellprofiler.to_pylist()[0]["object_id"] == CELL and cellprofiler.num_rows == 1
    assert cellprofiler["Nuclei_AreaShape_Area"].to_pylist() == [2.5]  # its own row, normalized values untouched
    assert morphem["Nucleocentric_MorphEm_Feature1_DNA"].to_pylist() == [2.]
    assert not [name for table in (cellprofiler, morphem) for name in table.column_names if name.startswith("Image_")]
    metadata = pq.read_schema(root / "profiles/cellprofiler_single_cell_normalized/part-0000.parquet").metadata
    assert metadata[b"source_file"] == b"BR_sc_normalized.parquet" and metadata[b"source_sha256"] == b"ab" * 32
    # CellProfiler's bounding boxes come from the profile and land in the segmentation table.
    segmentation = pq.read_table(root / "images/cell_segmentations/part-0000.parquet").to_pylist()[0]
    assert [segmentation[name] for name in BOX_COLUMNS] == [11 + n for n in range(len(BOX_COLUMNS))]
    everything = b"".join(path.read_bytes() for path in root.rglob("*") if path.is_file())
    assert b"/private/lab/share" not in everything and b"secret.tiff" not in everything
    readme = (root / "README.md").read_text()
    assert "without profile inputs" not in readme and "profiles/morphem_single_cell_normalized" in readme
    snippets = re.findall(r"```python\n(.*?)```", readme, re.S)
    assert len(snippets) == 3
    monkeypatch.chdir(root)
    namespace = {}
    exec(snippets[2].replace(".show()", ".fetchall()").replace("duckdb.sql(", "result = duckdb.sql(", 1), namespace)
    assert namespace["result"] == [(CELL, 2.5, 0.2)]  # the README names the first CellProfiler and MorphEm columns


def test_example_warehouse_rejects_profiles_that_do_not_match_the_sample(build_inputs, example_profiles):
    other = pd.read_parquet(example_profiles["morphem"])
    other["Metadata_Cells_Number_Object_Number"] = 99
    other.to_parquet(example_profiles["morphem"], index=False)
    with pytest.raises(ValueError, match="exactly one profile row"):
        builder().build_report(**build_inputs, example_profiles=example_profiles)
    assert not build_inputs["output"].exists()
    with pytest.raises(ValueError, match="both a CellProfiler and a MorphEm"):
        builder().build_report(**build_inputs, example_profiles={"cellprofiler": example_profiles["cellprofiler"]})


def test_example_warehouse_over_budget_fails_before_publication(build_inputs, monkeypatch):
    module = builder()
    monkeypatch.setattr(module, "EXAMPLE_MAX_BYTES", 10)
    with pytest.raises(ValueError, match="byte budget"):
        module.build_report(**build_inputs)
    assert not build_inputs["output"].exists()
