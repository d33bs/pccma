#!/usr/bin/env python3
"""Export existing single-cell UMAPs and their exact crop-index matches to a static page."""

from pathlib import Path, PurePosixPath
from urllib.parse import quote, unquote
import argparse
import base64
import hashlib
import io
import json
import math
import re
import shutil

import duckdb
import pandas as pd
from PIL import Image
from pyarrow.parquet import ParquetFile

# Leave headroom below a 1 GB published-site budget; never silently ship an oversized bundle.
MAX_SITE_BYTES = 950_000_000

POSITION_KEY = [
    "Metadata_Plate", "Metadata_Well", "Metadata_Site",
    "Metadata_Nuclei_Location_Center_X", "Metadata_Nuclei_Location_Center_Y",
]
OBJECT_KEY = POSITION_KEY[:3] + [
    "Metadata_ImageNumber", "Metadata_Nuclei_Number_Object_Number",
    "Metadata_Cells_Number_Object_Number",
]
CHANNELS = ["composite", "DNA", "ER", "RNA", "AGP", "Mito"]
PATH_COLUMNS = {ch: ch if ch == "composite" else f"grayscale_{ch}" for ch in CHANNELS}
# The legacy pinned archive is still readable; only mask JPEGs are drawn by the dashboard.
SEGMENTATION_STATUS_COLUMN = "Nuclei_Segmentation_Boundary_Status"
SEGMENTATION_X_COLUMN = "Nuclei_Segmentation_Boundary_X"
SEGMENTATION_Y_COLUMN = "Nuclei_Segmentation_Boundary_Y"
SEGMENTATION_OK_STATUS = "ok"
MASK_CHANNEL = "segmentation"
MASK_COLUMNS = ["mask_status", "crop_center_x", "crop_center_y", "segmentation_jpeg"]
MASK_STATUSES = {"both", "cells_only", "nuclei_only", "missing_source"}


def segmentation_columns(names):
    """Project the applicable schema without decoding legacy GeoArrow polygons."""
    if set(MASK_COLUMNS).intersection(names):
        return OBJECT_KEY + MASK_COLUMNS
    return OBJECT_KEY + [SEGMENTATION_STATUS_COLUMN, SEGMENTATION_X_COLUMN, SEGMENTATION_Y_COLUMN]


def segmentation_file_columns(path):
    return segmentation_columns(ParquetFile(path).schema.names)


def read_segmentation(path):
    return pd.read_parquet(path, columns=segmentation_file_columns(path))


def require_table(frame, columns, label, *, unique=None):
    """Reject absent/null fields and ambiguous keys before attempting a join."""
    missing = set(columns) - set(frame.columns)
    if missing:
        raise ValueError(f"{label}: missing columns: {sorted(missing)}")
    if frame[columns].isna().any().any():
        raise ValueError(f"{label}: null required values")
    if unique and frame.duplicated(unique).any():
        raise ValueError(f"{label}: duplicate keys")


def relative_crop_path(value):
    """Accept only unchanged relative JPEG paths beneath the warehouse's crop tree."""
    if not isinstance(value, str):
        raise ValueError("Crop path must be a string")
    path = PurePosixPath(value)
    if (path.is_absolute() or not path.parts or path.parts[0] != "crops"
            or any(part in ("..", ".") for part in value.split("/"))
            or "\\" in value or ":" in value or path.as_posix() != value
            or path.suffix.lower() != ".jpg"):
        raise ValueError(f"Invalid relative crop path: {value}")
    return path


def prepare_data(umap, index, *, plate, run_id, segmentation=None):
    """Join exact nucleus positions, then retain the index's complete object identity.

    The analysis table does not retain object numbers. Plate/well/site plus the
    unrounded nucleus X/Y is its available key; require uniqueness on both sides.
    When supplied, the segmentation index must match every plotted object by
    its full key. A missing source TIFF is recorded without removing the cell.
    Older polygon indices are readable for compatibility but not displayed.
    """
    require_table(umap, ["Metadata_Plate"], "UMAP")
    require_table(index, ["Metadata_Plate"], "Crop index")
    selected = umap.loc[umap.Metadata_Plate.eq(plate)].copy()
    crops = index.loc[index.Metadata_Plate.eq(plate)].copy()
    if selected.empty or crops.empty:
        raise ValueError(f"No UMAP cells or crop-index cells for plate {plate}")
    metadata = ["Metadata_cell_line", "Metadata_time_point"]
    umap_required = POSITION_KEY + metadata + ["cancer_group", "tissue_site", "umap_1", "umap_2", "cluster"]
    crop_required = list(dict.fromkeys(POSITION_KEY + OBJECT_KEY + metadata +
                                      list(PATH_COLUMNS.values()) + ["Metadata_Nucleocentric_Crop_Size"]))
    require_table(selected, umap_required, "UMAP", unique=POSITION_KEY)
    require_table(crops, crop_required, "Crop index", unique=OBJECT_KEY)
    require_table(crops, POSITION_KEY, "Crop positions", unique=POSITION_KEY)
    for frame, columns in [(selected, POSITION_KEY[3:] + ["umap_1", "umap_2"]),
                           (crops, POSITION_KEY[3:])]:
        if not all(math.isfinite(float(value)) for col in columns for value in frame[col]):
            raise ValueError("Non-finite coordinates")
    for frame, columns in [(selected, ["Metadata_Site", "Metadata_time_point", "cluster"]),
                           (crops, OBJECT_KEY[2:] + ["Metadata_time_point", "Metadata_Nucleocentric_Crop_Size"])]:
        for col in columns:
            if not all(float(v).is_integer() and float(v) > 0 for v in frame[col]):
                raise ValueError(f"Expected positive integral values: {col}")
    if crops.Metadata_Nucleocentric_Crop_Size.nunique() != 1:
        raise ValueError("Mixed crop dimensions in selected plate")
    for col in PATH_COLUMNS.values():
        for value in crops[col]:
            relative_crop_path(value)
        if crops[col].duplicated().any():
            raise ValueError(f"Reused crop paths: {col}")
    joined = selected.merge(crops[crop_required], on=POSITION_KEY, how="left",
                            validate="one_to_one", suffixes=("", "_index"), indicator=True)
    if not joined["_merge"].eq("both").all():
        raise ValueError("UMAP cells without an exact crop-index match")
    for col in metadata:
        if not joined[col].eq(joined[col + "_index"]).all():
            raise ValueError(f"UMAP and crop metadata disagree: {col}")
    has_mask_index = False
    if segmentation is not None:
        merge_columns = segmentation_columns(segmentation.columns)
        has_mask_index = "mask_status" in merge_columns
        segmentation_required = [col for col in merge_columns if col != "segmentation_jpeg"
                                 and col not in (SEGMENTATION_X_COLUMN, SEGMENTATION_Y_COLUMN)]
        require_table(segmentation, segmentation_required, "Segmentation index", unique=OBJECT_KEY)
        joined = joined.merge(segmentation[merge_columns], on=OBJECT_KEY, how="left",
                              validate="one_to_one", indicator="_seg_merge")
        if not joined["_seg_merge"].eq("both").all():
            raise ValueError("Crop-index cell without a matching segmentation-index row")
    points = []
    for row in joined.to_dict("records"):
        identifier = (f"{plate}_{row['Metadata_Well']}_f{int(row['Metadata_Site']):02d}"
                      f"_nuc{int(row['Metadata_Nuclei_Number_Object_Number']):04d}"
                      f"_cell{int(row['Metadata_Cells_Number_Object_Number']):04d}")
        nucleus_outline = None
        if segmentation is not None and not has_mask_index and row[SEGMENTATION_STATUS_COLUMN] == SEGMENTATION_OK_STATUS:
            x, y = row[SEGMENTATION_X_COLUMN], row[SEGMENTATION_Y_COLUMN]
            nucleus_outline = {"x": [float(v) for v in x], "y": [float(v) for v in y]}
        images = {ch: "assets/" + quote(row[col], safe="/") for ch, col in PATH_COLUMNS.items()}
        mask = {}
        if has_mask_index:
            status = row["mask_status"]
            x, y = float(row["crop_center_x"]), float(row["crop_center_y"])
            size = row["Metadata_Nucleocentric_Crop_Size"]
            path = row["segmentation_jpeg"]
            if (status not in MASK_STATUSES or not (0 <= x < size and 0 <= y < size)
                    or (status == "missing_source") != bool(pd.isna(path))):
                raise ValueError(f"Invalid mask data for {identifier}")
            mask = {"mask_status": status, "crop_center_x": x, "crop_center_y": y}
            if status != "missing_source":
                images[MASK_CHANNEL] = "assets/" + quote(relative_crop_path(path).as_posix(), safe="/")
        points.append({
            "id": identifier, "line": row["Metadata_cell_line"], "group": row["cancer_group"],
            "tissue": row["tissue_site"], "well": row["Metadata_Well"],
            "site": int(row["Metadata_Site"]), "cell": int(row["Metadata_Cells_Number_Object_Number"]),
            "image": int(row["Metadata_ImageNumber"]),
            "nucleus": int(row["Metadata_Nuclei_Number_Object_Number"]),
            "time": int(row["Metadata_time_point"]), "cluster": int(row["cluster"]),
            "x": row["umap_1"], "y": row["umap_2"],
            "cx": row[POSITION_KEY[3]], "cy": row[POSITION_KEY[4]],
            "images": images,
            "nucleus_outline": nucleus_outline,
            **mask,
        })
    mask_count = sum(MASK_CHANNEL in point["images"] for point in points)
    return {
        "schema_version": 1, "plate": plate, "run_id": run_id,
        "summary": {"warehouse_cells": len(crops), "umap_cells": len(points),
                    "excluded_umap_rows": len(umap) - len(selected),
                    "cell_lines": selected.Metadata_cell_line.nunique(),
                    "cancer_groups": selected.cancer_group.nunique(),
                    "crop_size": int(crops.Metadata_Nucleocentric_Crop_Size.iloc[0]),
                    "timepoints": sorted({int(value) for value in selected.Metadata_time_point}),
                    "segmentation_cells": mask_count if has_mask_index else
                    sum(1 for point in points if point["nucleus_outline"]),
                    "mask_cells": mask_count},
        "sources": {"qc": "Inherited published post-QC membership; QC not recalculated."},
        "images": {"status": "bundled", "message": "Original warehouse JPEGs.",
                   "channels": CHANNELS + ([MASK_CHANNEL] if mask_count else [])},
        "points": points,
    }


def sha256(path):
    """Hash a source file without retaining its local/private absolute path."""
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def build_catalog(bundle, payload, assets):
    """Write a self-contained native DuckDB catalog for exactly the plotted cells.

    JPEGs stay separate; image_assets.path is an unescaped POSIX filesystem path
    relative to the bundle root (NOT relative to data/). report_metadata values
    are JSON, with source basenames/checksums but no input directory paths.
    Diagnostic coordinate-only reports deliberately do not call this function.
    """
    points = payload["points"]
    if (payload["images"]["status"] != "bundled" or not points
            or len(points) != payload["summary"]["umap_cells"]):
        raise ValueError("Catalog requires a complete plotted-cell bundle")
    by_path = {asset["path"]: asset for asset in assets}
    expected_assets = len(points) * len(CHANNELS) + payload["summary"]["mask_cells"]
    if len(by_path) != len(assets) or len(assets) != expected_assets:
        raise ValueError("Catalog asset count or uniqueness mismatch")
    cell_columns = ["cell_id", "plate", "run_id", "cell_line", "cancer_group", "tissue_site",
                    "well", "site", "image_number", "cell_number", "nucleus_number",
                    "time_point", "cluster", "umap_1", "umap_2", "center_x", "center_y",
                    "crop_center_x", "crop_center_y", "mask_status"]
    cells, images = [], []
    for point in points:
        expected_channels = set(CHANNELS)
        if point.get("mask_status") in MASK_STATUSES - {"missing_source"}:
            expected_channels.add(MASK_CHANNEL)
        if set(point["images"]) != expected_channels:
            raise ValueError("Catalog cell is missing expected channels")
        cells.append((point["id"], payload["plate"], payload["run_id"], point["line"],
                      point["group"], point["tissue"], point["well"], point["site"],
                      point["image"], point["cell"], point["nucleus"], point["time"],
                      point["cluster"], point["x"], point["y"], point["cx"], point["cy"],
                      point.get("crop_center_x"), point.get("crop_center_y"), point.get("mask_status")))
        for channel, url in point["images"].items():
            path = unquote(url)
            relative_crop_path(path.removeprefix("assets/"))
            asset = by_path.get(path)
            if (not path.startswith("assets/") or asset is None
                    or not isinstance(asset["bytes"], int) or asset["bytes"] <= 0
                    or not re.fullmatch(r"[0-9a-f]{64}", asset["sha256"])):
                raise ValueError("Catalog asset path, size or checksum mismatch")
            images.append((point["id"], channel, path, asset["bytes"], asset["sha256"]))
    if {row[2] for row in images} != set(by_path):
        raise ValueError("Catalog includes assets outside the plotted cells")
    metadata = {
        "schema_version": 2, "scope": "plotted_pilot_cells_only",
        "plate": payload["plate"], "run_id": payload["run_id"],
        "summary": payload["summary"], "sources": payload["sources"],
        "channels": payload["images"]["channels"], "images": payload["images"],
        "path_base": "bundle_root", "duckdb_version": duckdb.__version__,
    }
    metadata_rows = [(key, json.dumps(value, sort_keys=True, allow_nan=False))
                     for key, value in metadata.items()]
    path = Path(bundle) / "data" / "pilot.duckdb"
    path.parent.mkdir()
    # Explicit schemas/constraints, not inferred float32 or blob-backed images.
    with duckdb.connect(str(path)) as connection:
        connection.execute("""
            CREATE TABLE cells (
                cell_id VARCHAR PRIMARY KEY, plate VARCHAR NOT NULL, run_id VARCHAR NOT NULL,
                cell_line VARCHAR NOT NULL, cancer_group VARCHAR NOT NULL, tissue_site VARCHAR NOT NULL,
                well VARCHAR NOT NULL, site BIGINT NOT NULL CHECK (site > 0),
                image_number BIGINT NOT NULL CHECK (image_number > 0),
                cell_number BIGINT NOT NULL CHECK (cell_number > 0),
                nucleus_number BIGINT NOT NULL CHECK (nucleus_number > 0),
                time_point BIGINT NOT NULL CHECK (time_point > 0),
                cluster BIGINT NOT NULL CHECK (cluster > 0),
                umap_1 DOUBLE NOT NULL CHECK (isfinite(umap_1)),
                umap_2 DOUBLE NOT NULL CHECK (isfinite(umap_2)),
                center_x DOUBLE NOT NULL CHECK (isfinite(center_x)),
                center_y DOUBLE NOT NULL CHECK (isfinite(center_y)),
                crop_center_x DOUBLE CHECK (isfinite(crop_center_x) AND crop_center_x >= 0),
                crop_center_y DOUBLE CHECK (isfinite(crop_center_y) AND crop_center_y >= 0),
                mask_status VARCHAR CHECK (mask_status IN ('both', 'cells_only', 'nuclei_only', 'missing_source'))
            )
        """).fetchall()
        connection.execute("""
            CREATE TABLE image_assets (
                cell_id VARCHAR NOT NULL REFERENCES cells(cell_id),
                channel VARCHAR NOT NULL CHECK (channel IN ('composite', 'DNA', 'ER', 'RNA', 'AGP', 'Mito', 'segmentation')),
                path VARCHAR NOT NULL UNIQUE, bytes BIGINT NOT NULL CHECK (bytes > 0),
                sha256 VARCHAR NOT NULL CHECK (regexp_full_match(sha256, '[0-9a-f]{64}')),
                PRIMARY KEY (cell_id, channel)
            )
        """).fetchall()
        connection.execute("CREATE TABLE report_metadata (key VARCHAR PRIMARY KEY, value JSON NOT NULL)").fetchall()
        for name, columns, rows in [
            ("cells", cell_columns, cells),
            ("image_assets", ["cell_id", "channel", "path", "bytes", "sha256"], images),
            ("report_metadata", ["key", "value"], metadata_rows),
        ]:
            connection.register("catalog_input", pd.DataFrame(rows, columns=columns))
            connection.execute(f"INSERT INTO {name} SELECT * FROM catalog_input").fetchall()
            connection.unregister("catalog_input")
        connection.execute("CHECKPOINT").fetchall()
    # Reopen the persisted artifact read-only, comparing full values as well as
    # counts and FK coverage. A successful INSERT alone is not verification.
    with duckdb.connect(str(path), read_only=True) as connection:
        counts = {name: connection.execute(f"SELECT count(*) FROM {name}").fetchall()[0][0]
                  for name in ("cells", "image_assets", "report_metadata")}
        if counts != {"cells": len(cells), "image_assets": len(images), "report_metadata": len(metadata_rows)}:
            raise ValueError("Catalog read-back row count mismatch")
        if connection.execute("SELECT * FROM cells ORDER BY cell_id").fetchall() != sorted(cells):
            raise ValueError("Catalog read-back cell values differ")
        if connection.execute("SELECT * FROM image_assets ORDER BY cell_id, channel").fetchall() != sorted(images):
            raise ValueError("Catalog read-back image values differ")
        actual_metadata = {key: json.loads(value) for key, value in
                           connection.execute("SELECT * FROM report_metadata").fetchall()}
        if actual_metadata != metadata:
            raise ValueError("Catalog read-back provenance differs")
        orphans = connection.execute("""
            SELECT count(*) FROM image_assets a LEFT JOIN cells c USING (cell_id)
            WHERE c.cell_id IS NULL
        """).fetchall()[0][0]
        incomplete = connection.execute("""
            SELECT c.cell_id FROM cells c LEFT JOIN image_assets a USING (cell_id)
            GROUP BY c.cell_id HAVING count(*) FILTER (WHERE a.channel <> 'segmentation') <> ?
        """, [len(CHANNELS)]).fetchall()
        if orphans or incomplete:
            raise ValueError("Catalog read-back referential integrity mismatch")
    if Path(str(path) + ".wal").exists():
        raise ValueError("Catalog is not self-contained: unexpected write-ahead log")
    return {"status": "bundled", "path": path.relative_to(bundle).as_posix(),
            "bytes": path.stat().st_size, "sha256": sha256(path), "tables": counts,
            "schema_version": 1, "path_base": "bundle_root"}


def build_report(*, umap_path, index_path, warehouse, output, plate, run_id,
                 allow_missing_images=False, web_dir=None, segmentation_index_path=None):
    """Build a new immutable static output with byte-identical, validated warehouse JPGs.

    A diagnostic coordinate-only build requires explicit opt-in and has no image
    URLs. A partial or corrupt image set never silently becomes a complete report.
    """
    output = Path(output)
    staging = output.with_name(f".{output.name}.partial")
    if output.exists() or output.is_symlink() or staging.exists():
        raise ValueError(f"Refusing to replace existing output/staging: {output}")
    umap_path, index_path = Path(umap_path), Path(index_path)
    segmentation = None
    if segmentation_index_path is not None:
        segmentation_index_path = Path(segmentation_index_path)
        segmentation = read_segmentation(segmentation_index_path)
        segmentation = segmentation.loc[segmentation.Metadata_Plate.eq(plate)]
    payload = prepare_data(pd.read_parquet(umap_path), pd.read_parquet(index_path),
                           plate=plate, run_id=run_id, segmentation=segmentation)
    for label, path in [("umap", umap_path), ("crop_index", index_path)]:
        payload["sources"][label] = {"name": path.name, "sha256": sha256(path)}
    if segmentation_index_path is not None:
        payload["sources"]["segmentation_index"] = {
            "name": segmentation_index_path.name, "sha256": sha256(segmentation_index_path)}
    warehouse = Path(warehouse) if warehouse is not None else None
    available = warehouse is not None and warehouse.is_dir()
    if not available and not allow_missing_images:
        raise ValueError("Warehouse is unavailable; supply --warehouse with the extracted JPEG tree")
    if not available:
        payload["images"].update(status="unavailable", message=
            "Coordinate-only preview: warehouse JPEGs are not bundled. Cell crop previews are unavailable.")
        for point in payload["points"]:
            point["images"] = {}
    assets = []
    output.parent.mkdir(parents=True, exist_ok=True)
    staging.mkdir()
    try:
        seen = set()
        for point in payload["points"]:
            for channel, url in point["images"].items():
                relative = relative_crop_path(unquote(url.removeprefix("assets/")))
                if str(relative) in seen:
                    raise ValueError(f"Reused image path: {relative}")
                seen.add(str(relative))
                source = warehouse / relative
                if (source.is_symlink() or not source.resolve().is_relative_to(warehouse.resolve())
                        or not source.is_file()):
                    raise ValueError(f"Missing or unsafe warehouse image: {relative}")
                data = source.read_bytes()
                with Image.open(io.BytesIO(data)) as image:
                    image.load()
                    expected_mode = "RGB" if channel in {"composite", MASK_CHANNEL} else "L"
                    size = payload["summary"]["crop_size"]
                    if image.format != "JPEG" or image.mode != expected_mode or image.size != (size, size):
                        raise ValueError(f"Wrong JPEG geometry/mode: {relative}")
                target = staging / "assets" / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(data)
                digest = hashlib.sha256(data).hexdigest()
                if sha256(target) != digest:
                    raise ValueError(f"Copied image checksum mismatch: {relative}")
                assets.append({"path": f"assets/{relative}", "sha256": digest, "bytes": len(data)})
        payload["images"]["files"] = len(assets)
        payload["images"]["bytes"] = sum(asset["bytes"] for asset in assets)
        payload["catalog"] = (build_catalog(staging, payload, assets) if available else {
            "status": "omitted", "reason": "Coordinate-only diagnostic; no complete image-asset catalog."
        })
        web_dir = Path(web_dir) if web_dir else Path(__file__).parent / "web"
        template = (web_dir / "template.html").read_text()
        # Escape data for an HTML script raw-text element, not merely for JSON.
        embedded = json.dumps(payload, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
        embedded = embedded.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
        replacements = {"__REPORT_CSS__": (web_dir / "style.css").read_text(),
                        "__REPORT_JS__": (web_dir / "app.js").read_text(),
                        "__REPORT_DATA__": embedded}
        logo = web_dir / "pccma-logo.svg"
        if "__REPORT_LOGO__" in template:
            # Inline the repository logo so the page stays one self-contained file (also under file://).
            replacements["__REPORT_LOGO__"] = ("data:image/svg+xml;base64,"
                                               + base64.b64encode(logo.read_bytes()).decode("ascii"))
        if any(template.count(token) != 1 for token in replacements):
            raise ValueError("Report template must contain each placeholder exactly once")
        html = re.sub("|".join(replacements), lambda match: replacements[match.group()], template)
        (staging / "index.html").write_text(html)
        (staging / ".nojekyll").touch()
        manifest = {"schema_version": 1, "plate": plate, "run_id": run_id,
                    "sources": payload["sources"], "summary": payload["summary"],
                    "images": payload["images"], "catalog": payload["catalog"], "assets": assets,
                    "index_sha256": sha256(staging / "index.html"),
                    "code_sha256": {p.name: sha256(p) for p in [Path(__file__),
                        web_dir / "template.html", web_dir / "style.css", web_dir / "app.js",
                        *([logo] if "__REPORT_LOGO__" in replacements else [])]}}
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        total_bytes = sum(path.stat().st_size for path in staging.rglob("*") if path.is_file())
        if total_bytes > MAX_SITE_BYTES:
            raise ValueError(f"Static site exceeds size budget: {total_bytes} > {MAX_SITE_BYTES} bytes")
        if output.exists():
            raise ValueError(f"Output appeared during build: {output}")
        staging.rename(output)
    except BaseException:
        shutil.rmtree(staging)
        raise
    return payload


def main(argv=None):
    """Build a static report, exiting nonzero rather than emitting an incomplete bundle."""
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--umap", type=Path, default=root / "6.profile_analysis/results/3.single_cell_embedding/single_cell_umap_coordinates_by_cancer_group.parquet")
    parser.add_argument("--crop-index", type=Path, required=True)
    parser.add_argument("--warehouse", type=Path, help="Extracted warehouse root containing crops/ (read only)")
    parser.add_argument("--segmentation-index", type=Path, dest="segmentation_index_path",
                       help="Segmentation crop index (optional; adds saved outline JPEGs and recorded centers)")
    parser.add_argument("--plate", default="BR00150695")
    parser.add_argument("--run-id", required=True, help="Crop warehouse run identifier for provenance")
    parser.add_argument("--output", type=Path, required=True, help="New output directory; never overwritten")
    parser.add_argument("--allow-missing-images", action="store_true", help="Explicit coordinate-only diagnostic preview, NOT a complete crop dashboard")
    parser.add_argument("--web-dir", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    try:
        payload = build_report(umap_path=args.umap, index_path=args.crop_index,
                               warehouse=args.warehouse, output=args.output, plate=args.plate,
                               run_id=args.run_id, allow_missing_images=args.allow_missing_images,
                               web_dir=args.web_dir, segmentation_index_path=args.segmentation_index_path)
    except (ValueError, OSError, KeyError, TypeError, duckdb.Error) as error:
        parser.exit(1, f"Report build failed: {error}\n")
    print(json.dumps({"output": str(args.output.resolve()), "summary": payload["summary"],
                      "images": payload["images"], "catalog": payload["catalog"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
