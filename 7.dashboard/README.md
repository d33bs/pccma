# Single-cell crop dashboard

A static, single-page report consuming the existing analysis tables and the
post-QC image-crop warehouse. It does not recompute UMAPs, regenerate crops,
modify profiles, or need a server-side application. The browser uses native
Canvas with no JavaScript packages, CDN downloads, or analytics.

## Data and interpretation

The current plate is `BR00150695` (24 hours), from crop run
`BR00150695-20261113T155150Z-g790ecb4`.

- The crop index contains 80,493 post-QC cells. QC was inherited from the
  published profiles, not recalculated.
- The existing single-cell analysis contributes 6,500 sampled cells from
  13 cell lines in seven cancer groups for this plate. The other 75,252
  analysis rows are outside this report's plate scope, not missing crops.
- Each cancer group has its **own** original UMAP, fitted using that group's
  sampled cells across the original plates and time points. We retain its
  coordinates and show only the selected plate. This is not a new UMAP
  fitted to this plate. Coordinates/distances across different groups
  are not comparable, and UMAP proximity is exploratory, not a statistical test.
- The original sampling draws up to 500 cells per cell line per plate;
  this viewer does not show all 80,493 warehouse cells.
- Crops are the original 224 × 224, nucleus-centered JPEG display assets:
  composite plus DNA, ER, RNA, AGP, and Mito. JPEGs and per-crop display
  scaling are not quantitative intensity measurements or lossless model inputs.

The UMAP table does not retain CellProfiler object numbers. The exporter
matches its exact, unrounded plate/well/site/nucleus-X/nucleus-Y key to the
crop index, requiring unique keys on both sides and complete coverage. It
then retains the cell and nucleus object numbers from that index. It never
uses nearest-neighbor matching, rounded positions, row order, or the notebook's
older embedded PNG examples.

## Use the page

The header shows the PCCMA logo (top left, from `logo/`, inlined from
`web/pccma-logo.svg` so the page stays one file), a one-sentence summary of the
content built from the report's own counts, and the plate ID and timepoint(s) in
hours; the provenance
panel at the bottom repeats it alongside the other source metadata. Choose a
cancer group and hover a point to preview its crop beside the pointer, kept
inside the browser window. The five channel checkboxes above the plot select
any combination for the hover preview, pinned image, and selected-cell gallery. Every selection,
including all five, is tinted and additively mixed from the original grayscale
JPEGs in the browser; it does not switch to a precomputed composite. Color swatches
show the fixed display mapping. Unchecking everything shows a clear placeholder.

The header's **Download example data warehouse** button saves a small ZIP of the
warehouse layout (see below), so a visitor can see the planned structure
and try the data without fetching the whole pilot.
The inspector also shows the selected channels' individual grayscale crops.
The **Segmentation** row controls the saved CellProfiler overlays on the hover,
pinned, and gallery channel mixes. Use the color-labeled checkboxes to show cyan nuclei
outlines, orange cell outlines, or the red dot at the selected nucleus center.
The **show** checkbox hides or restores all selected layers without resetting
the individual choices. Neighboring outlines stay visible; the dot does not
assign an outline to an instance. An unavailable layer is not drawn.
Pin one cell, then hover another to compare without replacing the pinned cell.
The selection persists while switching groups or cells; no embedding is refitted.
Click/tap to pin a cell in the detailed inspector. The inspector gives the
well, field, cell/nucleus identifiers and channel crops. Change point colors
or click a legend entry to show/hide its points. Keyboard cell navigation
provides an alternative to precise hovering. Pan/zoom and Reset view help
inspect crowded regions.

Drag a loop around visible points to see those cells’ image crops below the
plot. The gallery updates when channel or segmentation settings change and
shows up to 24 crops per page. Drawing another loop replaces the selection;
**Clear selection** removes it. Click **Move plot** below the plot to pan by
dragging, and click it again to return to lasso selection. Hovering and
clicking to pin still work in either mode. **Reset view** fits the whole group
again. Switching cancer groups clears the lasso selection.

## Complete local pilot

The complete report, including the real extracted images, is available locally at:

```text
7.dashboard/dist/BR00150695-pages-pilot-v4/index.html
```

This is the full crop-enabled report, not the earlier coordinate-only preview.
It includes 39,000 original JPEGs: six images for each of the 6,500 plotted cells.
All selected files were copied read-only from the existing Willow warehouse and
checked against its original `jpg-sha256.txt.gz`, not just hashes generated by
the report exporter. The local and Willow crop-index files also have matching
SHA-256 hashes. No crops or UMAP coordinates were regenerated.

The selected source cache is under
`7.dashboard/previews/BR00150695-20261113T155150Z-g790ecb4-warehouse/`.
It contains the `crops/` tree, `selected-paths.txt`, the original warehouse hash
list, and `transfer-verification.json`. This cache is sufficient as the
`--warehouse` argument when rebuilding the same plate's report into a new output.
The cache and generated report are gitignored local data, not included in a
fresh checkout or automatically published.

Real-image browser evidence is under
`7.dashboard/previews/BR00150695-pages-pilot-v4-evidence/`: desktop/mobile/hover screenshots
and `browser-verification.json`. Verification covers native mouse hover and
pinning across all 13 cell lines and seven groups, all five grayscale channel
switches, mobile touch selection, project-prefix serving, and direct file opening.

## Build a complete bundle

Run from the repository root with Python 3.11 or 3.12 and `uv`:

```bash
uv sync --project 7.dashboard --locked

RUN=BR00150695-20261113T155150Z-g790ecb4
uv run --project 7.dashboard --locked python 7.dashboard/build_report.py \
  --crop-index "5a.object_image_crops/data/pilot_runs/$RUN/crops_index.parquet" \
  --warehouse "/path/to/extracted/warehouse" \
  --plate BR00150695 \
  --run-id "$RUN" \
  --output "7.dashboard/dist/$RUN"
```

`--warehouse` is the directory **containing `crops/`**, not `crops/` itself.
The existing tree on Willow is:

```text
/home/davebunten/work/pccma-crops-runs/BR00150695-20261113T155150Z-g790ecb4/warehouse
```

The archival copy is under the corresponding run in
`PCCMA_data/Atlas_v2_object_crops/runs/` on bandicoot; extract its `warehouse/`
tree into a new location, not over existing results. See the warehouse module
for its publication and integrity records. Source images are not bundled in
this Git checkout.

For another coordinate table, supply `--umap /path/to/coordinates.parquet`.
Every output directory must be new; the exporter refuses to replace an
existing bundle. It stages and validates the complete output before publishing
that local directory. Only the sampled cells' six existing JPEGs are copied,
byte-for-byte, preserving index-relative paths; they are decoded to check
geometry/mode and hashed after copying. Missing, corrupt, unsafe, ambiguous,
or metadata-mismatched inputs fail the build. A 950 MB total bundle budget
provides headroom for static hosting; an oversized bundle fails instead of
silently dropping cells or channels.

```text
7.dashboard/
  build_report.py       Exact join, asset validation/copy, HTML export
  web/                  Editable page template, CSS and JavaScript
  tests/                Exporter, interaction helper, and browser tests
  pyproject.toml        Small independent build/test environment
  uv.lock               Locked dependencies
  dist/<run>/           Generated bundle (gitignored)
    index.html          One page with embedded data, JS and CSS
    .nojekyll           Serve generated assets unchanged
    manifest.json       Input/code hashes, scope, image/catalog hashes and counts
    data/pilot.duckdb    Pilot-only cell metadata and JPEG asset catalog
    assets/crops/...    Only the selected cells' original JPEGs
```

The manifest records file basenames and hashes, not private input-directory
paths. The page identifies the plate, run, scope and input hashes. All data
and image paths are relative to the page, so the whole bundle can move intact.

## Example data warehouse download

Every complete build also writes `data/pccma-example-warehouse.zip` (a few MB
for the pilot) and the header button links to it. It is a small, real warehouse
laid out like the
[Cytomining Warehouse Specification](https://github.com/WayScience/iceberg-bioimage/blob/main/docs/src/warehouse-spec.md)
(version 0.1.0, as vendored by cp-anywhere): a table `<namespace>.<table>` lives
in `<namespace>/<table>/part-0000.parquet`. Inside the single
`pccma-example-warehouse/` when built from a pin that includes both profile inputs:

    images/image_crops/                                     role image_crops
    images/cell_segmentations/                              role annotations
    embeddings/cells_umap_by_cancer_group/                  role embeddings
    profiles/cellprofiler_single_cell_normalized/           role profiles
    profiles/morphem_single_cell_normalized/                role profiles
    README.md

There is no JSON in the warehouse. Each Parquet file carries `table_name`,
`role`, `join_keys` and `warehouse_spec_version` in its own schema metadata (the
two profile tables also name their source file and its SHA-256). The
specification does ask for a `warehouse_manifest.json` at the root; this sample
omits it on purpose, so a validator that requires one (such as cp-anywhere's
`validate_warehouse`) will not accept the folder as is.

The JPEGs are **inside** the Parquet. `images.image_crops` has one row per cell
with the six display images in binary columns (`composite_jpeg`, `DNA_jpeg`,
`ER_jpeg`, `RNA_jpeg`, `AGP_jpeg`, `Mito_jpeg`). `images.cell_segmentations` has
the saved-outline image (`segmentation_jpeg`; blue plane nuclei, red plane
cells), `mask_status`, the nucleus center in crop pixels and CellProfiler's
nucleus and cell bounding boxes. The two `profiles.*` tables are the normalized
single-cell profiles with every feature (CellProfiler, and MorphEm's 1,920
features) for just the sample cells, minus the `Image_*` columns that hold
original TIFF names and absolute paths. Every table carries `dataset_id`,
`image_id` (the field of view) and `object_id` (the cell), which are unique per
row and are the join keys. The sample is two cells per cell line (cells with
both saved outlines first, then by cell ID); the images are the same bytes the
page serves.

The public pilot currently omits the two profile tables and leaves the bounding
boxes empty because its pinned archive contains no profile rows. To include
them, `pages.py package` reads the plate's two normalized profile files and
archives only the sample cells' rows (see `DEPLOYMENT.md`). The page never
embeds the profile rows, and the build uses only the pinned archive. Source
TIFFs are not part of the warehouse, so there are no `images.image_assets` or
`images.source_images` tables. Bulk and feature-selected profiles are not included; the README
inside the ZIP says so. The archive has fixed timestamps and member order, is
read back and compared after it is written, must stay under 25 MB, and counts
toward the 950 MB site budget. Diagnostic (coordinate-only) builds omit it and
the button stays hidden.

## Pilot DuckDB catalog

Every complete build includes `data/pilot.duckdb`; the provenance panel offers a
download link. It catalogs **only the 6,500 plotted pilot cells**, not all 80,493
warehouse cells. The catalog contains:

- `cells` — 6,500 rows: cell identity, plate/run, line/group/tissue, well/site,
  time point, object IDs, UMAP coordinates, and full-field nucleus centers.
  Mask-based builds also record `crop_center_x`, `crop_center_y` (double-precision
  crop pixels), and `mask_status` for each row.
- `image_assets` — keyed by `(cell_id, channel)`: JPEG paths, byte sizes and
  SHA-256 hashes. There are 39,000 original assets (five grayscale channels and
  the saved composite per cell), plus one `segmentation` JPEG where saved
  outlines are available. `path` is relative to the **bundle root**.
- `report_metadata` — 10 JSON-valued provenance entries, including source
  basenames/checksums, scope and summaries. No private input directory paths.

JPEGs remain separate byte-identical static assets, not database blobs. This
lets the viewer load only the current cells' images instead of downloading a
whole image database. The dashboard does not use DuckDB-Wasm or query the catalog
at runtime; the catalog is a downloadable queryable index of the same data.
The exporter closes/checkpoints the database, reopens it read-only, and compares
all persisted rows and foreign-key coverage. Diagnostic builds omit the catalog.
Its bytes count toward the same 950 MB bundle limit.

Example query, run from the repository root against the current local pilot:

```bash
uv run --project 7.dashboard --locked python - <<'PY'
import duckdb

with duckdb.connect(
    "7.dashboard/dist/BR00150695-pages-pilot-v4/data/pilot.duckdb",
    read_only=True,
) as connection:
    print(connection.execute("""
        SELECT
            c.cell_line,
            c.time_point,
            a.channel,
            a.path
        FROM cells c
        JOIN image_assets a USING (cell_id)
        WHERE a.channel = 'DNA'
        ORDER BY c.cell_id
        LIMIT 3
    """).fetchall())
PY
```

After publication, resolve an `image_assets.path` against the URL of the report
directory (the directory containing `index.html`), not against the catalog URL.

## Coordinate-only diagnostic preview

If the warehouse cannot be reached, an explicit diagnostic mode builds the
real joined coordinates without any image URLs. It displays a visible warning;
it is **not a complete crop dashboard** and does not substitute synthetic cells,
contact-sheet fragments or notebook example images.

```bash
RUN=BR00150695-20261113T155150Z-g790ecb4
uv run --project 7.dashboard --locked python 7.dashboard/build_report.py \
  --crop-index "5a.object_image_crops/data/pilot_runs/$RUN/crops_index.parquet" \
  --run-id "$RUN" \
  --allow-missing-images \
  --output "7.dashboard/previews/$RUN-coordinates"
```

This option does not excuse missing/corrupt files in a supplied warehouse tree.
A complete build must be rerun into a new output directory after image access
is restored.

## GitHub Pages and local viewing

Open the generated `index.html` directly, or serve **only the generated bundle**:

```bash
python3 -m http.server 8765 --bind 127.0.0.1 \
  --directory "7.dashboard/dist/$RUN"
```

For GitHub Pages, use the generated bundle directory as the Pages artifact
root (for example, the `path` passed to `actions/upload-pages-artifact` in
an authorized deployment workflow). Publish **all** its files, including
`assets/`, not only `index.html` or the source `web/template.html`.
Root hosting and project-prefix hosting need no path rewrite. The current
complete pilot directory is 422,547,980 bytes (including JPEGs, catalog, HTML and
manifest), within the exporter budget. Keep `data/` as well as `assets/` intact.

A portable ZIP of this directory can be created outside the site root:

```bash
BUNDLE=7.dashboard/dist/BR00150695-pages-pilot-v4
python3 -m zipfile -c "$BUNDLE.zip" "$BUNDLE"
python3 -m zipfile -t "$BUNDLE.zip"
```

Unzip it, then use the extracted directory **containing `index.html`** as the
Pages artifact root for a manual deployment. Do not upload the ZIP itself as a
site asset.

For automatic deployment on merge, use
[the one-time setup and deployment guide](DEPLOYMENT.md). The
`Dashboard Pages` workflow tests pull requests and rebuilds/deploys changes to
`main` from the immutable public input archive pinned in `pilot-source.json`.
It consumes public report-input tables and original JPEGs, not a stale prebuilt
report, and does not
need a local warehouse cache or SSH credentials. A maintainer must first upload
`dist/pilot-inputs.tar.gz` to the documented GitHub Release and set
**Settings → Pages → Source → GitHub Actions**. Neither the public upload nor
repository settings are changed by running the local exporter.

Do not upload the full warehouse or commit the ignored generated bundle just
to preview the source changes. Publishing the report also publishes its
selected cell images; obtain the normal dataset/publication approval first.

## Tests

```bash
uv run --project 7.dashboard --locked python -m pytest 7.dashboard/tests -q
node --test 7.dashboard/tests/test_web.mjs
```

Browser tests use Playwright; install its Chromium once:

```bash
uv run --project 7.dashboard --locked playwright install chromium
```

Synthetic images in tests are labeled fixtures and verify export and UI
mechanics only. Verification on the actual plate's coordinates is separate
from real warehouse-image decoding and hover display. A coordinate-only
preview passing is not evidence that the real crops have been bundled.

To enable the additional real-bundle tests, provide the complete local
bundle and retain the original warehouse hash list in the source cache above:

```bash
PCCMA_DASHBOARD_BUNDLE="$PWD/7.dashboard/dist/BR00150695-pages-pilot-v4" \
PCCMA_DASHBOARD_EVIDENCE="$PWD/7.dashboard/previews/BR00150695-pages-pilot-v4-evidence" \
uv run --project 7.dashboard --locked python -m pytest 7.dashboard/tests -q
```

These tests check every bundled image against both its bundle manifest and the
original warehouse hashes, then exercise actual image display in Chromium.
The fixture suite checks all 32 channel subsets against independently computed
pixels. Real-bundle tests check a two-channel mix in both the pinned and hover
images, native interactions across all 13 lines, mobile/file opening, root and
project-prefix URLs, and the catalog download hash.
Without `PCCMA_DASHBOARD_BUNDLE`, the real-bundle tests explicitly skip; the
fixture tests still run. `PCCMA_DASHBOARD_EVIDENCE` is optional and controls where
fresh screenshots and the browser verification record are written. Tests do
not modify or deploy the report bundle.

## Sources

- [Single-cell embedding analysis](../6.profile_analysis/3.single_cell_embedding.ipynb)
- [Object crop warehouse and provenance](../5a.object_image_crops/README.md)
- [Cell Painting assay](https://doi.org/10.1038/nprot.2016.105)
- [UMAP method](https://doi.org/10.21105/joss.00861)
- [GitHub Pages publishing limits](https://docs.github.com/en/pages/getting-started-with-github-pages/github-pages-limits)
