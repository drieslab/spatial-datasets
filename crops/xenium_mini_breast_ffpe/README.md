# xenium_mini_breast_ffpe

A 1000 µm square window (5,176 cells, 280 genes in a 541-row feature axis,
2,303,400 transcripts; 43.2 MB unpacked) of 10x's
[Xenium FFPE Human Breast Biomarkers](https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-biomarkers)
run, section `S1_Bot`, panel `Xenium Human Breast Cancer HK Gene Panel (280g
Custom)`, Xenium Onboard Analysis 4.0.1.1.

The source is a **zarr export** (`.zarr.zip`), not a legacy `_outs` bundle, so
the crop is rebuilt rather than sliced: every table is written in 10x's legacy
parquet/MEX layout and the fixture loads under stock
`createGiottoXeniumObject(xenium_dir = ...)` with no GiottoDisk and no zarr
reader. It therefore does not exercise the zarr path.

The window is x 2600 to 3600, y 3800 to 4800 µm. It lies inside the 1200 µm
window that the first version of this script cut (PR #12), at the position
`make_xenium_mini.R`'s own rule (lineage diversity, then cell count) ranks
first among the nine 1000 µm positions inside it at 100 µm steps; they differ
little (4,968 to 5,176 cells). Without arguments the script cuts this window;
`make_xenium_mini.R <window_um>` instead takes the best window on a grid of
that size, and `make_xenium_mini.R <window_um> <x_min> <y_min>` a window of
your choice.

Coordinates are translated to the origin, so the fixture spans `[0, 1000]` µm
in both axes and lines up with the cropped DAPI image, which every reader
anchors at (0, 0). `crop_manifest.json` records the shift under
`crop.translation`; add it back to compare against the source run.

Two things a reader should know before relying on it:

- **Per-transcript `cell_id` is recovered, not copied.** `transcripts.zarr`
  carries no cell assignment, so it is read back out of the vendor's own
  segmentation label rasters (`cells.zarr` `masks/1` and `masks/0`). Measured
  against the vendor matrix: ratio 0.99657, 72.5 % of cells exact, median
  per-cell ratio 1.00000, r 0.998920. The lookup is 2D where the vendor's is
  z-aware, so a small residual remains.
- **The nucleus layer does not join to `cell_id`.** Some cells own more than
  one nucleus ring, and Giotto then names the polygons `nucleus_1`,
  `nucleus_2`, so `subsetGiotto()` drops the layer with a warning. This is
  upstream behaviour, not a property of this crop: the published
  `xenium_mini_lung_ffpe` fixture does the same.

`crop_manifest.json` (schema v1) records the source, window, translation,
per-file actions, counts and every deviation from the vendor layout.

## Rebuilding

The source is 10x's output bundle
<https://cf.10xgenomics.com/samples/xenium/4.0.0/Human_Breast_Biomarkers_S1_Bot/Human_Breast_Biomarkers_S1_Bot_xe_outs.zip>
(5.9 GB), unzipped; the `.zarr.zip` archives inside stay zipped.

```sh
XENIUM_ZARR_DIR=/path/to/Human_Breast_Biomarkers_S1_Bot_xe_outs \
XENIUM_MINI_OUTDIR=/path/to/out/xenium_mini_breast_ffpe \
XENIUM_MINI_PYTHON=/path/to/python3 \
SOURCE_DATE_EPOCH=1793059200 \
  Rscript make_xenium_mini.R

MINI_ZIP_MTIME="2026-10-27 00:00:00" \
  bash package_mini.sh /path/to/out /path/to/xenium_mini_breast_ffpe.zip

XENIUM_MINI_DIR=/path/to/out/xenium_mini_breast_ffpe \
XENIUM_SOURCE_DIR=/path/to/Human_Breast_Biomarkers_S1_Bot_xe_outs \
  Rscript test_xenium_mini_breast_ffpe.R
```

The scripts take every path from these variables, and the python helpers are
found beside `make_xenium_mini.R`. The full-section
cells, boundaries and transcripts (all 142,664,090, qv unfiltered) are
converted from zarr into `XENIUM_MINI_WORK` (default `.xenium_mini_work`
beside the output folder, about 1.1 GB) and reused by the next build; the
first build takes about 1.5 minutes, later ones about 20 seconds, at under
6 GB of memory. `XENIUM_TX_PARQUET` can instead name an existing unfiltered
conversion of the same bundle, such as a GiottoDisk vault's
`zarr_cache/<hash>/transcripts`.

`make_xenium_mini.R` refuses to overwrite an existing fixture; set
`XENIUM_MINI_OVERWRITE=1` to replace one. It stops if any file is over 50 MB
or the whole fixture is: this window is 43.2 MB (the transcripts 25.7 MB, DAPI
15.1 MB); the first version's 1200 µm window was 60.0 MB. Set
`SOURCE_DATE_EPOCH` and `MINI_ZIP_MTIME` to the same instant for a
reproducible archive — two builds in different directories then produce the
same sha256.

The tables keep 10x's column types (`transcript_id` uint64, coordinates, `qv`
and `nucleus_distance` float32, `overlaps_nucleus` uint8): R holds them as
double, so they are cast back before writing.

R needs arrow, GiottoDisk (with blosc, for the zarr archives), data.table,
dplyr, Matrix, jsonlite, openssl and R.utils; the test also needs Giotto and
terra. The
python helpers need tifffile, imagecodecs and pyarrow; point
`XENIUM_MINI_PYTHON` at an interpreter that has them. Python does the image
and mask work because the source morphology image is JPEG-2000 inside BigTIFF,
which GDAL cannot open.

- `recover_assignment.py` recovers `cell_id` / `overlaps_nucleus` from the masks.
- `extract_nucleus.py` rebuilds `nucleus_boundaries.parquet` from
  `polygon_sets/0`, which the zarr→parquet conversion omits.
- `crop_morphology.py` crops one morphology channel and re-encodes it to
  deflate (with a predictor, lossless) so terra can read it.
- `patch_experiment.py` applies the `experiment.xenium` edits; it refuses to
  add keys the vendor file does not already have.

`test_xenium_mini_breast_ffpe.R` accepts the crop: the importer under default
arguments, a downstream pipeline, every count in `crop_manifest.json` against
the files, image registration, size, and internal consistency. Its pixel-exact
comparison against the source image (`XENIUM_SOURCE_DIR`) is opt-in
(`XENIUM_TEST_PIXEL_EXACT=1`) because it reads ~4.4 GB.
