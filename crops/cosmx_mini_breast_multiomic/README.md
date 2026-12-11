# cosmx_mini_breast_multiomic

Two neighboring fields of view (137 and 138) of Bruker's CosMx
**Breast Cancer Multiomics** run: human FFPE breast cancer measured with the
CosMx Human Whole Transcriptome panel and the 64-plex Immuno-Oncology protein
panel in the same cells (AtoMx SIP 3.10.5). 1,990 cells with RNA, protein and a
polygon, 20,385 RNA features, 3,261,916 transcripts, 62 protein targets with 2
isotype controls, and the two FOVs' CellComposite images.

Every file keeps its vendor name, columns and rows, cut to the rows of the two
FOVs: no cell is cut at an FOV edge and coordinates are not translated. The RNA
export is in `rna/` and the protein export in `protein/`, because the two use
the same file names. It reads with

```r
g <- Giotto::createGiottoCosMxObject(
    cosmx_dir = file.path(d, "rna"), protein_dir = file.path(d, "protein"),
    slide = 1, version = "v6", micron = TRUE)
```

which puts the outlines, cell centers, transcripts and images in microns
(0.12028 um per pixel) and needs Giotto 4.3.11 or later
(giotto-suite/Giotto#1433): before it, `micron = TRUE` left the outlines
read from the polygon file, and with them the cell centers, in pixels.

What a reader will meet:

- 47 cells have protein and a polygon but no RNA row, as in the full run. The
  reader leaves them out with a warning. 12 of them have transcripts (28 in all).
- Each other cell's transcripts add up to its row of the RNA expression matrix,
  and every transcript's target is a matrix feature.
- The polygons sit on the metadata's cell centers (median 0.5 px), but only 93%
  of the transcripts Bruker assigned to a cell lie inside its polygon (nuclear
  transcripts 97%): the rest lie a median 0.6 um outside it, so the vendor's
  assignment reaches a little past the exported outlines.
- Only the CellComposite images are included, so the readers warn that the
  `CellLabels`, `CellOverlay` and `CompartmentLabels` folders are missing.
- The image file names carry 5-digit FOV numbers (`CellComposite_F00137.jpg`).
- No polygon row has the `1e+05` coordinates found elsewhere in the full run's
  polygon file, so that case is not covered.
- In memory each transcript costs about 1 KB: read one FOV at a time, or use the
  GiottoDisk backend.

`crop_manifest.json` (schema v1) records the source, the window, the counts,
what happened to every vendor file and the sha256 of the script.

## Source

Bruker's public bucket
<https://objects.liquidweb.services/smi-public/multiomic_breast/>:

| object | gives | variable |
|---|---|---|
| `Flatfiles_RNA.zip` (4.1 GB) | `flatFiles/BreastCancer/` | `COSMX_RNA_DIR` |
| `Flatfiles_Protein.zip` (70 MB) | `flatFiles/BreastCancer/` | `COSMX_PROTEIN_DIR` |
| `CellStatsDir.zip` (18.8 GB) | `CellComposite/` (only the two FOVs' images are read) | `COSMX_COMPOSITE_DIR` |
| `plex-7y3yq2rqk9.txt` | the protein plex file | `COSMX_PLEX_FILE` |

## Why FOVs 137 and 138

Pairs of neighboring FOVs were ranked by how evenly they hold the slide's cell
types. A pair needed at least 30 cells each of tumor, fibroblast, endothelial,
T/NK, myeloid and B/plasma cells, at most 10% cells with little RNA, and at most
3.3 million transcripts to keep the archive under 50 MB. Cell types came from
clustering the full slide's RNA and protein. Of the 1,832 cells of 137 and 138
that passed that analysis's quality filter: tumor epithelium 539, fibroblasts
375, NK and T cells 332, myeloid cells 269, B and plasma cells 235, endothelial
cells 41, pericytes and smooth muscle 34, mast cells 4, adipocytes 2, and one
cell with little RNA.

## Rebuilding

```sh
COSMX_RNA_DIR=/path/to/Flatfiles_RNA/flatFiles/BreastCancer \
COSMX_PROTEIN_DIR=/path/to/Flatfiles_Protein/flatFiles/BreastCancer \
COSMX_COMPOSITE_DIR=/path/to/CellStatsDir/CellComposite \
COSMX_PLEX_FILE=/path/to/plex-7y3yq2rqk9.txt \
COSMX_MINI_OUTDIR=/path/to/out \
SOURCE_DATE_EPOCH=1794960000 \
  Rscript make_cosmx_mini_breast_multiomic.R 137 138

COSMX_MINI_DIR=/path/to/out/cosmx_mini_breast_multiomic \
  Rscript test_cosmx_mini_breast_multiomic.R
```

`make_cosmx_mini_breast_multiomic.R` streams each flat file through
`gzip -dc | grep` on its leading `fov` column, checks the cut (the checks
above, the FOVs and the coordinates), then writes `crop_manifest.json` and the
zip (about 2 minutes, 1.1 GB). It refuses to overwrite. R needs data.table,
jsonlite and openssl. With `SOURCE_DATE_EPOCH` set, the same gzip and zip give
the same sha256 (two builds on macOS with Apple gzip 487 and Info-ZIP zip 3.0
did); another gzip build compresses the same rows to other bytes.

`test_cosmx_mini_breast_multiomic.R` accepts the crop: every file and count
against `crop_manifest.json`, the 50 MB limit, the transcripts against the
matrix and the polygons (at least 90% inside their own cell), the CosMx reader
on RNA and protein together with `micron = TRUE` (cell centers in microns,
each FOV's image under all its cells), and a weighted nearest neighbor
integration of the two modalities (`runWNN()`, `runIntegratedUMAP()`,
`graph = "knn"`) with its Leiden clusters: 39 checks, 25 s, peak 5.7 GB.
`COSMX_TEST_TRANSCRIPTS=1` also reads the first FOV's transcripts in memory
(one more check, peak 7.4 GB).
