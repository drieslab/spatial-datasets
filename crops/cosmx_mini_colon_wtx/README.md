# cosmx_mini_colon_wtx

Field of view 71 of slide S0 of Bruker's CosMx **Human Whole Transcriptome**
colon run (human FFPE colon adenocarcinoma, AtoMx SIP 3.10.5): 1,752 cells, the
full 20,378-feature panel (18,935 genes, 50 negative probes, 1,393 system
controls) and 3,274,191 transcripts, in the vendor flat-file layout, with no
morphology images. It reads with

```r
g <- Giotto::createGiottoCosMxObject(cosmx_dir = d, slide = 1, poly_pref = "csv")
```

Every file keeps its vendor name, header and columns, cut to the rows of FOV 71:
no cell is cut at the FOV edge and coordinates are not translated. The five
files sit at the archive root, as in v1.

What a reader will meet:

- The transcript file spells two targets `C4B_2` and `GTF2H2C_2`, where the
  expression matrix has `C4B-2` and `GTF2H2C-2`. Their 358 rows carry the
  matrix's spelling, so every transcript's target is a matrix feature.
- Each cell's transcripts with its `cell_ID` add up to its row of the
  expression matrix.
- Bruker publishes no images for this run apart from the 68.8 GB Napari
  project, so the mini has none.

`crop_manifest.json` (schema v1) records the source, the window, the counts,
what happened to every vendor file and the sha256 of the script.

## Versions

- **v2** (release `cosmx_mini_colon_wtx-v2`): cut with the polygon file Bruker
  reissued on 2026-11-17. 99.4% of the transcripts the vendor assigned to a
  cell fall inside that cell's polygon, and the polygon-derived counts
  correlate 0.986 with the vendor's matrix. 34.5 MB, zipped or unpacked (the
  transcript file is 31.4 MB of it). It replaces v1: once GiottoData's
  `cosmx_mini_colon_wtx` entry points at this release,
  `getSpatialDataset("cosmx_mini_colon_wtx")` downloads it.
- **v1** (the `crops-2026-09` release, GiottoData 0.3.7 and 0.3.8): cut with the
  polygon file Bruker later withdrew, whose polygons sit away from their cells
  (local coordinates off by a median 3,350 px; 52.9% of assigned transcripts
  inside their own cell, correlation 0.915). The other four files hold the same
  rows as v2. The script that cut v1 is not in this repository; an earlier
  nine-FOV crop is described in
  [GiottoData#75](https://github.com/giotto-suite/GiottoData/pull/75).

## Source

Bruker's public bucket
<https://objects.liquidweb.services/smi-public/wtx_manuscript/colon_discovery/>:
`S0_exprMat_file.csv.gz`, `S0_metadata_file.csv.gz`,
`S0_fov_positions_file.csv.gz`, `S0-polygons.csv.gz` (the reissued file, md5
`89d87af49252edf875cdda1d57062761`) and `S0_tx_file.csv.gz` (11.4 GB).

## Rebuilding

```sh
COSMX_COLON_DIR=/path/to/colon_discovery \
COSMX_MINI_OUTDIR=/path/to/out \
SOURCE_DATE_EPOCH=1795564800 \
  Rscript make_cosmx_mini_colon_wtx.R 71

COSMX_MINI_DIR=/path/to/out/cosmx_mini_colon_wtx \
  Rscript test_cosmx_mini_colon_wtx.R
```

`COSMX_COLON_DIR` holds the four smaller files; the script refuses a polygon
file other than the reissued one. The transcript file is read from
`COSMX_TX_FILE` when set, or else streamed from Bruker until the first row past
FOV 71 (2.5 minutes here). Each flat file goes through `gzip -dc | awk` on its
leading `fov` column, which takes about 5 minutes in all, most of it the
expression matrix. The script then checks the cut (one FOV, every cell in every
file, transcripts against the matrix, coordinates inside the FOV tile), writes
`crop_manifest.json` and the zip, and refuses to overwrite. R needs data.table,
jsonlite and openssl. With `SOURCE_DATE_EPOCH` set, the same gzip and zip give
the same sha256: a build from a local copy of the transcript file and one
streamed from Bruker gave the same archive.

`test_cosmx_mini_colon_wtx.R` accepts the crop:
- every file and count against `crop_manifest.json`;
- the transcripts against the matrix;
- the polygons against the metadata centres and the vendor's transcript
  assignment, which v1 fails;
- the CosMx reader with transcripts;
- the transcript overlap the CosMx mini tutorial runs;
- a short clustering run.
