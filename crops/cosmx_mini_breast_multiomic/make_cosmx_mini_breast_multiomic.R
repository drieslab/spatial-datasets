#!/usr/bin/env Rscript
# Builds cosmx_mini_breast_multiomic, fields of view 137 and 138 of Bruker's
# CosMx breast cancer multiomics run (WTx RNA and 64-plex protein in the same
# cells) in the vendor flat-file layout, and its zip. See README.md.
#
#   COSMX_RNA_DIR=/path/to/Flatfiles_RNA/flatFiles/BreastCancer \
#   COSMX_PROTEIN_DIR=/path/to/Flatfiles_Protein/flatFiles/BreastCancer \
#   COSMX_COMPOSITE_DIR=/path/to/CellStatsDir/CellComposite \
#   COSMX_PLEX_FILE=/path/to/plex-7y3yq2rqk9.txt \
#   COSMX_MINI_OUTDIR=/path/to/out \
#     Rscript make_cosmx_mini_breast_multiomic.R [fov ...]

suppressPackageStartupMessages({
    library(data.table)
    library(jsonlite)
})

NAME <- "cosmx_mini_breast_multiomic"
FOV_PX <- 4256L
SOURCE_URL <- "https://objects.liquidweb.services/smi-public/multiomic_breast/"
REPO <- "https://github.com/drieslab/spatial-datasets"

fail <- function(...) {
    stop("[make_cosmx_mini_breast_multiomic] ", ..., call. = FALSE)
}
env <- function(v) {
    x <- Sys.getenv(v)
    if (!nzchar(x)) fail("set ", v)
    x
}
RNA_SRC <- env("COSMX_RNA_DIR")
PROT_SRC <- env("COSMX_PROTEIN_DIR")
IMG_SRC <- env("COSMX_COMPOSITE_DIR")
PLEX_SRC <- env("COSMX_PLEX_FILE")
ROOT <- normalizePath(env("COSMX_MINI_OUTDIR"), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
FOVS <- if (length(args)) sort(as.integer(args)) else c(137L, 138L)
if (anyNA(FOVS) || anyDuplicated(FOVS)) {
    fail("the FOVs must be distinct integers")
}

OUT <- file.path(ROOT, NAME)
ZIP <- file.path(ROOT, paste0(NAME, ".zip"))
RNA_OUT <- file.path(OUT, "rna")
PROT_OUT <- file.path(OUT, "protein")
if (dir.exists(OUT) || file.exists(ZIP)) {
    fail(OUT, " or its zip already exists")
}
SELF <- normalizePath(sub(
    "^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[[1]]
))
sde <- Sys.getenv("SOURCE_DATE_EPOCH")
STAMP <- if (nzchar(sde)) {
    as.POSIXct(as.numeric(sde), origin = "1970-01-01", tz = "UTC")
} else {
    Sys.time()
}

for (d in c(RNA_OUT, PROT_OUT, file.path(RNA_OUT, "CellComposite"))) {
    dir.create(d, recursive = TRUE)
}
t0 <- Sys.time()
msg <- function(...) {
    secs <- as.numeric(Sys.time() - t0, units = "secs")
    cat(sprintf("[%5.1f s] ", secs), ..., "\n", sep = "")
}

FILES <- c(
    expr = "BreastCancer_exprMat_file.csv.gz",
    meta = "BreastCancer_metadata_file.csv.gz",
    poly = "BreastCancer-polygons.csv.gz",
    fovpos = "BreastCancer_fov_positions_file.csv.gz",
    tx = "BreastCancer_tx_file.csv.gz"
)

# every file leads with its fov column; -n keeps the build time out of gzip
subset_fovs <- function(src, dest, header = "fov") {
    cmd <- sprintf(
        "gzip -dc '%s' | LC_ALL=C grep -E '^(%s|%s),' | gzip -n -9 > '%s'",
        src, header, paste(FOVS, collapse = "|"), dest
    )
    if (system(cmd) != 0L) fail("cutting ", src, " failed")
    msg(basename(dirname(dest)), "/", basename(dest))
}
for (k in c("expr", "meta", "poly", "tx")) {
    subset_fovs(file.path(RNA_SRC, FILES[[k]]), file.path(RNA_OUT, FILES[[k]]))
}
subset_fovs(file.path(RNA_SRC, FILES[["fovpos"]]),
            file.path(RNA_OUT, FILES[["fovpos"]]), header = "FOV")
for (k in c("expr", "meta")) {
    subset_fovs(file.path(PROT_SRC, FILES[[k]]),
                file.path(PROT_OUT, FILES[[k]]))
}
subset_fovs(file.path(PROT_SRC, FILES[["fovpos"]]),
            file.path(PROT_OUT, FILES[["fovpos"]]), header = "FOV")

img <- sprintf("CellComposite_F%05d.jpg", FOVS)
no_img <- img[!file.exists(file.path(IMG_SRC, img))]
if (length(no_img)) fail("no ", paste(no_img, collapse = ", "), " in ", IMG_SRC)
if (!all(file.copy(file.path(IMG_SRC, img),
                   file.path(RNA_OUT, "CellComposite"))) ||
    !file.copy(PLEX_SRC, PROT_OUT)) {
    fail("copying the images or the plex file failed")
}
if (!identical(unname(tools::md5sum(file.path(RNA_SRC, FILES[["poly"]]))),
               unname(tools::md5sum(file.path(PROT_SRC, FILES[["poly"]]))))) {
    fail("the protein polygon file is not the RNA one")
}

cid <- function(fov, id) paste(fov, id, sep = "_")
rna <- fread(file.path(RNA_OUT, FILES[["expr"]]))
meta <- fread(file.path(RNA_OUT, FILES[["meta"]]), select = c("fov", "cell_ID"))
prot <- fread(file.path(PROT_OUT, FILES[["expr"]]),
              select = c("fov", "cell_ID"))
poly <- fread(file.path(RNA_OUT, FILES[["poly"]]),
              select = c("fov", "cellID", "x_global_px", "y_global_px"))
tx <- fread(file.path(RNA_OUT, FILES[["tx"]]),
            select = c("fov", "cell_ID", "x_global_px", "y_global_px",
                       "target"))
pos <- fread(file.path(RNA_OUT, FILES[["fovpos"]]))
rna_feats <- setdiff(names(rna), c("fov", "cell_ID"))
prot_feats <- setdiff(
    names(fread(file.path(PROT_OUT, FILES[["expr"]]), nrows = 0L)),
    c("fov", "cell_ID")
)

# a FOV tile spans [x, x + FOV_PX] and [y - FOV_PX, y] from its corner
win <- list(units = "px",
            x_min = min(pos$x_global_px),
            x_max = max(pos$x_global_px) + FOV_PX,
            y_min = min(pos$y_global_px) - FOV_PX,
            y_max = max(pos$y_global_px))
inside <- function(d) {
    all(d$x_global_px >= win$x_min, d$x_global_px <= win$x_max,
        d$y_global_px >= win$y_min, d$y_global_px <= win$y_max)
}
cells <- list(rna = cid(rna$fov, rna$cell_ID),
              protein = cid(prot$fov, prot$cell_ID),
              polygon = unique(cid(poly$fov, poly$cellID)))
per_cell <- merge(
    data.table(cell = cells$rna,
               matrix = rowSums(as.matrix(rna[, ..rna_feats]))),
    tx[cell_ID > 0L, .(transcripts = .N), by = .(cell = cid(fov, cell_ID))],
    by = "cell", all.x = TRUE
)
per_cell[is.na(transcripts), transcripts := 0L]
checks <- c(
    "fov_positions do not hold the kept FOVs" = setequal(pos$FOV, FOVS),
    "rows from another FOV" =
        all(c(rna$fov, meta$fov, prot$fov, poly$fov, tx$fov) %in% FOVS),
    "an RNA row with cell_ID 0" = !any(rna$cell_ID == 0L),
    "the RNA matrix and metadata have different cells" =
        setequal(cells$rna, cid(meta$fov, meta$cell_ID)),
    "an RNA cell without protein" = all(cells$rna %in% cells$protein),
    "a cell's transcripts do not add up to its RNA row" =
        all(per_cell$matrix == per_cell$transcripts),
    "a transcript's target is not an RNA feature" =
        all(tx$target %in% rna_feats),
    "coordinates outside the FOV tiles" = inside(tx) && inside(poly)
)
if (!all(checks)) fail(paste(names(checks)[!checks], collapse = "; "))

counts <- list(
    cells = length(cells$rna),
    features = length(rna_feats),
    transcripts = nrow(tx),
    fovs = length(FOVS),
    cells_protein = length(cells$protein),
    cells_with_polygon = length(cells$polygon),
    polygon_vertices = nrow(poly),
    cells_rna_protein_polygon = length(Reduce(intersect, cells)),
    features_protein = length(prot_feats),
    protein_targets =
        sum(!startsWith(prot_feats, "Channel-") & !grepl("IgG", prot_feats)),
    protein_isotype_controls = sum(grepl("IgG", prot_feats)),
    protein_stain_channels = sum(startsWith(prot_feats, "Channel-")),
    transcripts_outside_cells = sum(tx$cell_ID == 0L),
    images = length(img)
)
msg("cells ", counts$cells, " (protein ", counts$cells_protein,
    ", polygons ", counts$cells_with_polygon, "), transcripts ",
    format(counts$transcripts, big.mark = ","))

fsize <- function(rel) {
    f <- file.path(OUT, rel)
    if (dir.exists(f)) {
        sum(file.size(list.files(f, full.names = TRUE)))
    } else {
        unname(file.size(f))
    }
}
cropped <- function(file, src, reason) {
    list(file = file, action = "cropped", reason = reason,
         bytes_source = unname(file.size(src)), bytes_fixture = fsize(file))
}
dropped <- function(file, bytes, reason) {
    list(file = file, action = "dropped", reason = reason,
         bytes_source = bytes, bytes_fixture = 0L)
}
rows <- "rows of the kept FOVs"
fov_list <- paste(FOVS, collapse = " and ")
full_run <- "run-level analysis results of the full run"

manifest <- list(
    schema_version = "1",
    fixture_name = NAME,
    created = format(STAMP, "%Y-%m-%dT%H:%M:%S%z"),
    source = list(
        technology = "cosmx",
        organism = "human",
        tissue = "breast cancer",
        preservation = "FFPE",
        dataset = "Breast Cancer Multiomics",
        url = SOURCE_URL,
        software = list(name = "AtoMx SIP", version = "3.10.5"),
        panels = c("CosMx Human Whole Transcriptome Panel",
                   "CosMx Immuno-Oncology Protein Panel (64-plex)"),
        fovs = 108L),
    crop = list(
        method = paste(
            "whole fields of view: every row whose fov column is one of the",
            "kept FOVs, so no cell, polygon or transcript is cut at an edge.",
            "The window is the bounding box of the kept FOV tiles"),
        window = win,
        translation = NA,
        fovs = I(FOVS),
        fov_size_px = FOV_PX),
    counts = counts,
    deviations = c(
        paste("every flat file keeps only the rows of the kept FOVs and is",
              "re-compressed (gzip -9 -n); rows are unchanged"),
        paste("the RNA and protein exports, two zips from the vendor, sit side",
              "by side in rna/ and protein/, each in place of its",
              "flatFiles/BreastCancer/ folder"),
        paste("protein/BreastCancer-polygons.csv.gz is left out: the vendor's",
              "protein polygon file is byte-identical to the RNA one, which",
              "rna/ carries"),
        paste("the CellComposite images of the kept FOVs come from the",
              "separate CellStatsDir export and sit in rna/CellComposite/,",
              "where the CosMx readers look; no other CellStatsDir folder is",
              "included"),
        paste("protein/plex-7y3yq2rqk9.txt, published beside the exports, is",
              "copied into protein/")),
    files = list(
        cropped("rna/BreastCancer_exprMat_file.csv.gz",
                file.path(RNA_SRC, FILES[["expr"]]), rows),
        cropped("rna/BreastCancer_metadata_file.csv.gz",
                file.path(RNA_SRC, FILES[["meta"]]), rows),
        cropped("rna/BreastCancer-polygons.csv.gz",
                file.path(RNA_SRC, FILES[["poly"]]), rows),
        cropped("rna/BreastCancer_fov_positions_file.csv.gz",
                file.path(RNA_SRC, FILES[["fovpos"]]), rows),
        cropped("rna/BreastCancer_tx_file.csv.gz",
                file.path(RNA_SRC, FILES[["tx"]]), rows),
        list(file = "rna/CellComposite/", action = "cropped",
             reason = sprintf(paste("the composite images of FOVs %s, copied",
                                    "unchanged from",
                                    "CellStatsDir/CellComposite"),
                              fov_list),
             bytes_source = sum(file.size(list.files(
                 IMG_SRC, pattern = "^CellComposite_F[0-9]+\\.jpg$",
                 full.names = TRUE))),
             bytes_fixture = fsize("rna/CellComposite")),
        cropped("protein/BreastCancer_exprMat_file.csv.gz",
                file.path(PROT_SRC, FILES[["expr"]]), rows),
        cropped("protein/BreastCancer_metadata_file.csv.gz",
                file.path(PROT_SRC, FILES[["meta"]]), rows),
        cropped("protein/BreastCancer_fov_positions_file.csv.gz",
                file.path(PROT_SRC, FILES[["fovpos"]]), rows),
        list(file = "protein/plex-7y3yq2rqk9.txt", action = "verbatim",
             bytes_source = unname(file.size(PLEX_SRC)),
             bytes_fixture = fsize("protein/plex-7y3yq2rqk9.txt")),
        dropped("protein/BreastCancer-polygons.csv.gz",
                unname(file.size(file.path(PROT_SRC, FILES[["poly"]]))),
                "byte-identical to rna/BreastCancer-polygons.csv.gz"),
        dropped("rna/md5sum_flatFiles.csv", 405L,
                "checksums of the full-run files"),
        dropped("protein/md5sum_flatFiles.csv", 331L,
                "checksums of the full-run files"),
        dropped("CellStatsDir.zip", 18778652949,
                paste("per-FOV images and cell stats of the full run; only",
                      "the kept FOVs' CellComposite images are shipped")),
        dropped("AnalysisResults_RNA.zip", 29958412738, full_run),
        dropped("AnalysisResults_Protein.zip", 52841756492, full_run),
        dropped("multiomics_breast_readme.htm", 736891L,
                paste("the vendor's description of the full run and its",
                      "file formats"))),
    script = list(
        repo = REPO,
        files = list(list(path = file.path("crops", NAME, basename(SELF)),
                          sha256 = paste0(openssl::sha256(file(SELF)))))))

writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA,
                  na = "null"),
           file.path(OUT, "crop_manifest.json"))

# zip records local mtimes and the entry order: pin both
entries <- sort(c(NAME, file.path(NAME, list.files(OUT, recursive = TRUE,
                                                   include.dirs = TRUE))),
                method = "radix")
Sys.setFileTime(file.path(ROOT, entries), STAMP)
Sys.setenv(TZ = "UTC")
owd <- setwd(ROOT)
status <- system2("zip", c("-X", "-q", shQuote(basename(ZIP)), "-@"),
                  input = entries)
setwd(owd)
if (status != 0L) fail("zip failed")
msg("zip ", file.size(ZIP), " bytes, sha256 ",
    paste0(openssl::sha256(file(ZIP))))
