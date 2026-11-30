#!/usr/bin/env Rscript
# Build cosmx_mini_colon_wtx: one whole field of view of slide S0 of Bruker's
# CosMx Human Whole Transcriptome colon run, in the vendor flat-file layout, and
# the zip that GiottoData downloads.
#
#   COSMX_COLON_DIR=/path/to/colon_discovery \
#   COSMX_MINI_OUTDIR=/path/to/out \
#     Rscript make_cosmx_mini_colon_wtx.R [fov]
#
# COSMX_COLON_DIR holds S0_exprMat_file.csv.gz, S0_metadata_file.csv.gz,
# S0_fov_positions_file.csv.gz and S0-polygons.csv.gz as Bruker reissued it on
# 2026-11-17. The 11.4 GB transcript file is read from COSMX_TX_FILE when set
# (the whole file, or its rows of the FOV), else streamed from Bruker up to the
# end of the FOV. The FOV defaults to 71. Writes <out>/cosmx_mini_colon_wtx/ and
# <out>/cosmx_mini_colon_wtx.zip and refuses to overwrite either. With
# SOURCE_DATE_EPOCH set, two builds give the same sha256 (same gzip and zip).

suppressPackageStartupMessages({
    library(data.table)
    library(jsonlite)
})

NAME <- "cosmx_mini_colon_wtx"
FOV_PX <- 4256L
SOURCE_URL <- "https://objects.liquidweb.services/smi-public/wtx_manuscript/colon_discovery/"
REPO <- "https://github.com/drieslab/spatial-datasets"
POLY_MD5 <- "89d87af49252edf875cdda1d57062761"
TX_BYTES <- 11397927299
RENAME <- c(C4B_2 = "C4B-2", GTF2H2C_2 = "GTF2H2C-2")

env <- function(v) {
    x <- Sys.getenv(v)
    if (!nzchar(x)) stop(sprintf("[%s] set %s", NAME, v), call. = FALSE)
    x
}
SRC <- normalizePath(env("COSMX_COLON_DIR"), mustWork = TRUE)
TX_SRC <- Sys.getenv("COSMX_TX_FILE")
ROOT <- normalizePath(env("COSMX_MINI_OUTDIR"), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
FOV <- if (length(args)) as.integer(args[[1]]) else 71L
stopifnot(length(FOV) == 1L, !is.na(FOV))

OUT <- file.path(ROOT, NAME)
ZIP <- file.path(ROOT, paste0(NAME, ".zip"))
if (dir.exists(OUT) || file.exists(ZIP)) {
    stop(sprintf("[%s] %s or its zip already exists", NAME, OUT), call. = FALSE)
}
SELF <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1]]))
sde <- Sys.getenv("SOURCE_DATE_EPOCH")
STAMP <- if (nzchar(sde)) as.POSIXct(as.numeric(sde), origin = "1970-01-01", tz = "UTC") else Sys.time()

FILES <- c(expr = "S0_exprMat_file.csv.gz", meta = "S0_metadata_file.csv.gz", poly = "S0-polygons.csv.gz",
           fovpos = "S0_fov_positions_file.csv.gz", tx = "S0_tx_file.csv.gz")
src <- function(k) file.path(SRC, FILES[[k]])
if (!identical(unname(tools::md5sum(src("poly"))), POLY_MD5)) {
    stop(sprintf("[%s] %s is not the polygon file Bruker reissued on 2026-11-17 (md5 %s)", NAME, src("poly"),
                 POLY_MD5), call. = FALSE)
}

dir.create(OUT)
t0 <- Sys.time()
msg <- function(...) cat(sprintf("[%5.1f s] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

# every file leads with its fov column; -n keeps the build time out of the gzip header
keep_fov <- function(k) {
    cmd <- sprintf("gzip -dc '%s' | LC_ALL=C awk 'NR == 1 || index($0, \"%d,\") == 1' | gzip -n -9 > '%s'",
                   src(k), FOV, file.path(OUT, FILES[[k]]))
    stopifnot(system(cmd) == 0L)
    msg(FILES[[k]])
}
for (k in c("expr", "meta", "poly", "fovpos")) keep_fov(k)

# the transcript file is sorted by FOV, so the first row past the FOV ends the read; it spells two
# targets with "_" where the matrix has "-", and those rows get the matrix's spelling
renamed_file <- tempfile()
awk_tx <- sprintf(paste0(
    "LC_ALL=C awk -F, -v OFS=, -v fov=%d 'BEGIN { %s } ",
    "NR == 1 { for (i = 1; i <= NF; i++) if ($i == \"target\") t = i; print; next } ",
    "$1 == fov { if ($t in ren) { $t = ren[$t]; r++ }; print; seen = 1; next } ",
    "seen { exit } END { print r + 0 > \"%s\" }'"),
    FOV, paste(sprintf("ren[\"%s\"] = \"%s\";", names(RENAME), RENAME), collapse = " "), renamed_file)
# the reader stops early, so the upstream gzip and curl lose their pipe: the checks below catch a short read
tx_in <- if (nzchar(TX_SRC)) sprintf("gzip -dc '%s' 2> /dev/null", normalizePath(TX_SRC, mustWork = TRUE)) else
    sprintf("curl -s --fail '%s%s' 2> /dev/null | gzip -dc 2> /dev/null", SOURCE_URL, FILES[["tx"]])
stopifnot(system(sprintf("%s | %s | gzip -n -9 > '%s'", tx_in, awk_tx, file.path(OUT, FILES[["tx"]]))) == 0L)
n_renamed <- as.integer(readLines(renamed_file))
msg(FILES[["tx"]], if (nzchar(TX_SRC)) "" else " (streamed)")

rd <- function(k, ...) fread(file.path(OUT, FILES[[k]]), ...)
expr <- rd("expr")
feats <- setdiff(names(expr), c("fov", "cell_ID"))
meta <- rd("meta", select = c("fov", "cell_ID"))
poly <- rd("poly", select = c("fov", "cellID", "x_global_px", "y_global_px"))
tx <- rd("tx", select = c("fov", "cell_ID", "x_global_px", "y_global_px", "target"))
pos <- rd("fovpos")

# a FOV tile spans [x, x + FOV_PX] and [y - FOV_PX, y] from its fov_positions corner
win <- list(units = "px", x_min = pos$x_global_px, x_max = pos$x_global_px + FOV_PX,
            y_min = pos$y_global_px - FOV_PX, y_max = pos$y_global_px)
inside <- function(d) all(d$x_global_px >= win$x_min, d$x_global_px <= win$x_max,
                          d$y_global_px >= win$y_min, d$y_global_px <= win$y_max)
per_cell <- merge(data.table(cell_ID = expr$cell_ID, matrix = rowSums(as.matrix(expr[, ..feats]))),
                  tx[cell_ID > 0L, .(transcripts = .N), by = cell_ID], by = "cell_ID", all = TRUE)
per_cell[is.na(transcripts), transcripts := 0L]
stopifnot(identical(pos$FOV, FOV), all(c(expr$fov, meta$fov, poly$fov, tx$fov) == FOV),
          setequal(expr$cell_ID, meta$cell_ID), setequal(expr$cell_ID, poly$cellID),
          "a cell's transcripts do not add up to its matrix row" = isTRUE(all(per_cell$matrix == per_cell$transcripts)),
          "a transcript's target is not a matrix feature" = all(tx$target %in% feats),
          inside(tx), inside(poly))

counts <- list(
    cells = nrow(expr),
    features = length(feats),
    transcripts = nrow(tx),
    fovs = 1L,
    cells_with_polygon = uniqueN(poly$cellID),
    polygon_vertices = nrow(poly),
    transcripts_outside_cells = sum(tx$cell_ID == 0L),
    transcripts_renamed_target = n_renamed)
msg("cells ", counts$cells, ", features ", counts$features, ", transcripts ", format(counts$transcripts, big.mark = ","),
    " (", n_renamed, " renamed)")

cropped <- function(k, bytes = unname(file.size(src(k)))) {
    list(file = FILES[[k]], action = "cropped", reason = sprintf("the header and the rows of FOV %d", FOV),
         bytes_source = bytes, bytes_fixture = unname(file.size(file.path(OUT, FILES[[k]]))))
}
dropped <- function(file, bytes, reason) {
    list(file = file, action = "dropped", reason = reason, bytes_source = bytes, bytes_fixture = 0L)
}

manifest <- list(
    schema_version = "1",
    fixture_name = NAME,
    created = format(STAMP, "%Y-%m-%dT%H:%M:%S%z"),
    source = list(
        technology = "cosmx",
        organism = "human",
        tissue = "colon cancer",
        preservation = "FFPE",
        dataset = "CosMx Human Whole Transcriptome colon (colon_discovery)",
        run_id = "S0",
        url = SOURCE_URL,
        software = list(name = "AtoMx SIP", version = "3.10.5"),
        panel = "CosMx Human Whole Transcriptome Panel",
        polygons = sprintf("S0-polygons.csv.gz as reissued by Bruker on 2026-11-17 (md5 %s)", POLY_MD5)),
    crop = list(
        method = paste("one whole field of view: every row whose fov column is the kept FOV, so no cell,",
                       "polygon or transcript is cut at an edge. The window is the FOV tile"),
        window = win,
        translation = NA,
        fov = FOV,
        fov_size_px = FOV_PX),
    counts = counts,
    deviations = c(
        sprintf(paste("every flat file keeps its header and the rows of FOV %d and is re-compressed (gzip -9 -n);",
                      "rows are unchanged apart from the renamed targets below"), FOV),
        sprintf(paste("in %s, %d rows have their target renamed %s, the spelling of the expression matrix's",
                      "columns, so every transcript's target is a matrix feature"), FILES[["tx"]], n_renamed,
                paste(names(RENAME), RENAME, sep = " -> ", collapse = " and "))),
    files = list(
        cropped("expr"), cropped("meta"), cropped("poly"), cropped("fovpos"), cropped("tx", TX_BYTES),
        dropped("Napari.zip", 68761369125, "the full run's Napari viewer project, with its images"),
        dropped("md5sums.txt", 329L, "checksums of the full-run files")),
    script = list(
        repo = REPO,
        files = list(list(path = file.path("crops", NAME, basename(SELF)),
                          sha256 = paste0(openssl::sha256(file(SELF)))))))

writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null"),
           file.path(OUT, "crop_manifest.json"))

# zip writes local mtimes and entries in the order given: pin both. The files sit at the
# archive root, as in the earlier version of this dataset
entries <- sort(list.files(OUT), method = "radix")
Sys.setFileTime(file.path(OUT, entries), STAMP)
Sys.setenv(TZ = "UTC")
owd <- setwd(OUT)
status <- system2("zip", c("-X", "-q", shQuote(ZIP), "-@"), input = entries)
setwd(owd)
stopifnot(status == 0L)
msg("zip ", file.size(ZIP), " bytes, sha256 ", paste0(openssl::sha256(file(ZIP))))
