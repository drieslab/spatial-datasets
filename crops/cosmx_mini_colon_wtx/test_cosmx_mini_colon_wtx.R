#!/usr/bin/env Rscript
# Accept cosmx_mini_colon_wtx: its files and counts against crop_manifest.json,
# the transcripts against the matrix and the polygons, the CosMx reader with the
# transcript overlap, and a short clustering run.
#
#   COSMX_MINI_DIR=/path/to/cosmx_mini_colon_wtx Rscript test_cosmx_mini_colon_wtx.R

suppressPackageStartupMessages({
    library(Giotto)
    library(data.table)
})
options(giotto.use_conda = FALSE, giotto.no_python_warn = TRUE)

DIR <- normalizePath(Sys.getenv("COSMX_MINI_DIR", "cosmx_mini_colon_wtx"), mustWork = TRUE)
m <- jsonlite::fromJSON(file.path(DIR, "crop_manifest.json"), simplifyVector = FALSE)
n <- m$counts
w <- m$crop$window

fails <- character()
n_checks <- 0L
check <- function(ok, what) {
    n_checks <<- n_checks + 1L
    if (!isTRUE(ok)) fails <<- c(fails, what)
}
t0 <- Sys.time()
msg <- function(...) cat(sprintf("[%5.1f s] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

for (f in m$files) {
    if (identical(f$action, "dropped")) next
    size <- unname(file.size(file.path(DIR, f$file)))
    check(isTRUE(size == f$bytes_fixture), sprintf("%s is %s bytes, the manifest says %s", f$file, size,
                                                   f$bytes_fixture))
}
total <- sum(file.size(list.files(DIR, full.names = TRUE)))
check(total <= 50e6, sprintf("the fixture is %.1f MB, over 50 MB", total / 1e6))

rd <- function(f, ...) fread(file.path(DIR, f), ...)
expr <- rd("S0_exprMat_file.csv.gz")
feats <- setdiff(names(expr), c("fov", "cell_ID"))
meta <- rd("S0_metadata_file.csv.gz", select = c("cell_ID", "CenterX_local_px", "CenterY_local_px",
                                                 "CenterX_global_px", "CenterY_global_px"))
poly <- rd("S0-polygons.csv.gz", select = c("cellID", "x_local_px", "y_local_px", "x_global_px", "y_global_px"))
tx <- rd("S0_tx_file.csv.gz", select = c("fov", "cell_ID", "x_global_px", "y_global_px", "target"))
inside <- function(d) all(d$x_global_px >= w$x_min, d$x_global_px <= w$x_max,
                          d$y_global_px >= w$y_min, d$y_global_px <= w$y_max)
counted <- list(
    cells = nrow(expr),
    features = length(feats),
    transcripts = nrow(tx),
    fovs = uniqueN(tx$fov),
    cells_with_polygon = uniqueN(poly$cellID),
    polygon_vertices = nrow(poly),
    transcripts_outside_cells = sum(tx$cell_ID == 0L))
for (k in names(counted)) {
    check(identical(as.numeric(counted[[k]]), as.numeric(n[[k]])),
          sprintf("counts$%s: %s in the files, %s in the manifest", k, counted[[k]], n[[k]]))
}
check(all(tx$fov == m$crop$fov) && all(expr$fov == m$crop$fov), "rows outside the kept FOV")
check(inside(tx) && inside(poly), "coordinates outside crop$window")
check(all(tx$target %in% feats), "transcript targets that are not matrix features")
per_cell <- merge(data.table(cell_ID = expr$cell_ID, matrix = rowSums(as.matrix(expr[, ..feats]))),
                  tx[cell_ID > 0L, .(transcripts = .N), by = cell_ID], by = "cell_ID", all = TRUE)
check(isTRUE(all(per_cell$matrix == per_cell$transcripts)),
      "a cell's assigned transcripts do not add up to its matrix row")
msg("files and counts")

# where the polygon file is right, each polygon sits on its cell's metadata centre in both coordinate
# systems and holds the transcripts the vendor assigned to that cell
mid <- poly[, .(lx = (min(x_local_px) + max(x_local_px)) / 2, ly = (min(y_local_px) + max(y_local_px)) / 2,
                gx = (min(x_global_px) + max(x_global_px)) / 2, gy = (min(y_global_px) + max(y_global_px)) / 2),
            by = cellID]
mid <- merge(mid, meta, by.x = "cellID", by.y = "cell_ID")
off_local <- median(mid[, sqrt((lx - CenterX_local_px)^2 + (ly - CenterY_local_px)^2)])
off_global <- median(mid[, sqrt((gx - CenterX_global_px)^2 + (gy - CenterY_global_px)^2)])
check(nrow(mid) == n$cells && off_local < 5 && off_global < 20,
      sprintf("polygons: median %.1f px (local) and %.1f px (global) from the metadata centres", off_local,
              off_global))
ids <- unique(poly$cellID)
v <- terra::vect(as.matrix(poly[, .(id = match(cellID, ids), part = 1, x = x_global_px, y = y_global_px, hole = 0)]),
                 type = "polygons")
v$cell_ID <- ids
assigned <- tx[cell_ID > 0L]
hit <- as.data.table(terra::extract(v, terra::vect(as.matrix(assigned[, .(x_global_px, y_global_px)]),
                                                   type = "points")))
in_own <- hit[, .(own = any(cell_ID == assigned$cell_ID[id.y], na.rm = TRUE)), by = id.y]
share_own <- mean(in_own$own)
check(share_own >= 0.95, sprintf("polygons: %.1f%% of assigned transcripts inside their own cell", 100 * share_own))
rm(tx, assigned, hit, in_own)
invisible(gc())
msg("polygons: ", round(100 * share_own, 1), "% of assigned transcripts inside their own cell, centres ",
    round(off_local, 1), " / ", round(off_global, 1), " px")

g <- createGiottoCosMxObject(
    cosmx_dir        = DIR,
    slide            = 1,
    feat_type        = c("rna", "negprobes", "falsecode"),
    split_keyword    = list("^Negative", "^SystemControl"),
    poly_pref        = "csv",
    load_expression  = TRUE,
    load_cellmeta    = TRUE,
    load_transcripts = TRUE,
    load_images      = NULL,
    instructions     = createGiottoInstructions(save_plot = FALSE, show_plot = FALSE, return_plot = FALSE),
    verbose          = FALSE)
fts <- c("rna", "negprobes", "falsecode")
n_pts <- sum(vapply(fts, function(ft) nrow(getFeatureInfo(g, feat_type = ft, return_giottoPoints = TRUE)[]), 1))
check(length(spatIDs(g)) == n$cells, sprintf("reader: %d cells, expected %d", length(spatIDs(g)), n$cells))
check(sum(vapply(fts, function(ft) length(featIDs(g, feat_type = ft)), 1L)) == n$features,
      "reader: rna + negprobes + falsecode features differ from counts$features")
check(n_pts == n$transcripts, sprintf("reader: %s transcripts, expected %s", n_pts, n$transcripts))
msg("reader: ", length(spatIDs(g)), " cells, ", n_pts, " transcripts")

g <- calculateOverlap(g, spat_info = "cell", feat_info = "rna", verbose = FALSE)
g <- overlapToMatrix(g, spat_info = "cell", feat_info = "rna", name = "overlap")
vendor <- getExpression(g, values = "raw", output = "matrix")
derived <- getExpression(g, values = "overlap", output = "matrix")[rownames(vendor), colnames(vendor)]
r <- cor(Matrix::colSums(vendor), Matrix::colSums(derived))
check(r >= 0.95, sprintf("overlap: per-cell counts from the polygons correlate %.3f with the vendor's", r))
msg("overlap: correlation ", round(r, 3))

g <- filterGiotto(g, expression_threshold = 1, feat_det_in_min_cells = 10, min_det_feats_per_cell = 100,
                  verbose = FALSE)
g <- normalizeGiotto(g, scalefactor = 6000, verbose = FALSE)
g <- runPCA(g, feats_to_use = NULL, ncp = 20, verbose = FALSE)
g <- createNearestNetwork(g, dimensions_to_use = 1:20, k = 15, verbose = FALSE)
g <- doLeidenCluster(g, resolution = 0.6, name = "leiden_clus")
n_clus <- uniqueN(pDataDT(g)$leiden_clus)
check(n_clus >= 3, sprintf("clustering: %d clusters", n_clus))
msg("clustering: ", length(spatIDs(g)), " cells, ", n_clus, " clusters")

if (length(fails)) {
    cat(paste0("FAIL ", fails), sep = "\n")
    quit(status = 1L)
}
cat(sprintf("OK %s: %d checks\n", m$fixture_name, n_checks))
