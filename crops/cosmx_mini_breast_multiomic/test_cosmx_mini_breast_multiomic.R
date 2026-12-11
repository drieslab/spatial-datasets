#!/usr/bin/env Rscript
# Accept cosmx_mini_breast_multiomic: its files and counts against
# crop_manifest.json, the transcripts against the matrix and the polygons, the
# CosMx reader on RNA and protein together in microns, the composite images
# under their cells, and a weighted nearest neighbor integration of the two with
# its clusters.
#
#   COSMX_MINI_DIR=/path/to/cosmx_mini_breast_multiomic \
#     Rscript test_cosmx_mini_breast_multiomic.R
#
# Needs Giotto 4.3.11 or later (giotto-suite/Giotto#1433: micron = TRUE scales
# the polygon file's outlines).
# COSMX_TEST_TRANSCRIPTS=1 also reads the first FOV's transcripts in memory.

suppressPackageStartupMessages({
    library(Giotto)
    library(data.table)
})
options(giotto.use_conda = FALSE, giotto.no_python_warn = TRUE)

DIR <- normalizePath(
    Sys.getenv("COSMX_MINI_DIR", "cosmx_mini_breast_multiomic"),
    mustWork = TRUE
)
RNA <- file.path(DIR, "rna")
PROT <- file.path(DIR, "protein")
m <- jsonlite::fromJSON(file.path(DIR, "crop_manifest.json"),
                        simplifyVector = FALSE)
n <- m$counts
fovs <- unlist(m$crop$fovs)
w <- m$crop$window

res <- new.env()
res$fails <- character()
res$n <- 0L
check <- function(ok, what) {
    res$n <- res$n + 1L
    if (!isTRUE(ok)) res$fails <- c(res$fails, what)
}
t0 <- Sys.time()
msg <- function(...) {
    secs <- as.numeric(Sys.time() - t0, units = "secs")
    cat(sprintf("[%5.1f s] ", secs), ..., "\n", sep = "")
}

for (f in m$files) {
    if (identical(f$action, "dropped")) next
    p <- file.path(DIR, f$file)
    size <- if (endsWith(f$file, "/")) {
        sum(file.size(list.files(p, full.names = TRUE)))
    } else {
        unname(file.size(p))
    }
    check(isTRUE(size == f$bytes_fixture),
          sprintf("%s is %s bytes, the manifest says %s", f$file, size,
                  f$bytes_fixture))
}
total <- sum(file.size(list.files(DIR, recursive = TRUE, full.names = TRUE)))
check(total <= 50e6, sprintf("the fixture is %.1f MB, over 50 MB", total / 1e6))

read_csv <- function(dir, file, ...) fread(file.path(dir, file), ...)
expr_feats <- function(dir) {
    setdiff(names(read_csv(dir, "BreastCancer_exprMat_file.csv.gz",
                           nrows = 0L)),
            c("fov", "cell_ID"))
}
rna <- read_csv(RNA, "BreastCancer_exprMat_file.csv.gz")
rna_feats <- setdiff(names(rna), c("fov", "cell_ID"))
meta <- read_csv(RNA, "BreastCancer_metadata_file.csv.gz",
                 select = c("fov", "cell_ID", "CenterX_local_px",
                            "CenterY_local_px", "CenterX_global_px",
                            "CenterY_global_px"))
prot <- read_csv(PROT, "BreastCancer_exprMat_file.csv.gz",
                 select = c("fov", "cell_ID"))
poly <- read_csv(RNA, "BreastCancer-polygons.csv.gz")
tx <- read_csv(RNA, "BreastCancer_tx_file.csv.gz",
               select = c("fov", "cell_ID", "x_global_px", "y_global_px",
                          "target"))
inside <- function(d) {
    all(d$x_global_px >= w$x_min, d$x_global_px <= w$x_max,
        d$y_global_px >= w$y_min, d$y_global_px <= w$y_max)
}
pf <- expr_feats(PROT)
counted <- list(
    cells = nrow(rna),
    features = length(rna_feats),
    transcripts = nrow(tx),
    fovs = length(unique(rna$fov)),
    cells_protein = nrow(prot),
    cells_with_polygon = uniqueN(poly, by = c("fov", "cellID")),
    polygon_vertices = nrow(poly),
    features_protein = length(pf),
    protein_targets = sum(!startsWith(pf, "Channel-") & !grepl("IgG", pf)),
    protein_isotype_controls = sum(grepl("IgG", pf)),
    protein_stain_channels = sum(startsWith(pf, "Channel-")),
    transcripts_outside_cells = sum(tx$cell_ID == 0L),
    images = length(list.files(file.path(RNA, "CellComposite"),
                               pattern = "\\.jpg$"))
)
for (k in names(counted)) {
    check(identical(as.numeric(counted[[k]]), as.numeric(n[[k]])),
          sprintf("counts$%s: %s in the files, %s in the manifest", k,
                  counted[[k]], n[[k]]))
}
check(all(c(rna$fov, prot$fov, poly$fov, tx$fov) %in% fovs),
      "rows outside the kept FOVs")
check(inside(tx) && inside(poly), "coordinates outside crop$window")
check(all(tx$target %in% rna_feats),
      "transcript targets that are not RNA matrix features")
per_cell <- merge(
    data.table(fov = rna$fov, cell_ID = rna$cell_ID,
               matrix = rowSums(as.matrix(rna[, ..rna_feats]))),
    tx[cell_ID > 0L, .(transcripts = .N), by = .(fov, cell_ID)],
    by = c("fov", "cell_ID"), all.x = TRUE
)
per_cell[is.na(transcripts), transcripts := 0L]
check(all(per_cell$matrix == per_cell$transcripts),
      "a cell's assigned transcripts do not add up to its RNA row")
tx_first_fov <- sum(tx$fov == fovs[[1]])
rm(rna, per_cell)
msg("files and counts")

# the vendor's transcript assignment reaches a median 0.6 um past the
# outlines, so 93% fall inside here
mid <- poly[, .(lx = (min(x_local_px) + max(x_local_px)) / 2,
                ly = (min(y_local_px) + max(y_local_px)) / 2,
                gx = (min(x_global_px) + max(x_global_px)) / 2,
                gy = (min(y_global_px) + max(y_global_px)) / 2),
            by = .(fov, cellID)]
mid <- merge(mid, meta, by.x = c("fov", "cellID"), by.y = c("fov", "cell_ID"))
off_local <- median(mid[, sqrt((lx - CenterX_local_px)^2 +
                               (ly - CenterY_local_px)^2)])
off_global <- median(mid[, sqrt((gx - CenterX_global_px)^2 +
                                (gy - CenterY_global_px)^2)])
check(nrow(mid) == n$cells && off_local < 5 && off_global < 20,
      sprintf(paste("polygons: median %.1f px (local) and %.1f px (global)",
                    "from the metadata centres"), off_local, off_global))
key <- poly[, paste(fov, cellID)]
ids <- unique(key)
v <- terra::vect(as.matrix(data.table(id = match(key, ids), part = 1,
                                      x = poly$x_global_px,
                                      y = poly$y_global_px, hole = 0)),
                 type = "polygons")
v$cell <- ids
assigned <- tx[cell_ID > 0L]
hit <- as.data.table(terra::extract(
    v,
    terra::vect(as.matrix(assigned[, .(x_global_px, y_global_px)]),
                type = "points")
))
in_own <- hit[, .(own = any(cell == paste(assigned$fov[id.y],
                                          assigned$cell_ID[id.y]),
                            na.rm = TRUE)),
              by = id.y]
share_own <- mean(in_own$own)
check(share_own >= 0.90,
      sprintf("polygons: %.1f%% of assigned transcripts inside their own cell",
              100 * share_own))
rm(tx, poly, assigned, hit, in_own)
invisible(gc())
msg("polygons: ", round(100 * share_own, 1),
    "% of assigned transcripts inside their own cell, centres ",
    round(off_local, 1), " / ", round(off_global, 1), " px")

g <- createGiottoCosMxObject(
    cosmx_dir        = RNA,
    protein_dir      = PROT,
    slide            = 1,
    version          = "v6",
    micron           = TRUE,
    poly_pref        = "csv",
    feat_type        = c("rna", "negprobes", "falsecode"),
    split_keyword    = list("^Negative", "^SystemControl"),
    load_expression  = TRUE,
    load_transcripts = FALSE,
    load_images      = NULL,
    verbose          = FALSE)
n_feats <- function(ft) length(featIDs(g, feat_type = ft))
check(length(spatIDs(g)) == n$cells_rna_protein_polygon,
      sprintf("reader: %d cells, expected %d", length(spatIDs(g)),
              n$cells_rna_protein_polygon))
check(sum(vapply(c("rna", "negprobes", "falsecode"), n_feats, 1L)) ==
          n$features,
      "reader: rna + negprobes + falsecode differ from counts$features")
check(n_feats("protein") == n$protein_targets &&
          n_feats("protein_neg") == n$protein_isotype_controls,
      sprintf(paste("reader: %d protein and %d protein_neg features,",
                    "expected %d and %d"),
              n_feats("protein"), n_feats("protein_neg"), n$protein_targets,
              n$protein_isotype_controls))
msg("reader: ", length(spatIDs(g)), " cells, ", n_feats("rna"), " genes, ",
    n_feats("protein"), " proteins")

reader <- importCosMx(cosmx_dir = RNA, slide = 1, version = "v6",
                      micron = TRUE)
locs <- merge(
    getSpatialLocations(g, output = "data.table"),
    meta[, .(cell_ID = sprintf("c_1_%d_%d", fov, cell_ID), fov,
             mx = CenterX_global_px * reader$px2um,
             my = CenterY_global_px * reader$px2um)],
    by = "cell_ID"
)
off_um <- median(locs[, sqrt((sdimx - mx)^2 + (sdimy - my)^2)])
check(nrow(locs) == length(spatIDs(g)) && off_um < 2,
      sprintf("reader: cells a median %.1f um from the metadata centres in um",
              off_um))
msg("reader: cells a median ", round(off_um, 2),
    " um from the metadata centres in microns")

for (f in fovs) {
    reader$fovs <- f
    imgs <- reader$load_images(verbose = FALSE)
    on_img <- 0
    if (length(imgs) == 1L && inherits(imgs[[1]], "giottoLargeImage")) {
        e <- ext(imgs[[1]])
        on_img <- locs[fov == f, mean(sdimx >= e$xmin & sdimx <= e$xmax &
                                          sdimy >= e$ymin & sdimy <= e$ymax)]
    }
    check(on_img == 1,
          sprintf("images: FOV %d gives %d images, %.0f%% of its cells on one",
                  f, length(imgs), 100 * on_img))
}
msg("images: one per FOV, under all its cells")

if (nzchar(Sys.getenv("COSMX_TEST_TRANSCRIPTS"))) {
    reader$fovs <- fovs[[1]]
    pts <- reader$load_transcripts(verbose = FALSE)
    n_pts <- sum(vapply(pts, function(p) nrow(p[]), 1))
    check(n_pts == tx_first_fov,
          sprintf("transcripts: FOV %d gives %s, the file has %s", fovs[[1]],
                  n_pts, tx_first_fov))
    rm(pts)
    invisible(gc())
    msg("transcripts")
}

g <- filterGiotto(g, feat_type = "rna", expression_threshold = 1,
                  feat_det_in_min_cells = 10, min_det_feats_per_cell = 100,
                  verbose = FALSE)
g <- normalizeGiotto(g, feat_type = "rna", scalefactor = 6000, verbose = FALSE)
g <- normalizeGiotto(g, feat_type = "protein", norm_methods = "clr",
                     verbose = FALSE)
g <- calculateHVF(g, feat_type = "rna", method = "var_p_resid",
                  n_top_feats = 2000, show_plot = FALSE, save_plot = FALSE,
                  return_plot = FALSE, verbose = FALSE)
g <- runPCA(g, feat_type = "rna", feats_to_use = "hvf", ncp = 30,
            name = "rna.pca", verbose = FALSE)
g <- runPCA(g, feat_type = "protein", feats_to_use = NULL, ncp = 30,
            name = "protein.pca", verbose = FALSE)
for (ft in c("rna", "protein")) {
    g <- createNearestNetwork(g, feat_type = ft, type = "kNN",
                              dim_reduction_name = paste0(ft, ".pca"),
                              dimensions_to_use = 1:30, k = 20,
                              verbose = FALSE)
}
g <- runWNN(g, feat_types = c("rna", "protein"),
            reduction_methods = c("pca", "pca"),
            reduction_names = c("rna.pca", "protein.pca"), k = 20,
            w_names = c("w_rna", "w_protein"), graph = "knn",
            integrated_network_name = "wnn", integrated_snn = "giotto")
g <- doLeidenCluster(g, feat_type = "rna", nn_network_to_use = "sNN",
                     network_name = "wnn", resolution = 1, name = "leiden_wnn")
g <- runIntegratedUMAP(g, feat_types = c("rna", "protein"), graph = "knn",
                       network_name = "wnn")
wt <- vapply(c("rna", "protein"), function(ft) {
    unlist(getMultiomics(g, feat_type = "rna_protein",
                         integration_method = "WNN",
                         result_name = paste0("w_", ft)))
}, numeric(length(spatIDs(g))))
umap <- getDimReduction(g, feat_type = "rna", reduction_method = "umap",
                        name = "integrated.umap", output = "matrix")
check(all(is.finite(wt)) && all(abs(rowSums(wt) - 1) < 1e-8),
      "WNN: modality weights do not sum to 1")
check(identical(dim(umap), c(length(spatIDs(g)), 2L)) &&
          all(is.finite(umap)),
      "WNN: integrated UMAP")
n_clus <- uniqueN(pDataDT(g, feat_type = "rna")$leiden_wnn)
check(n_clus >= 3, sprintf("WNN: %d integrated clusters", n_clus))
msg("integration: ", length(spatIDs(g)), " cells, median RNA weight ",
    round(median(wt[, "rna"]), 3), ", ", n_clus, " integrated clusters")

if (length(res$fails)) {
    cat(paste0("FAIL ", res$fails), sep = "\n")
    quit(status = 1L)
}
cat(sprintf("OK %s: %d checks\n", m$fixture_name, res$n))
