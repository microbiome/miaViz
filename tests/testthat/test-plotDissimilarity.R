test_that("plotDissimilarity", {
    tse <- makeTSE(nrow = 10, ncol = 5)
    colData(tse)[["group"]] <- c("a", "a", "b", "b", "b")
    metadata(tse)[["diss"]] <- dist(t(assay(tse)))
    p <- plotDissimilarity(tse, "diss")
    expect_s3_class(p, "ggplot")
    # One row per pair of samples
    expect_equal(nrow(p$data), 5 * 5)
    # Rows and columns split by sample variable, panels sized by number of
    # samples
    p <- plotDissimilarity(tse, "diss", col.var = "group")
    expect_equal(as.character(p$data$group),
        tse$group[match(p$data$SampleID, colnames(tse))])
    expect_equal(as.character(p$data$group_row),
        tse$group[match(p$data$FeatureID, colnames(tse))])
    expect_equal(p$facet$params$space_free$x, TRUE)
    expect_equal(p$facet$params$space_free$y, TRUE)
    expect_no_error(ggplot2::ggplot_build(p))
    # Without sample names, samples are assumed to be in the order of x
    d <- metadata(tse)[["diss"]]
    attr(d, "Labels") <- NULL
    metadata(tse)[["nolab"]] <- d
    p <- plotDissimilarity(tse, "nolab", col.var = "group")
    expect_setequal(as.character(p$data$SampleID), colnames(tse))
    # Wrong input
    expect_error(plotDissimilarity(tse, "wrong"))
    expect_error(plotDissimilarity(tse, "diss", col.var = "wrong"))
    metadata(tse)[["mat"]] <- as.matrix(metadata(tse)[["diss"]])
    expect_error(plotDissimilarity(tse, "mat"), "dist")
    # Number of samples must match
    expect_error(plotDissimilarity(tse[, 1:4], "diss"), "ncol")
    # Sample names must match
    d <- metadata(tse)[["diss"]]
    attr(d, "Labels") <- paste0("x", 1:5)
    metadata(tse)[["badlab"]] <- d
    expect_error(plotDissimilarity(tse, "badlab"), "colnames")
})

test_that("plotDissimilarity sorts samples", {
    skip_if_not_installed("seriation")
    tse <- makeTSE(nrow = 10, ncol = 6)
    metadata(tse)[["diss"]] <- dist(t(assay(tse)))
    d <- metadata(tse)[["diss"]]
    # Same order on both axes
    p <- plotDissimilarity(tse, "diss")
    ord <- labels(d)[getHeatmapOrder(d, method = "MDS_angle")]
    expect_identical(levels(p$data$SampleID), ord)
    expect_identical(levels(p$data$FeatureID), ord)
    p <- plotDissimilarity(tse, "diss", sort.method = "OLO")
    ord <- labels(d)[getHeatmapOrder(d, method = "OLO")]
    expect_identical(levels(p$data$SampleID), ord)
    # Without sorting, samples follow the order of x
    tse <- tse[, rev(colnames(tse))]
    p <- plotDissimilarity(tse, "diss", sort.method = NULL)
    expect_identical(levels(p$data$SampleID), colnames(tse))
    expect_identical(levels(p$data$FeatureID), colnames(tse))
    expect_error(plotDissimilarity(tse, "diss", sort.method = mean))
})

test_that("plotDissimilarity supports separate row and column sorting", {
    skip_if_not_installed("seriation")
    tse <- makeTSE(nrow = 10, ncol = 6)
    d <- dist(t(assay(tse)))
    metadata(tse)[["diss"]] <- d
    p <- plotDissimilarity(tse, "diss", sort.cols = "OLO")
    expect_identical(
        levels(p$data$FeatureID), labels(d)[getHeatmapOrder(d)])
    expect_identical(
        levels(p$data$SampleID),
        labels(d)[getHeatmapOrder(d, method = "OLO")])
    p <- plotDissimilarity(tse, "diss", sort.rows = NULL)
    expect_identical(levels(p$data$FeatureID), colnames(tse))
    expect_error(plotDissimilarity(tse, "diss", sort.cols = mean), "sort.cols")
})

test_that("plotDissimilarity draws an upward-pointing triangle", {
    tse <- makeTSE(nrow = 10, ncol = 5)
    colData(tse)[["group"]] <- c("a", "a", "b", "b", "b")
    d <- dist(t(assay(tse)))
    metadata(tse)[["diss"]] <- d
    n <- ncol(tse)
    p <- plotDissimilarity(tse, "diss", triangle = TRUE, sort.method = NULL)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
    # Each pair once, without the diagonal; four corners per cell
    cells <- unique(p$data[, c("id", "FeatureID", "SampleID",
        "Dissimilarity")])
    expect_equal(nrow(cells), n * (n - 1) / 2)
    expect_equal(nrow(p$data), 4 * n * (n - 1) / 2)
    # Values match the dissimilarity matrix
    mat <- as.matrix(d)
    expect_equal(cells$Dissimilarity,
        mat[cbind(as.character(cells$FeatureID),
            as.character(cells$SampleID))])
    # Cell (i, j) is centred at ((i + j) / 2, (j - i) / 2): the tip is the
    # first sample against the last
    tip <- p$data[p$data$y == max(p$data$y), ]
    expect_equal(as.character(tip$FeatureID), colnames(tse)[1])
    expect_equal(as.character(tip$SampleID), colnames(tse)[n])
    expect_equal(min(p$data$y), 0)
    # Labels along the base by default
    expect_equal(p$scales$get_scales("x")$labels, colnames(tse))
    # User-supplied labs() override the legend title
    p2 <- p + ggplot2::labs(fill = "Bray")
    expect_equal(p2$labels$fill, "Bray")
})

test_that("plotDissimilarity triangle label positions", {
    tse <- makeTSE(nrow = 10, ncol = 5)
    metadata(tse)[["diss"]] <- dist(t(assay(tse)))
    labs <- colnames(tse)
    p <- plotDissimilarity(tse, "diss", triangle = TRUE,
        label.position = "sides", sort.method = NULL)
    expect_no_error(ggplot2::ggplot_build(p))
    text <- Filter(function(l) inherits(l$geom, "GeomText"), p$layers)
    expect_length(text, 2)
    # Columns 2..n end on the left edge, rows 1..n-1 on the right edge
    expect_equal(text[[1]]$data$label, labs[-1])
    expect_equal(text[[2]]$data$label, labs[-length(labs)])
    expect_null(p$scales$get_scales("x")$breaks)
    p <- plotDissimilarity(tse, "diss", triangle = TRUE,
        label.position = "none")
    expect_length(
        Filter(function(l) inherits(l$geom, "GeomText"), p$layers), 0)
    expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plotDissimilarity triangle uses the same order on both axes", {
    skip_if_not_installed("seriation")
    tse <- makeTSE(nrow = 10, ncol = 6)
    d <- dist(t(assay(tse)))
    metadata(tse)[["diss"]] <- d
    p <- plotDissimilarity(tse, "diss", triangle = TRUE, sort.method = "OLO")
    ord <- labels(d)[getHeatmapOrder(d, method = "OLO")]
    expect_identical(levels(p$data$FeatureID), ord)
    expect_identical(levels(p$data$SampleID), ord)
    expect_equal(p$scales$get_scales("x")$labels, ord)
})

test_that("plotDissimilarity triangle input checks", {
    tse <- makeTSE(nrow = 10, ncol = 5)
    colData(tse)[["group"]] <- c("a", "a", "b", "b", "b")
    metadata(tse)[["diss"]] <- dist(t(assay(tse)))
    expect_error(plotDissimilarity(tse, "diss", triangle = "yes"),
        "triangle")
    expect_error(plotDissimilarity(tse, "diss", triangle = NA), "triangle")
    expect_error(plotDissimilarity(tse, "diss", triangle = TRUE,
        label.position = "top"), "label.position")
    expect_error(plotDissimilarity(tse, "diss", label.position = c("bottom",
        "sides")), "label.position")
    expect_error(plotDissimilarity(tse, "diss", triangle = TRUE,
        col.var = "group"), "col.var")
    expect_error(plotDissimilarity(tse, "diss", triangle = TRUE,
        sort.cols = "OLO"), "sort.method")
    tse1 <- tse[, 1]
    metadata(tse1)[["diss"]] <- dist(t(assay(tse1)))
    expect_error(plotDissimilarity(tse1, "diss", triangle = TRUE),
        "two samples")
})
