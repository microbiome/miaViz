#' @name
#' plotHeatmap
#'
#' @title
#' Visualize assay values as a heatmap
#'
#' @description
#' Creates a heatmap from an assay stored in a
#' \code{SummarizedExperiment} or
#' \code{TreeSummarizedExperiment}. Features are shown as rows and
#' samples as columns.
#'
#' @details
#' \code{plotHeatmap} visualizes values from an assay as a heatmap. Values
#' can be optionally centered and/or scaled across samples for each feature,
#' which is useful for highlighting relative abundance patterns rather than
#' absolute abundances.
#'
#' Additional variables from \code{rowData(x)} and \code{colData(x)} can be
#' used to facet the heatmap. When multiple row or column variables are
#' provided, nested facets are created using
#' \pkg{ggh4x}.
#'
#' For \code{TreeSummarizedExperiment} objects, a row tree can be displayed
#' alongside the heatmap. When a tree is shown, only leaf nodes are plotted
#' and the heatmap rows are reordered to match the tree tip order.
#'
#' Rows and columns are shown in the order they appear in \code{x}. They can
#' be sorted with \code{sort.method} so that similar features and similar
#' samples are placed next to each other. The same method is used for both
#' rows and columns. The order is determined with
#' \code{\link{getHeatmapOrder}} from the plotted values, i.e., after optional
#' scaling and centering. Within facets, the same order is preserved. When the
#' row tree is shown, rows follow the tree and only columns are sorted.
#'
#' Column labels are drawn vertically so that they stay readable when there
#' are many samples. The returned object is a \code{ggplot}, so the labels can
#' be changed afterwards, e.g., with
#' \code{+ theme(axis.text.x = element_text(angle = 0))} or removed with
#' \code{+ theme(axis.text.x = element_blank())}.
#'
#' @return
#' A \code{ggplot2} object. If \code{show.tree = TRUE}, the returned object is
#' a combined \code{patchwork} object containing the row tree and the heatmap.
#'
#' @inheritParams plotAbundance
#'
#' @param row.var \code{NULL} or \code{character vector}. Variables from
#' \code{rowData(x)} used for row facetting.
#' (Default: \code{NULL})
#'
#' @param col.var \code{NULL} or \code{character vector}. Variables from
#' \code{colData(x)} used for column facetting.
#' (Default: \code{NULL})
#'
#' @param scale \code{Logical scalar}. Should assay values be scaled for each
#' feature across samples?
#' (Default: \code{FALSE})
#'
#' @param center \code{Logical scalar}. Should assay values be centered for
#' each feature across samples?
#' (Default: \code{FALSE})
#'
#' @param sort.method \code{NULL}, \code{Character scalar} or
#' \code{BlusterParam} object. Specifies the method used to sort rows and
#' columns, e.g., a seriation method such as \code{"PCA_angle"} or
#' \code{"Heatmap"}. See \code{\link{getHeatmapOrder}} for details. If
#' \code{NULL}, rows and columns are not sorted. (Default: \code{NULL})
#'
#' @param tree.name \code{Character scalar}. Name of the row tree to display
#' when \code{x} is a \code{TreeSummarizedExperiment}.
#' (Default: \code{"phylo"})
#'
#' @param show.tree \code{Logical scalar}. Should the row tree be displayed?
#' Only available for \code{TreeSummarizedExperiment}.
#' (Default: \code{TRUE})
#'
#' @param ... Additional parameters controlling the visualization. When
#' \code{show.tree = TRUE}, additional arguments are passed to
#' \code{\link{plotRowTree}} to control the appearance of the tree.
#' Additional parameters include, for example:
#' \itemize{
#'   \item \code{scales}: Facet scaling passed to
#'   \code{ggplot2::facet_grid()} or
#'   \code{ggh4x::facet_nested()}.
#'   (Default: \code{"free"})
#'   \item \code{space}: Facet panel sizes passed to
#'   \code{ggplot2::facet_grid()} or
#'   \code{ggh4x::facet_nested()}. With \code{"free"}, panels are sized by
#'   their number of rows and columns so that all cells are equal size.
#'   (Default: \code{"free"})
#'   \item \code{tree.width}: Relative width of the tree panel when
#'   \code{show.tree = TRUE}.
#'   (Default: \code{0.2})
#' }
#'
#' @examples
#' data(GlobalPatterns)
#' tse <- GlobalPatterns
#'
#' tse <- agglomerateByRank(tse, rank = "Class")
#' tse <- subsetBy(tse, rows = rowMeans(counts > 0) > 0.5, collapse = TRUE)
#'
#' # Plot raw counts
#' plotHeatmap(
#'     tse,
#'     assay.type = "counts"
#' )
#'
#' # Scale and center each feature
#' plotHeatmap(
#'     tse,
#'     assay.type = "counts",
#'     scale = TRUE,
#'     center = TRUE
#' )
#'
#' # Facet samples by metadata
#' plotHeatmap(
#'     tse,
#'     assay.type = "counts",
#'     col.var = "SampleType"
#' )
#'
#' # Sort features and samples with seriation
#' plotHeatmap(
#'     tse,
#'     assay.type = "counts",
#'     scale = TRUE,
#'     center = TRUE,
#'     sort.method = "PCA_angle"
#' )
#'
#' # Add a tree. Agglomeration drops the phylogenetic tree, so we add a tree
#' # based on the taxonomy.
#' tse <- addHierarchyTree(tse)
#' plotHeatmap(
#'     tse,
#'     assay.type = "counts",
#'     show.tree = TRUE
#' )
#'
#' @seealso
#' \code{\link[=plotRowTree]{plotRowTree}},
#' \code{\link[=getHeatmapOrder]{getHeatmapOrder}}
#'
NULL

#' @rdname plotHeatmap
#' @export
setMethod(
    "plotHeatmap",
    signature = c(x = "TreeSummarizedExperiment"),
    function(
        x,
        assay.type = NULL,
        row.var = NULL,
        col.var = NULL,
        scale = FALSE,
        center = FALSE,
        sort.method = NULL,
        tree.name = "phylo",
        show.tree = FALSE,
        ...
    ) {

        # Validate tree-related arguments
        if (!.is_a_bool(show.tree)) {
            stop("'show.tree' must be TRUE or FALSE.", call. = FALSE)
        }

        # Prepare the TreeSummarizedExperiment for plotting
        if (show.tree) {

            # Row facets are incompatible with the row tree
            if (!is.null(row.var)) {
                stop(
                    "'row.var' cannot be specified when 'show.tree = TRUE'.",
                    call. = FALSE
                )
            }

            # Check that the requested row tree is available
            .check_rowTree_present(tree.name, x)

            # Subset tree similarly what plotRowTree does, i.e., take only tips
            # that are in data.
            x <- subsetByLeaf(
                x,
                rowLeaf = rowLinks(x)[["nodeLab"]],
                whichRowTree = tree.name
            )

            # Create a tree plot that we will use to extract order. We have to
            # create a plot, because exact top-to-bottom ordering of tips is
            # determined when the tree is plotted. For example, branches can be
            # rotated around internal nodes without changing the tree.
            tree <- rowTree(x, tree.name)
            tree_plot <- ggtree(tree) + geom_tiplab()
            tree_data <- ggplot_build(tree_plot)
            tips <- tree_data[["data"]][[3]][, c("y", "label")]
            tips <- tips[order(tips[["y"]]), , drop = FALSE]

            tax_order <- match(
                tips[["label"]],
                rowLinks(x)[["nodeLab"]]
            )

            x <- x[tax_order, ]
        }

        # Create the heatmap using the SummarizedExperiment method
        p <- callNextMethod(
            x = x,
            assay.type = assay.type,
            row.var = row.var,
            col.var = col.var,
            scale = scale,
            center = center,
            sort.method = sort.method,
            # When the tree is shown, rows are ordered based on the tree
            show.tree = show.tree,
            ...
        )

        # Add the row tree to the heatmap
        if (show.tree) {
            p <- .add_row_tree_to_heatmap(
                tse = x,
                p = p,
                tree.name = tree.name,
                ...
            )
        }

        return(p)
    }
)


#' @rdname plotHeatmap
#' @export
setMethod(
    "plotHeatmap",
    signature = c(x = "SummarizedExperiment"),
    function(
        x,
        assay.type = NULL,
        row.var = NULL,
        col.var = NULL,
        scale = FALSE,
        center = FALSE,
        sort.method = NULL,
        ...
    ) {

        # Validate input
        .check_assay_present(assay.type, x)
        .check_metadata_variable(x, row.var, row = TRUE, multiple = TRUE)
        .check_metadata_variable(x, col.var, col = TRUE, multiple = TRUE)

        if (!.is_a_bool(scale)) {
            stop("'scale' must be TRUE or FALSE.", call. = FALSE)
        }

        if (!.is_a_bool(center)) {
            stop("'center' must be TRUE or FALSE.", call. = FALSE)
        }

        # Sort rows and columns
        x <- .sort_heatmap(
            tse = x,
            assay.type = assay.type,
            scale = scale,
            center = center,
            sort.method = sort.method,
            ...
        )

        # A variable used for both row and column facets would be duplicated
        # when the data is melted. Give it a distinct name on each axis.
        shared <- intersect(row.var, col.var)
        if (length(shared) > 0L) {
            i <- match(shared, colnames(rowData(x)))
            colnames(rowData(x))[i] <- paste0(shared, "_row")
            i <- match(shared, colnames(colData(x)))
            colnames(colData(x))[i] <- paste0(shared, "_col")
            row.var[row.var %in% shared] <- paste0(
                row.var[row.var %in% shared], "_row")
            col.var[col.var %in% shared] <- paste0(
                col.var[col.var %in% shared], "_col")
        }

        # Retrieve assay values together with the requested metadata
        df <- .get_heatmap_data(
            tse = x,
            assay.type = assay.type,
            row.var = row.var,
            col.var = col.var,
            scale = scale,
            center = center
        )

        # Update the legend title to reflect any transformation
        assay.name <- assay.type
        if (scale && center) {
            assay.type <- paste0(assay.type, " (scaled & centered)")
        } else if (scale) {
            assay.type <- paste0(assay.type, " (scaled)")
        } else if (center) {
            assay.type <- paste0(assay.type, " (centered)")
        }
        names(df)[names(df) == assay.name] <- assay.type

        # Create the heatmap
        p <- .plot_heatmap(
            df = df,
            fill = assay.type,
            scale = scale,
            ...
        )

        # Add row and/or column facets
        # No faceting requested
        if (!is.null(row.var) || !is.null(col.var)) {
            p <- .resolve_heatmap_facets(
                p = p,
                row.var = row.var,
                col.var = col.var,
                ...
            )
        }

        return(p)
    }
)

############################### HELPER FUNCTIONS ###############################

# Retrieve assay values together with the requested metadata.
#' @importFrom dplyr group_by mutate ungroup
.get_heatmap_data <- function(
        tse,
        assay.type,
        row.var = NULL,
        col.var = NULL,
        scale = FALSE,
        center = FALSE,
        ...
) {

    df <- meltSE(
        tse,
        assay.type = assay.type,
        add.row = row.var,
        add.col = col.var
    )

    # meltSE() orders factor levels alphabetically. Keep the order of the
    # object so that the heatmap follows sorting and the row tree.
    if (!is.null(rownames(tse))) {
        df[["FeatureID"]] <- factor(
            df[["FeatureID"]], levels = unique(rownames(tse)))
    }
    if (!is.null(colnames(tse))) {
        df[["SampleID"]] <- factor(
            df[["SampleID"]], levels = unique(colnames(tse)))
    }

    # Scale and/or center each feature across samples
    if (scale || center) {
        df <- df |>
            group_by(FeatureID) |>
            mutate(
                !!assay.type := as.numeric(
                    scale(
                        .data[[assay.type]],
                        center = center,
                        scale = scale
                    )
                )
            ) |>
            ungroup()
    }

    return(df)
}


# Sort rows and columns of the data based on the plotted values.
.sort_heatmap <- function(
        tse,
        assay.type,
        scale = FALSE,
        center = FALSE,
        sort.method = NULL,
        sort.rows = sort.method,
        sort.cols = sort.method,
        show.tree = FALSE,
        ...
) {

    # When the row tree is shown, rows follow the tree
    if (show.tree) {
        sort.rows <- NULL
    }

    # Nothing to sort
    if (is.null(sort.rows) && is.null(sort.cols)) {
        return(tse)
    }

    # Get the values that are plotted
    mat <- as.matrix(assay(tse, assay.type))
    if (scale || center) {
        mat <- t(scale(t(mat), center = center, scale = scale))
        # Features with zero variance produce NaNs when scaled
        mat[is.nan(mat)] <- 0
    }

    # Get the order of rows and columns
    row_order <- seq_len(nrow(tse))
    col_order <- seq_len(ncol(tse))
    if (!is.null(sort.rows)) {
        row_order <- .get_heatmap_order(
            mat, method = sort.rows, MARGIN = "rows")
    }
    if (!is.null(sort.cols)) {
        col_order <- .get_heatmap_order(
            mat, method = sort.cols, MARGIN = "cols")
    }

    tse <- tse[row_order, col_order]
    return(tse)
}


# Create the base heatmap.
#' @importFrom ggplot2 aes element_rect element_text geom_tile ggplot labs
#'     scale_fill_gradient2 theme theme_minimal waiver
.plot_heatmap <- function(
        df,
        fill,
        scale = FALSE,
        ...
) {

    # Create the heatmap
    p <- ggplot(
        df,
        aes(
            x = SampleID,
            y = FeatureID,
            fill = .data[[fill]]
        )
    ) +
        geom_tile(
            width = 0.95,
            height = 0.95,
            colour = "white",
            linewidth = 0.2
        )

    # Apply the heatmap theme
    p <- p +
        theme_minimal() +
        theme(
            strip.background = element_rect(
                fill = "white",
                colour = "black",
                linewidth = 0.5
            ),
            strip.text = element_text(
                face = "bold",
                colour = "black"
            ),
            # Column (sample) labels are drawn vertically so that they do not
            # overlap when there are many columns. This can be overridden by
            # adding theme(axis.text.x = ...) to the returned plot.
            axis.text.x = element_text(
                angle = 90,
                hjust = 1,
                vjust = 0.5
            )
        )

    # Remove axis titles. The legend title is set with labs() rather than as
    # the scale name, so that it can be overridden with labs(fill = ...).
    p <- p +
        labs(
            x = NULL,
            y = NULL,
            fill = fill
        )

    # Apply the fill scale
    p <- .resolve_heatmap_scale(
        p = p,
        values = df[[fill]],
        name = waiver(),
        scale = scale
    )

    return(p)
}


# Apply the fill scale.

#' @importFrom ggplot2 scale_fill_gradient2
.resolve_heatmap_scale <- function(
        p,
        values,
        name,
        scale,
        ...
) {

    if (scale) {
        p <- p +
            scale_fill_gradient2(
                low = "#2166AC",
                mid = "white",
                high = "#B2182B",
                midpoint = 0
            )
    } else {
        p <- .resolve_plot_colours(
            p,
            values,
            name,
            fill = TRUE
        )
    }

    return(p)
}


# Add row and/or column facets.
#' @importFrom ggplot2 facet_grid
.resolve_heatmap_facets <- function(
        p,
        row.var = NULL,
        col.var = NULL,
        scales = "free",
        space = "free",
        ...
) {

    # Construct the facet formula
    rows <- if (is.null(row.var)) "." else paste(row.var, collapse = " + ")
    cols <- if (is.null(col.var)) "." else paste(col.var, collapse = " + ")

    form <- stats::as.formula(
        paste(rows, "~", cols)
    )

    # Use ggplot2 for simple facets and ggh4x for nested facets
    if (length(row.var) <= 1L && length(col.var) <= 1L) {
        p <- p +
            facet_grid(
                form,
                scales = scales,
                space = space
            )
    } else {
        .require_package("ggh4x")
        p <- p +
            ggh4x::facet_nested(
                form,
                scales = scales,
                space = space
            )
    }

    return(p)
}


# Combine the row tree and heatmap into a single plot.
#' @importFrom patchwork plot_layout
#' @importFrom ggplot2 theme
.add_row_tree_to_heatmap <- function(
        tse,
        p,
        tree.name,
        layout = "rectangular",
        tree.width = 0.2,
        # Sorting arguments are captured so that they are not passed to the
        # tree
        sort.rows = NULL,
        sort.cols = NULL,
        ...
) {

    # Draw the row tree. Only rectangular layout is available.
    p_tree <- plotRowTree(
        tse,
        tree.name = tree.name,
        layout = "rectangular",
        ...
    )

    # Combine the tree and heatmap
    p <- (p_tree + p) +
        plot_layout(
            widths = c(tree.width, 1),
            guides = "collect"
        ) &
        theme(
            legend.position = "right"
        )

    return(p)
}

################################ plotDissimilarity #############################

#' @name
#' plotDissimilarity
#'
#' @title
#' Visualize a dissimilarity matrix as a heatmap
#'
#' @description
#' Plots a sample dissimilarity matrix, stored in \code{metadata(x)}, as a
#' heatmap. Samples can be sorted so that similar samples are next to each
#' other. The same order is used for both axes.
#'
#' Because the matrix is symmetric, it can also be shown as an
#' upward-pointing triangle (\code{triangle = TRUE}): one half of the matrix,
#' rotated 45 degrees so that the diagonal forms the base. Each pair of
#' samples is then shown once. Row \eqn{i} runs up to the right from sample
#' \eqn{i} on the base and column \eqn{j} runs up to the left from sample
#' \eqn{j}; their dissimilarity is where the two meet.
#'
#' @return
#' A \code{ggplot2} object.
#'
#' @param x A
#' \code{\link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}}.
#'
#' @param name \code{Character scalar}. Name of the dissimilarity matrix in
#' \code{metadata(x)}. The matrix must be a \code{dist} object, as returned by
#' \code{\link[mia:getDissimilarity]{addDissimilarity}}, with one row per
#' sample of \code{x}.
#'
#' @param col.var \code{NULL} or \code{character vector}. Variables from
#' \code{colData(x)} used for facetting. Because both axes are samples, the
#' same variables split both the rows and the columns.
#' (Default: \code{NULL})
#'
#' @param sort.method \code{NULL}, \code{Character scalar} or
#' \code{BlusterParam} object. Specifies the method used to sort samples.
#' Seriation methods for distances, such as \code{"MDS_angle"} (NeatMap-like
#' angular ordering) or \code{"OLO"} (hierarchical clustering with optimal
#' leaf ordering), are applied to the dissimilarities directly (see
#' \code{seriation::list_seriation_methods("dist")}). Other methods are
#' applied to the dissimilarity matrix. See \code{\link{getHeatmapOrder}}
#' for details. If \code{NULL}, samples are shown in the order of \code{x}.
#' (Default: \code{"MDS_angle"})
#'
#' @param triangle \code{Logical scalar}. Should the matrix be shown as an
#' upward-pointing triangle? Only one half of the matrix is shown, without
#' the diagonal. Not available together with \code{col.var} or with
#' separate \code{sort.rows} and \code{sort.cols}. (Default: \code{FALSE})
#'
#' @param label.position \code{Character scalar}. Where to put the sample
#' labels when \code{triangle = TRUE}. \code{"bottom"} labels each sample
#' once along the base, where its row and column start. \code{"sides"}
#' labels the two upper edges, at the ends of the columns (left edge) and
#' rows (right edge). \code{"none"} hides the labels.
#' (Default: \code{"bottom"})
#'
#' @param ... Additional arguments passed to the facetting, for example
#' \code{scales} and \code{space} (both default \code{"free"}).
#'
#' @examples
#' data(GlobalPatterns)
#' tse <- GlobalPatterns
#' tse <- transformAssay(tse, method = "relabundance")
#'
#' # Calculate Bray-Curtis dissimilarity and store it in metadata
#' tse <- addDissimilarity(tse, method = "bray", assay.type = "relabundance")
#'
#' plotDissimilarity(tse, "bray")
#'
#' # Sort with hierarchical clustering
#' plotDissimilarity(tse, "bray", sort.method = "OLO")
#'
#' # Split rows and columns by sample type
#' plotDissimilarity(tse, "bray", col.var = "SampleType")
#'
#' # Show one half of the matrix as a triangle, with labels on the base or
#' # on the two upper edges
#' plotDissimilarity(tse, "bray", triangle = TRUE)
#' plotDissimilarity(tse, "bray", triangle = TRUE, label.position = "sides")
#'
#' @seealso
#' \code{\link[=plotHeatmap]{plotHeatmap}},
#' \code{\link[=getHeatmapOrder]{getHeatmapOrder}}
#'
NULL

#' @rdname plotDissimilarity
#' @export
setMethod("plotDissimilarity", signature = c(x = "SummarizedExperiment"),
    function(x, name, col.var = NULL, sort.method = "MDS_angle",
            triangle = FALSE, label.position = "bottom", ...){
        .check_metadata_present(name, x)
        .check_metadata_variable(x, col.var, col = TRUE, multiple = TRUE)
        if( !.is_a_bool(triangle) ){
            stop("'triangle' must be TRUE or FALSE.", call. = FALSE)
        }
        if( !(.is_a_string(label.position) &&
                label.position %in% c("bottom", "sides", "none")) ){
            stop("'label.position' must be \"bottom\", \"sides\" or ",
                "\"none\".", call. = FALSE)
        }
        diss <- metadata(x)[[name]]
        if( !is(diss, "dist") ){
            stop("metadata(x)[[name]] must be a 'dist' object.", call. = FALSE)
        }
        # The dissimilarity matrix must have one row per sample of x
        if( attr(diss, "Size") != ncol(x) ){
            stop("The number of samples in metadata(x)[[name]] must equal ",
                "ncol(x).", call. = FALSE)
        }
        # Without sample names, samples are assumed to be in the same order
        if( is.null(labels(diss)) ){
            attr(diss, "Labels") <- colnames(x)
        }
        if( !setequal(labels(diss), colnames(x)) ){
            stop("Sample names in metadata(x)[[name]] must match ",
                "colnames(x).", call. = FALSE)
        }
        # Without sorting, samples follow the order of x
        diss <- .reorder_dist(diss, colnames(x))
        if( triangle ){
            return(.plot_dissimilarity_triangle(
                diss, col.var, sort.method, label.position, ...))
        }
        df <- .get_dissimilarity_data(diss, sort.method, ...)
        # Add sample variables for facetting. Columns are samples in
        # "SampleID" and rows are samples in "FeatureID".
        for( var in col.var ){
            df[[var]] <- colData(x)[as.character(df[["SampleID"]]), var]
        }
        # The same variables split the rows. They get a suffix so that they
        # do not overwrite the column variables.
        row.var <- NULL
        if( !is.null(col.var) ){
            row.var <- paste0(col.var, "_row")
            for( i in seq_along(col.var) ){
                df[[row.var[[i]]]] <- colData(x)[
                    as.character(df[["FeatureID"]]), col.var[[i]]]
            }
        }
        .plot_dissimilarity(df, row.var, col.var, ...)
    }
)

# Reorder samples of a dist object
#' @importFrom stats as.dist
.reorder_dist <- function(diss, ord){
    if( identical(labels(diss), ord) ){
        return(diss)
    }
    mat <- as.matrix(diss)[ord, ord, drop = FALSE]
    res <- as.dist(mat)
    attr(res, "method") <- attr(diss, "method")
    return(res)
}

# Convert the dist object to the long format used by .plot_heatmap(). By
# default, the same sample order is used on both axes.
.get_dissimilarity_data <- function(
        diss, sort.method = NULL, sort.rows = sort.method,
        sort.cols = sort.method, ...){
    .check_sort_method(sort.method, "sort.method")
    mat <- as.matrix(diss)
    df <- as.data.frame(as.table(mat), responseName = "Dissimilarity")
    colnames(df)[1:2] <- c("FeatureID", "SampleID")
    row_ord <- .get_dist_order(diss, sort.rows, "sort.rows")
    col_ord <- .get_dist_order(diss, sort.cols, "sort.cols")
    df[["FeatureID"]] <- factor(df[["FeatureID"]], levels = row_ord)
    df[["SampleID"]] <- factor(df[["SampleID"]], levels = col_ord)
    return(df)
}

# Check that sorting method is NULL, a string or a BlusterParam
.check_sort_method <- function(method, name){
    if( !(is.null(method) || .is_a_string(method) ||
            is(method, "BlusterParam")) ){
        stop("'", name, "' must be NULL, a single character value or a ",
            "BlusterParam object.", call. = FALSE)
    }
    return(NULL)
}

# Get sample names of a dist object in sorted order
.get_dist_order <- function(diss, method, name){
    .check_sort_method(method, name)
    ord <- labels(diss)
    if( !is.null(method) ){
        ord <- ord[ getHeatmapOrder(diss, method = method) ]
    }
    return(ord)
}

# Upper triangle of the dissimilarity matrix, rotated so that it points up.
# Rows and columns must have the same order, so sort.rows and sort.cols are
# not supported.
.plot_dissimilarity_triangle <- function(
        diss, col.var, sort.method, label.position, sort.rows = NULL,
        sort.cols = NULL, ...){
    if( !is.null(col.var) ){
        stop("'col.var' is not supported with triangle = TRUE.",
            call. = FALSE)
    }
    if( !is.null(sort.rows) || !is.null(sort.cols) ){
        stop("'sort.rows' and 'sort.cols' are not supported with ",
            "triangle = TRUE. Use 'sort.method', which sorts rows and ",
            "columns in the same order.", call. = FALSE)
    }
    if( attr(diss, "Size") < 2L ){
        stop("triangle = TRUE requires at least two samples.", call. = FALSE)
    }
    ord <- .get_dist_order(diss, sort.method, "sort.method")
    mat <- as.matrix(diss)[ord, ord, drop = FALSE]
    df <- .get_triangle_data(mat, value.name = "Dissimilarity")
    .plot_triangle_heatmap(
        df, fill = "Dissimilarity", labels = ord,
        label.position = label.position)
}

# Heatmap, optionally with rows and/or columns split by sample variables
.plot_dissimilarity <- function(df, row.var = NULL, col.var = NULL, ...){
    p <- .plot_heatmap(df, fill = "Dissimilarity")
    if( !is.null(row.var) || !is.null(col.var) ){
        p <- .resolve_heatmap_facets(
            p, row.var = row.var, col.var = col.var, ...)
    }
    return(p)
}
