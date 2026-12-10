#' Additional arguments for plotting
#'
#' To be able to fine tune plotting, several additional plotting arguments are
#' available. These are described on this page.
#'
#' @section Colours:
#'
#' Discrete variables are coloured with the palette set with the
#' \code{ggplot2.discrete.colour} (or, for fills,
#' \code{ggplot2.discrete.fill}) option, if it is set and has enough colours.
#' As in \code{ggplot2}, the option can be a character vector of colours or a
#' list of them. In a list, the first palette with enough colours is used, so
#' the palettes can be given in order of preference.
#' Otherwise, the colour-blind-friendly Okabe-Ito palette is used for up to
#' 9 groups, the "Paired" palette of ColorBrewer for 10 to 12 groups, and
#' viridis for more. Black, the first colour of Okabe-Ito, is moved last so
#' that it is only used when there are 9 groups. Continuous variables are
#' coloured with viridis, which is also colour-blind friendly.
#'
#' For example, the Tableau palette, which miaViz used by default before
#' version 1.21.19, can be used in all plots with:
#'
#' \preformatted{
#' pal <- palette.colors(palette = "Tableau 10")
#' options(ggplot2.discrete.colour = pal, ggplot2.discrete.fill = pal)
#' }
#'
#' @section Tree plotting:
#'
#' \describe{
#'   \item{\code{line.alpha}: }{\code{Numeric scalar} in \code{[0, 1]},
#'   Specifies the transparency of the tree edges. (Default: \code{1})}
#'
#'   \item{\code{line.width}: }{\code{Numeric scalar}. Specifies the default
#'   width of an edge. (Default: \code{NULL}) to use default of the
#'   \code{ggtree} package.}
#'
#'   \item{\code{line.width.range}: }{\code{Numeric vector}. The range for
#'   plotting dynamic edge widths in. (Default: \code{c(0.5,3)})}
#'
#'   \item{\code{point.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the tips. (Defaults: \code{1})}
#'
#'   \item{\code{point.size}: }{\code{Numeric scalar}. Specifies the
#'   default size of tips. (Defaults: \code{2})}
#'
#'   \item{\code{point.size.range}: }{\code{Numeric vector}. Specifies the range
#'   for plotting dynamic tip sizes in. (Defaults: \code{c(1,4)})}
#'
#'   \item{\code{label.font.size}: }{\code{Numeric scalar}. Font size for the
#'   tip and node labels. (Default: \code{3})}
#'
#'   \item{\code{highlight.font.size}: }{\code{Numeric scalar}. Font size for
#'   the highlight labels. (Default: \code{3})}
#' }
#'
#' @section {Graph plotting}:
#'
#' \describe{
#'   \item{\code{line.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the tree edges. (Default: \code{1})}
#'
#'   \item{\code{line.width}: }{\code{Numeric scalar}. Specifies the default
#'   width of an edge. (Default: \code{NULL}) to use default of the
#'   \code{ggtree} package.}
#'
#'   \item{\code{line.width.range}: }{\code{Numeric vector}. The range for
#'   plotting dynamic edge widths in. (Default: \code{c(0.5,3)})}
#'
#'   \item{\code{point.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the tips. (Default: \code{1})}
#'
#'   \item{\code{point.size}: }{\code{Numeric scalar}. Specifies the
#'   default size of tips. (Default: \code{2.})}
#'
#'   \item{\code{point.size.range}: }{\code{Numeric vector}. The range for
#'   plotting dynamic tip sizes in. (Default: \code{c(1,4)})}
#' }
#'
#' @section {Abundance plotting}:
#'
#' \describe{
#'   \item{\code{flipped}: }{\code{Logical scalar}. Should the plot be flipped?
#'   (Default: \code{FALSE})}
#'
#'   \item{\code{add.legend}: }{\code{Logical scalar}. Should legends be
#'   plotted? (Default: \code{TRUE})}
#'
#'   \item{\code{add.x.text}: }{\code{Logical scalar}. Should x tick labels be
#'   plotted? (Default: \code{FALSE})}
#'
#'   \item{\code{add.border}: }{\code{Logical scalar}. Should border of bars be
#'   plotted? (Default: \code{FALSE})}
#'
#'   \item{\code{bar.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}. Specifies
#'   the transparency of the bars. (Default: \code{1})}
#'
#'   \item{\code{point.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the points. (Default: \code{1})}
#'
#'   \item{\code{point.size}: }{\code{Numeric scalar}. Specifies the
#'   default size of points. (Default: \code{2})}
#' }
#'
#' @section {Abundance density plotting}:
#'
#' \describe{
#'   \item{\code{add.legend}: }{\code{Logical scalar}. Should legends be
#'   plotted? (Default: \code{TRUE})}
#'
#'   \item{\code{point.shape}: }{\code{Numeric scalar}. Sets the shape of
#'   points. (Default: \code{21})}
#'
#'   \item{\code{point.colour}: }{\code{Character scalar}. Specifies the
#'   default colour of points. (Default: \code{2})}
#'
#'   \item{\code{point.size}: }{\code{Numeric scalar}. Specifies the
#'   default size of points. (Default: \code{2})}
#'
#'   \item{\code{point.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the points. (Default: \code{1})}
#'
#'   \item{\code{flipped}: }{\code{Logical scalar}. Should the plot be flipped?
#'   (Default: \code{FALSE})}
#'
#'   \item{\code{scales.free}: }{\code{Logical scalar}. Should
#'   \code{scales = "free"} be set for faceted plots? (Default: \code{TRUE})}
#'
#'   \item{\code{angle.x.text}: }{\code{Logical scalar}. Should x tick labels be
#'   plotted? (Default: \code{FALSE})}
#'
#' }
#'
#' @section {Prevalence plotting}:
#'
#' \describe{
#'   \item{\code{flipped}: }{\code{Logical scalar}. Specifies whether the plot
#'   should be flipped. (Default: \code{FALSE})}
#'
#'   \item{\code{add.legend}: }{\code{Logical scalar}. Should legends be
#'   plotted? (Default: \code{TRUE})}
#'
#'   \item{\code{point.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the tips. (Default: \code{1})}
#'
#'   \item{\code{point.size}: }{\code{Numeric scalar}. Specifies the
#'   default size of tips. (Default: \code{2.})}
#'
#'   \item{\code{line.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the tree edges. (Default: \code{1})}
#'
#'   \item{\code{line.type}: }{\code{Numeric scalar}. Specifies the default line
#'   type. (Default: \code{NULL}) to use default of the \code{ggplot2} package.}
#'
#'   \item{\code{line.size}: }{\code{Numeric scalar}. Specifies the default
#'   width of a line. (Default: \code{NULL}) to use default of the
#'   \code{ggplot2} package.}
#' }
#'
#' @section {Series plotting}:
#'
#' \describe{
#'   \item{\code{add.legend}: }{\code{Logical scalar}. Should legends be
#'   plotted? (Default: \code{TRUE})}
#'
#'   \item{\code{line.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the tree edges. (Default: \code{1})}
#'
#'   \item{\code{line.type}: }{\code{Numeric scalar}. Specifies the default line
#'   type. (Default: \code{NULL}) to use default of the \code{ggplot2} package.}
#'
#'   \item{\code{line.width}: }{\code{Numeric scalar}. Specifies the default
#'   width of a line. (Default: \code{NULL}) to use default of the
#'   \code{ggplot2} package.}
#'
#'   \item{\code{line.width.range}: }{\code{Numeric vector}. The range for
#'   plotting dynamic line widths in. (Default: \code{c(0.5,3)})}
#'
#'   \item{\code{ribbon.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the ribbon. (Default: \code{0.3})}
#' }
#'
#' @section {Tile plotting}:
#'
#' \describe{
#'   \item{\code{add.legend}: }{\code{Logical scalar}. Should legends be
#'   plotted? (Default: \code{TRUE})}
#'
#'   \item{\code{rect.alpha}: }{\code{Numeric scalar} in \code{[0, 1]}.
#'   Specifies the transparency of the areas. (Default: \code{1})}
#'
#'   \item{\code{rect.colour}: }{\code{Character scalar}. Specifies the colour
#'   to use for colouring the borders of the areas. (Default: \code{"black"})}
#'
#'   \item{\code{na.value}: }{\code{Character scalar}. Specifies the colour to
#'   use for \code{NA} values. (Default: \code{"grey80"})}
#' }
#'
#' @name mia-plot-args
NULL

# Colour-blind-friendly Okabe-Ito palette (Okabe and Ito 2008), the same as
# palette.colors(palette = "Okabe-Ito") but with black moved last, so that it
# is only used when there are 9 groups
.okabe_ito <- c(
    "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00",
    "#CC79A7", "#999999", "#000000")
# Adjusted function originally developed for scater package by Aaron Lun
#' @importFrom viridis scale_fill_viridis scale_colour_viridis
#' @importFrom ggplot2 scale_fill_manual scale_colour_manual labs
#' @importFrom grDevices palette.colors
.resolve_plot_colours <- function(
        plot_out, colour_by, colour_by_name,
        fill = FALSE,
        type = c("normal","edges"),
        na.translate = TRUE,
        na.value = NA,
        ...){
    if (is.null(colour_by)) {
        return(plot_out)
    }
    type <- match.arg(type)
    if(type == "normal"){
        if (fill) {
            VIRIDFUN <- scale_fill_viridis
            SCALEFUN <- scale_fill_manual
        }
        else {
            VIRIDFUN <- scale_colour_viridis
            SCALEFUN <- scale_colour_manual
        }
        option <- "D"
    } else if(type == "edges") {
        if (fill) {
            VIRIDFUN <- scale_edge_fill_viridis
            SCALEFUN <- scale_edge_fill_manual
        }
        else {
            VIRIDFUN <- scale_edge_colour_viridis
            SCALEFUN <- scale_edge_colour_manual
        }
        option <- "C"
    } else {
        stop("Unrecognized colour type")
    }
    if (is.numeric(colour_by)) {
        plot_out <- plot_out + VIRIDFUN(
            option = option, na.value = na.value, ...)
    }
    else {
        # Count only the groups present in the data
        nlevs_colour_by <- nlevels(droplevels(as.factor(colour_by)))
        # Use the palette set with the ggplot2.discrete.colour or
        # ggplot2.discrete.fill option, if it has enough colours. Otherwise,
        # use the colour-blind-friendly Okabe-Ito palette, or viridis if there
        # are more groups than colours.
        option_palette <- .get_option_palette(fill, nlevs_colour_by)
        if (!is.null(option_palette) && type == "normal") {
            plot_out <- plot_out + SCALEFUN(
                values = option_palette,
                na.translate = na.translate,
                na.value = na.value)
        }
        else if (nlevs_colour_by <= length(.okabe_ito)) {
            plot_out <- plot_out + SCALEFUN(
                values = .okabe_ito,
                na.translate = na.translate,
                na.value = na.value)
        }
        # For 10-12 groups, neighbouring viridis colours are hard to tell
        # apart, e.g. in stacked barplots. The Paired palette has 12
        # distinct colours.
        else if (nlevs_colour_by <= 12L) {
            plot_out <- plot_out + SCALEFUN(
                values = unname(palette.colors(palette = "Paired")),
                na.translate = na.translate,
                na.value = na.value)
        }
        else {
            plot_out <- plot_out + VIRIDFUN(
                discrete = TRUE,
                na.translate = na.translate,
                option = option,
                na.value = na.value)
        }
    }
    # The legend title is set with labs() and not as the name of the scale,
    # so that it can be overridden with labs() by the user (a scale name
    # takes precedence over labs()).
    aes_name <- paste0(
        if (type == "edges") "edge_" else "", if (fill) "fill" else "colour")
    plot_out <- plot_out +
        do.call(labs, setNames(list(colour_by_name), aes_name))
    plot_out
}

# Get a discrete palette from the ggplot2.discrete.colour or
# ggplot2.discrete.fill option. As in ggplot2, the option can be a character
# vector of colours or a list of them. Unlike ggplot2, which uses the shortest
# palette with enough colours
# (https://github.com/tidyverse/ggplot2/blob/87a95d9103536296c8334e72f9f722855cd16bcb/R/scale-hue.R#L160-L162),
# the first one in the list with enough colours is
# used, so that the user controls the order of preference. Returns NULL if the
# option is not set or has too few colours, so that the default palette is
# used.
.get_option_palette <- function(fill, n){
    opt <- getOption(
        if (fill) "ggplot2.discrete.fill" else "ggplot2.discrete.colour")
    if (is.character(opt)) {
        opt <- list(opt)
    }
    if (!is.list(opt)) {
        return(NULL)
    }
    for (pal in opt) {
        if (is.character(pal) && length(pal) >= n) {
            return(pal)
        }
    }
    return(NULL)
}

.add_extra_guide <- scater:::.add_extra_guide

.add_extra_guide_graph <- function(plot_out, edge_width_by){
    guide_args <- list()
    if (!is.null(edge_width_by)) {
        guide_args$edge_width <- guide_legend(title = edge_width_by)
        plot_out <- plot_out +
            do.call(guides, guide_args)
    }
    plot_out
}

#' @importFrom ggnewscale new_scale
.add_extra_guide_tree <- function(plot_out, edge_size_by, line_width_range){
    if (!is.null(edge_size_by)) {
        if(is.numeric(plot_out$data$edge_size_by)){
            SIZEFUN <- scale_size_continuous
        } else {
            SIZEFUN <- scale_size_discrete
        }
        plot_out <- plot_out +
            SIZEFUN(name = edge_size_by, range = line_width_range) +
            new_scale("size")
    }
    plot_out
}

.na_replace_from_plot_data <- function(
        object, edge_size_by = NULL, shape_by = NULL, size_by = NULL,
        default_shape = 21, default_size = 0, default_edge_size = 0){
    if(!is.null(shape_by)){
        object$shape_by[is.na(object$shape_by)] <- default_shape
    }
    if(!is.null(size_by)){
        object$size_by[is.na(object$size_by)] <- default_size
    }
    if(!is.null(edge_size_by)){
        object$edge_size_by[is.na(object$edge_size_by)] <- default_edge_size
    }
    object
}

.get_bar_args <- function(colour_by, alpha = 0.65, add_border = NULL, n = 0){
    fill_colour <- TRUE
    border <- FALSE
    aes_args <- list()

    if (!is.null(colour_by)) {
        aes_args$fill <- "colour_by"
    }
    if(!is.null(add_border) && add_border && !is.null(colour_by)){
        border <- TRUE
        aes_args$colour <- "colour_by"
    } else if(is.null(add_border) && n <= 20) {
        border <- TRUE
        aes_args$colour <- "colour_by"
    }
    aes_args <- lapply(aes_args, function(x) if (!is.null(x)) sym(x))
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha)
    if (is.null(colour_by)) {
        geom_args$colour <- "grey20"
    }
    return(list(args = geom_args, fill = fill_colour, border = border))
}


# Adjusted function originally developed for scater package by Aaron Lun
.get_point_args <- function(
        colour_by, shape_by, size_by, alpha = 0.65, size = NULL, shape = 21,
        colour = "grey70"){
    aes_args <- list()
    fill_colour <- TRUE
    if (!is.null(shape_by)) {
        aes_args$shape <- "shape_by"
    }
    if (!is.null(colour_by)) {
        # Only shapes 21 to 25 can be filled. Filling does not work in other
        # shapes. If shape_by is used, shapes come from the default shape
        # scale, which uses shapes that cannot be filled. Then colour must be
        # used instead of fill.
        if(is.null(shape_by) && shape >= 21 && shape <= 25){
            aes_args$fill <- "colour_by"
        } else {
            aes_args$colour <- "colour_by"
            fill_colour <- FALSE
        }
    }
    if (!is.null(size_by)) {
        aes_args$size <- "size_by"
    }
    aes_args <- lapply(aes_args, function(x) if (!is.null(x)) sym(x))
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha)
    if (is.null(colour_by)) {
        geom_args$fill <- colour
    }
    if (is.null(shape_by)) {
        geom_args$shape <- shape
    }
    if (is.null(size_by)) {
        geom_args$size <- size
    }
    return(list(args = geom_args, fill = fill_colour))
}

.get_line_args <- function(
        colour_by, linetype_by, size_by, alpha = 0.65, linetype = 1,
        linewidth = NULL, colour = "grey70"){
    aes_args <- list()
    if (!is.null(linetype_by)) {
        aes_args$linetype <- "linetype_by"
    }
    if (!is.null(colour_by)) {
        aes_args$colour <- "colour_by"
    }
    if (!is.null(size_by)) {
        aes_args$linewidth <- "size_by"
    }
    aes_args <- lapply(aes_args, function(x) if (!is.null(x)) sym(x))
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha)
    if (is.null(colour_by)) {
        geom_args$colour <- colour
    }
    if (is.null(linetype_by)) {
        geom_args$linetype <- linetype
    }
    if (is.null(size_by)) {
        geom_args$linewidth <- linewidth
    }
    return(list(args = geom_args))
}

.get_ribbon_args <- function(
        colour_by = "colour_by", mean_col = "Y", sd_col = "sd", alpha = 0.3){
    aes_args <- aes(
        ymin = .data[[mean_col]] - .data[[sd_col]],
        ymax = .data[[mean_col]] + .data[[sd_col]],
        fill = if(!is.null(colour_by)) .data[[colour_by]]
        )
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha)
    if (is.null(colour_by)) {
        geom_args$fill <- "grey70"
    }
    return(list(args = geom_args))
}

.get_edge_args <- function(
        edge_colour_by, edge_size_by, alpha = 1, size = NULL, layout = NULL){
    aes_args <- list()
    if (!is.null(edge_colour_by)) {
        aes_args$colour <- "edge_colour_by"
    }
    if (!is.null(edge_size_by)) {
        aes_args$size <- "edge_size_by"
    }
    aes_args <- lapply(aes_args, function(x) if (!is.null(x)) sym(x))
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha)
    if (is.null(edge_colour_by)) {
        geom_args$colour <- "black"
    }
    if (is.null(edge_size_by)) {
        geom_args$size <- size
    }
    # Add layout if specified
    if( !is.null(layout) ){
        geom_args$layout <- layout
    }
    return(list(args = geom_args))
}

.get_graph_edge_args <- function(
        edge_colour_by, edge_width_by, alpha = 1, size = NULL, edge_type){
    edge_args <- .get_edge_args(edge_colour_by, edge_width_by, alpha, size)
    if (!is.null(edge_width_by)) {
        edge_args$args$mapping$edge_width <- sym("edge_width_by")
        edge_args$args$mapping$size <- NULL
    } else {
        edge_args$args$edge_width <- size
        edge_args$args$size <- NULL
    }
    edge_args
}

.get_rect_args <- function(colour_by, alpha = 1, colour = "black"){
    aes_args <- list()
    if (!is.null(colour_by)) {
        aes_args$fill <- "colour_by"
    }
    aes_args <- lapply(aes_args, function(x) if (!is.null(x)) sym(x))
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha, colour = colour)
    return(list(args = geom_args))
}

.get_density_args <- function(colour_by, alpha = 0.65, colour = "black") {
    fill_colour <- TRUE
    aes_args <- list()
    if (!is.null(colour_by)) {
        aes_args$colour <- "colour_by"
        aes_args$fill <- "colour_by"
    }
    aes_args <- lapply(aes_args, function(x) if (!is.null(x)) sym(x))
    new_aes <- do.call(aes, aes_args)
    geom_args <- list(mapping = new_aes, alpha = alpha)
    if (is.null(colour_by)) {
        geom_args$colour <- colour
        geom_args$fill <- "grey70"
    }
    return(list(args = geom_args, fill = fill_colour))
}

#' @importFrom ggplot2 coord_flip element_blank element_text
.flip_plot <- function(
        plot_out, flipped = FALSE, add_x_text = FALSE, angle_x_text = TRUE){
    if (flipped) {
        plot_out <- plot_out +
            coord_flip()
        if(!add_x_text){
            plot_out <- plot_out + theme(
                axis.text.y = element_blank(), axis.ticks.y = element_blank())
        } else if(angle_x_text) {
            plot_out <- plot_out +
                theme(axis.text.x = element_text(angle = 45, hjust = 1))
        }
    } else {
        if(!add_x_text){
            plot_out <- plot_out + theme(
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank())
        }
    }
    plot_out
}

#' @importFrom ggplot2 theme
.add_legend <- function(plot_out, add_legend, position = c("right","bottom")){
    position <- match.arg(position)
    if(!add_legend){
        plot_out <- plot_out +
            theme(legend.position = "none")
    } else {
        if(position == "bottom"){
            plot_out <- plot_out +
                theme(legend.position = "bottom")
        }
    }
    plot_out
}

################################ Triangle heatmap ##############################

# Convert a symmetric matrix into polygons for an upward-pointing triangle.
# Only the upper triangle without the diagonal is used. Cell (i, j), i < j,
# becomes a diamond centred at x = (i + j) / 2, y = (j - i) / 2, so that the
# diagonal forms the base. Row i runs up-right from base point i and column
# j runs up-left from base point j.
.get_triangle_data <- function(mat, value.name = "value"){
    idx <- which(upper.tri(mat), arr.ind = TRUE)
    cells <- data.frame(
        id = seq_len(nrow(idx)),
        FeatureID = factor(rownames(mat)[idx[, 1L]], levels = rownames(mat)),
        SampleID = factor(colnames(mat)[idx[, 2L]], levels = colnames(mat)),
        value = mat[idx],
        x = (idx[, 1L] + idx[, 2L]) / 2,
        y = (idx[, 2L] - idx[, 1L]) / 2)
    # Four corners of each diamond
    corners <- data.frame(dx = c(-0.5, 0, 0.5, 0), dy = c(0, 0.5, 0, -0.5))
    df <- cells[rep(seq_len(nrow(cells)), each = 4L), , drop = FALSE]
    df[["x"]] <- df[["x"]] + rep(corners[["dx"]], nrow(cells))
    df[["y"]] <- df[["y"]] + rep(corners[["dy"]], nrow(cells))
    rownames(df) <- NULL
    colnames(df)[colnames(df) == "value"] <- value.name
    return(df)
}

# Plot the data from .get_triangle_data(). Labels are put along the base
# ("bottom"), along the two upper edges ("sides") or omitted ("none").
#' @importFrom ggplot2 ggplot aes geom_polygon geom_text coord_fixed labs
#'     scale_x_continuous scale_y_continuous theme theme_minimal element_text
#'     element_blank margin waiver .pt
.plot_triangle_heatmap <- function(
        df, fill, labels, label.position = "bottom"){
    n <- length(labels)
    p <- ggplot(df, aes(x = x, y = y)) +
        geom_polygon(
            aes(group = id, fill = .data[[fill]]),
            colour = "white", linewidth = 0.2) +
        coord_fixed(clip = "off") +
        theme_minimal() +
        theme(
            panel.grid = element_blank(),
            axis.text.y = element_blank()) +
        scale_y_continuous(breaks = NULL) +
        # The legend title is set with labs() so that it can be overridden
        # with labs(fill = ...)
        labs(x = NULL, y = NULL, fill = fill)
    if( label.position == "bottom" ){
        # Each label once along the base, where its row and column start.
        # As axis labels, they can be adjusted with theme(axis.text.x = ...).
        p <- p +
            scale_x_continuous(
                breaks = seq_len(n), labels = labels,
                expand = c(0, 0.5)) +
            theme(axis.text.x = element_text(
                angle = 90, hjust = 1, vjust = 0.5))
    } else {
        p <- p +
            scale_x_continuous(breaks = NULL, expand = c(0, 0.5))
    }
    if( label.position == "sides" ){
        # Column j ends on the left edge and row i on the right edge
        j <- seq(2L, n)
        left <- data.frame(
            label = labels[j], x = (1 + j) / 2 - 0.35, y = (j - 1) / 2 + 0.35)
        i <- seq(1L, n - 1L)
        right <- data.frame(
            label = labels[i], x = (i + n) / 2 + 0.35, y = (n - i) / 2 + 0.35)
        # Same size as the axis text of theme_minimal()
        size <- 11 * 0.8 / .pt
        p <- p +
            geom_text(
                data = left, aes(x = x, y = y, label = label),
                angle = -45, hjust = 1, size = size, colour = "grey30",
                inherit.aes = FALSE) +
            geom_text(
                data = right, aes(x = x, y = y, label = label),
                angle = 45, hjust = 0, size = size, colour = "grey30",
                inherit.aes = FALSE)
        # Labels are drawn outside the panel; make room for them. The
        # extent of a label at 45 degrees is roughly 3 points per character.
        ext <- 3 * max(nchar(labels)) + 5.5
        p <- p + theme(plot.margin = margin(ext, ext, 5.5, ext, "pt"))
    }
    p <- .resolve_heatmap_scale(
        p = p, values = df[[fill]], name = waiver(), scale = FALSE)
    return(p)
}
