#' @name
#' plotBoxplot
#'
#' @title
#' Create boxplot of \code{assay}, \code{rowData} or \code{colData}.
#'
#' @description
#' This methods visualizes abundances or variables from \code{rowData} or
#' \code{colData}.
#'
#' @details
#' A box plot is standard visualization technique to compare numeric values,
#' such as abundance, between categorical values, such as sample groups.
#' \code{plotBoxplot()} streamlines creation of box plots, and it offers
#' multiple options for visualization.
#'
#' @return
#' A \code{ggplot2} object.
#'
#' @param object a
#' \code{\link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}}
#' object.
#'
#' @param assay.type \code{NULL} or \code{character scalar}. Specifies the
#' abundace table to plot. (Default: \code{NULL})
#'
#' @param row.var \code{NULL} or \code{character scalar}. Specifies a variable
#' from \code{rowData(x)} to visualize. (Default: \code{NULL})
#'
#' @param col.var \code{NULL} or \code{character scalar} Specifies a variable
#' from \code{colData(x)} to visualize. (Default: \code{NULL})
#'
#' @param x \code{NULL} or \code{character vector}. Specifies a variable
#' from \code{colData(x)} or \code{rowData(x)} to visualize in x axis.
#' (Default: \code{NULL})
#'
#' @param features \code{NULL} or \code{character vector}. If \code{assay.type}
#' is specified, this specifies rows to visualize in different facets. If
#' \code{NULL}, whole data is visualized as a whole. (Default: \code{NULL})
#'
#' @param group.by \code{NULL} or \code{character vector}. Specifies a variable
#' from \code{colData(x)} or \code{rowData(x)} to group observations.
#' (Default: \code{NULL})
#'
#' @param ... Additional parameters for plotting. They are grouped below by
#' the part of the plot they customise. Each layer has its own prefixed
#' arguments (\code{box.*}, \code{point.*}, \code{line.*}, \code{outlier.*}).
#' Arguments not listed here are passed on to
#' \code{\link[ggpubr:stat_pvalue_manual]{ggpubr::stat_pvalue_manual()}}
#' when p-values are shown (see "Significance" below). Anything else, such
#' as titles, scales and themes, can be changed by adding \code{ggplot2}
#' layers to the returned plot, e.g. \code{+ labs(y = "Shannon")}.
#'
#' \strong{Mapping variables to aesthetics}
#' \itemize{
#'   \item \code{colour.by}: \code{NULL} or \code{character scalar}. Specifies a
#'   variable from \code{colData(x)} or \code{rowData(x)} which is used to
#'   colour observations. (Default: \code{NULL})
#'
#'   \item \code{fill.by}: \code{NULL} or \code{character scalar}. Specifies a
#'   variable from \code{colData(x)} or \code{rowData(x)} which is used to
#'   fill boxes and points. (Default: \code{NULL})
#'
#'   \item \code{size.by}: \code{NULL} or \code{character scalar}. Specifies a
#'   variable from \code{colData(x)} or \code{rowData(x)} which is used to scale
#'   observation points. (Default: \code{NULL})
#'
#'   \item \code{shape.by}: \code{NULL} or \code{character scalar}. Specifies a
#'   variable from \code{colData(x)} or \code{rowData(x)} which is used to shape
#'   observation points. (Default: \code{NULL})
#'
#'   \item \code{facet.by}: \code{NULL} or \code{character scalar}. Specifies a
#'   variable from \code{colData(x)} or \code{rowData(x)} which is used to facet
#'   or group observations. Use \code{"rownames"} to draw each of
#'   \code{features} in its own facet. (Default: \code{NULL})
#'
#'   \item \code{pair.by}: \code{NULL} or \code{character scalar}. Specifies a
#'   variable from \code{colData(x)} which is used to pair observation points.
#'   Paired points are joined with lines. (Default: \code{NULL})
#'
#'   \item \code{add.change}: \code{Logical scalar}. Whether to colour paired
#'   observations by the change between time points. (Default: \code{FALSE})
#' }
#'
#' \strong{Layers}
#' \itemize{
#'   \item \code{add.box}: \code{Logical scalar}. Whether to add a boxplot
#'   layer. (Default: \code{TRUE})
#'
#'   \item \code{add.points}: \code{Logical scalar}. Whether to add a point
#'   layer. (Default: \code{TRUE})
#'
#'   \item \code{add.proportion}: \code{Logical scalar}. Whether to add a
#'   barplot layer denoting the proportion of observations above
#'   \code{threshold}. (Default: \code{FALSE})
#'
#'   \item \code{add.threshold}: \code{Logical scalar}. Whether to add
#'   \code{threshold} as a horizontal line. The line is always added with
#'   \code{add.proportion = TRUE}. (Default: \code{FALSE})
#'
#'   \item \code{add.significance}: \code{Logical scalar}. Whether to test
#'   and show the significance of differences between groups (see
#'   "Significance" below). (Default: \code{FALSE})
#' }
#'
#' \strong{Box layer}
#' \itemize{
#'   \item \code{box.alpha}: \code{Numeric scalar}. Transparency of the boxes.
#'   (Default: \code{0.5})
#'
#'   \item \code{box.width}: \code{Numeric scalar}. Width of boxes.
#'   (Default: \code{0.75})
#'
#'   \item \code{outlier.size}, \code{outlier.colour},
#'   \code{outlier.alpha}, \code{outlier.shape}: Size, colour, transparency
#'   and shape of the outlier points of the boxplot layer, passed to
#'   \code{\link[ggplot2:geom_boxplot]{geom_boxplot}}. Outliers are drawn
#'   only when \code{add.points = FALSE}; otherwise all observations are
#'   already shown as points. If \code{NULL}, \code{ggplot2} defaults are
#'   used, and the shape defaults to \code{point.shape}.
#'   (Default: \code{NULL})
#' }
#'
#' \strong{Point layer}
#' \itemize{
#'   \item \code{point.alpha}: \code{Numeric scalar}. Transparency of points.
#'   (Default: \code{0.65})
#'
#'   \item \code{point.shape}: \code{Numeric scalar}. Shape of points.
#'   (Default: \code{21})
#'
#'   \item \code{point.size}: \code{Numeric scalar}. Size of points.
#'   (Default: \code{2})
#'
#'   \item \code{point.colour}: \code{Character scalar}. Colour of points.
#'   (Default: \code{"grey70"})
#'
#'   \item \code{point.offset}: \code{Character scalar}. Method for offsetting
#'   points so that they do not overlap. The available options include:
#'   \code{"center"}, \code{"compactswarm"}, \code{"hex"}, \code{"square"},
#'   \code{"swarm"}
#'   (see \code{\link[beeswarm:beeswarm]{beeswarm::beeswarm()}} for details),
#'   \code{"frowney"}, \code{"maxout"}, \code{"minout"}, \code{"pseudorandom"},
#'   \code{"quasirandom"},  \code{"smiley"}, \code{"tukey"}, \code{"tukeyDense"}
#'   (see \code{\link[vipor:offsetSingleGroup]{vipor::offsetSingleGroup()}}
#'   for details), \code{"jitter"}, and \code{"none"}.
#'   If \code{"none"}, offsetting is not applied. (Default: \code{"jitter"})
#'
#'   \item \code{jitter.width}: \code{Numeric scalar}. Width of jitter.
#'   (Default: \code{0.3})
#'
#'   \item \code{jitter.height}: \code{Numeric scalar}. Height of jitter.
#'   (Default: \code{0})
#'
#'   \item \code{beeswarm.corral}: \code{Character scalar}. Beeswarm's "corral"
#'   method. Fed to function \code{beeswarm::beeswarm()}.
#'   (Default: \code{"none"})
#'
#'   \item \code{dodge.width}: \code{Numeric scalar}. Width of dodge. How far
#'   apart the groups are plotted? Applies to boxes, points and bars.
#'   (Default: \code{0})
#' }
#'
#' \strong{Line layer} (paired observations, \code{pair.by})
#' \itemize{
#'   \item \code{line.alpha}: \code{Numeric scalar}. Transparency of lines.
#'   (Default: \code{0.5})
#'
#'   \item \code{line.colour}: \code{Character scalar}. Colour of lines.
#'   (Default: \code{"grey70"})
#'
#'   \item \code{linetype}: \code{Numeric scalar}. Type of lines.
#'   (Default: \code{1})
#'
#'   \item \code{linewidth}: \code{Numeric scalar}. Width of lines.
#'   (Default: \code{1})
#' }
#'
#' \strong{Proportion bars} (\code{add.proportion = TRUE})
#' \itemize{
#'   \item \code{threshold}: \code{Numeric scalar}. Specifies threshold for the
#'   barplots. (Default: \code{0})
#'
#'   \item \code{bar.width}: \code{Numeric scalar}. Width of proportion bars.
#'   By default, it is calculated so that the width matches with the
#'   width of boxes.
#' }
#'
#' \strong{Facets}
#' \itemize{
#'   \item \code{scales}: \code{Character scalar}. Adjust scales of facets.
#'   (Default: \code{"fixed"})
#'
#'   \item \code{nrow}, \code{ncol}: \code{NULL} or \code{integer scalar}.
#'   Number of rows and columns of facets. (Default: \code{NULL})
#' }
#'
#' \strong{Significance} (\code{add.significance = TRUE} or \code{p.value})
#' \itemize{
#'   \item \code{p.value}: \code{NULL} or \code{data.frame}. Pre-calculated
#'   p-values to show instead of testing with \code{add.significance}. It must
#'   have columns \code{group1} and \code{group2}, one of \code{p},
#'   \code{p.adj} or \code{p.adj.signif}, and the facet and x axis variables
#'   that are not compared, e.g. the output of \code{rstatix::t_test()}
#'   (see examples). (Default: \code{NULL})
#'
#'   \item \code{significance.method}: \code{Character scalar}. Test used
#'   with \code{add.significance}: \code{"wilcox.test"} (or
#'   \code{"wilcoxon"}) or \code{"t.test"} (or \code{"t-test"}).
#'   (Default: \code{"wilcox.test"})
#'
#'   \item \code{paired}: \code{Logical scalar}. Whether to use a paired
#'   test. (Default: \code{TRUE} if \code{pair.by} is specified)
#'
#'   \item \code{p.adjust.method}: \code{Character scalar}. Method for
#'   adjusting p-values for multiple testing, see
#'   \code{\link[stats:p.adjust]{p.adjust}}. (Default: \code{"fdr"})
#'
#'   \item \code{mark.significance}: \code{Logical scalar}. Whether to show
#'   significance levels as asterisks instead of p-values.
#'   (Default: \code{FALSE})
#'
#'   \item \code{digits}: \code{Integer scalar}. Number of digits in the
#'   shown p-values. (Default: \code{3})
#'
#'   \item \code{step.increase}: \code{Numeric scalar}. Distance of
#'   significance brackets from the highest group they span, and between
#'   stacked brackets, as a fraction of the y axis range. (Default: \code{0.12})
#'
#'   \item \code{hide.ns}: \code{Logical scalar} or \code{"p"} or
#'   \code{"p.adj"}. Whether to hide non-significant comparisons, as in
#'   \code{ggpubr::stat_pvalue_manual}. Hidden comparisons do not take space,
#'   so the shown brackets are stacked without gaps. (Default: \code{FALSE})
#'
#'   \item Other arguments are passed to
#'   \code{\link[ggpubr:stat_pvalue_manual]{ggpubr::stat_pvalue_manual()}},
#'   for example \code{label}, \code{label.size}, \code{bracket.size},
#'   \code{tip.length} and \code{color}.
#' }
#'
#' The American spellings \code{color.by}, \code{point.color},
#' \code{line.color} and \code{outlier.color} are also accepted.
#'
#' @examples
#' data("Tito2024QMP")
#' tse <- Tito2024QMP
#'
#' tse <- transformAssay(tse, method = "relabundance")
#' tse <- addAlpha(tse, index = "shannon")
#'
#' # Visualize alpha diversity
#' plotBoxplot(tse, col.var = "shannon", x = "diagnosis")
#'
#' # Visualize relative abundance of top features
#' tse <- tse[getTop(tse, 6), ]
#'
#' plotBoxplot(
#'     tse, assay.type = "relabundance",
#'     x = "diagnosis", fill.by = "diagnosis",
#'     features = rownames(tse), facet.by = "rownames",
#'     ncol = 2
#' )
#'
#' # Add proportion bar
#' plotBoxplot(
#'     tse, assay.type = "relabundance",
#'     x = "diagnosis", fill.by = "diagnosis",
#'     features = rownames(tse), facet.by = "rownames",
#'     add.proportion = TRUE, threshold = 0.1
#' )
#'
#' # Visualize only with beeswarm
#' plotBoxplot(
#'     tse, assay.type = "relabundance",
#'     x = "diagnosis", group.by = "diagnosis",
#'     colour.by = "colonoscopy",
#'     features = rownames(tse), facet.by = "rownames",
#'     point.offset = "swarm", add.box = FALSE
#' )
#'
#' # Do not add points
#' plotBoxplot(
#'     tse, assay.type = "relabundance",
#'     fill.by = "diagnosis",
#'     features = rownames(tse), facet.by = "rownames",
#'     add.points = FALSE
#' )
#'
#' # Calculate statistical significance with Wilcoxon test
#' plotBoxplot(
#'     tse,
#'     col.var = "shannon",
#'     fill.by = "diagnosis",
#'     add.significance = TRUE
#' )
#'
#' \dontrun{
#' # Add pre-calculated p-values
#' # Calculate p-values
#' df <- meltSE(tse, add.col = TRUE)
#' pvals <- df |>
#'     rstatix::t_test(shannon ~ diagnosis) |>
#'     ungroup() |>
#'     as.data.frame()
#' # Add them with p.value argument
#' plotBoxplot(
#'     tse,
#'     x = "diagnosis",
#'     col.var = "shannon",
#'     p.value = pvals
#' )
#' }
#'
#' \dontrun{
#' library(microbiomeDataSets)
#'
#' mae <- microbiomeDataSets::peerj32()
#' tse <- getWithColData(mae, 1)
#' tse[["time_point"]] <- as.character(tse[["time"]])

#' # Create a plot showing the change between time points in abundance of
#' # Akkermansia
#' plotBoxplot(
#'     tse, x = "time_point", assay.type = "counts", fill.by = "group",
#'     features = "Akkermansia", pair.by = "subject",
#'     add.change = TRUE, scales = "free"
#' )
#' }
#'
#' @seealso
#' \itemize{
#'   \item \code{\link[scater:plotExpression]{scater::plotExpression}}
#'   \item \code{\link[scater:plotRowData]{scater::plotRowData}}
#'   \item \code{\link[scater:plotColData]{scater::plotColData}}
#' }
#'
NULL

#' @rdname plotBoxplot
#' @export
setMethod("plotBoxplot", signature = c(object = "SummarizedExperiment"),
    function(object, assay.type = NULL, row.var = NULL, col.var = NULL,
            x = NULL, features = NULL, group.by = NULL, ...){
        # Add rownames to rowData so that they are available for plotting.
        rowData(object)[["rownames"]] <- rownames(object)
        # Check input
        args <- c(list(
            tse = object, assay.type = assay.type, features = features,
            row.var = row.var, col.var = col.var, x = x, group.by = group.by),
            list(...)
        )
        temp <- do.call(.check_input_for_boxplot, args)
        # Get the data from the object
        df <- do.call(.get_data_for_boxplot, args)
        # Create a boxplot
        p <- .plot_boxplot(df, ...)
        return(p)
    }
)

################################ HELP FUNCTIONS ################################

# This function validates the input for boxplot plotter.
.check_input_for_boxplot <- function(
        tse, assay.type, features, row.var, col.var, x, group.by,
        pair.by = NULL, add.change = FALSE, colour.by = color.by,
        color.by = NULL, fill.by = NULL, size.by = NULL, shape.by = NULL,
        facet.by = NULL, add.box = TRUE, add.points = TRUE,
        add.proportion = FALSE, add.threshold = FALSE, scales = "fixed",
        p.value = NULL, add.significance = FALSE, ...){
    # Either assay.type. row.var or col.var must be specified
    if( sum(c(is.null(assay.type), is.null(row.var), is.null(col.var))) != 2L ){
        stop("Please specify either 'assay.type', 'row.var', or 'col.var'.",
            call. = FALSE)
    }
    # features cannot be specified if row.var or col.var is specified
    if( is.null(assay.type) && !is.null(features) ){
        stop("'features' can be specified only when 'assay.type is ",
            "specified.", call. = FALSE)
    }
    # As features points to rownames, the TreeSE must have rownames and features
    # must match them
    if( !is.null(features) && is.null(rownames(tse)) ){
        stop("'object' must have rownames.", call. = FALSE)
    }
    if( !(is.null(features) ||
            (is.character(features) && all(features %in% rownames(tse)) )) ){
        stop("'features' must be NULL or single character value specifying ",
            " rownames.", call. = FALSE)
    }
    # If assay was specified, check that it is correct.
    if( !is.null(assay.type) ){
        .check_assay_present(assay.type, tse)
    }
    if( !.is_a_bool(add.box) ){
        stop("'add.box' must be TRUE or FALSE.", call. = FALSE)
    }
    if( !.is_a_bool(add.points) ){
        stop("'add.points' must be TRUE or FALSE.", call. = FALSE)
    }
    if( !.is_a_bool(add.proportion) ){
        stop("'add.proportion' must be TRUE or FALSE.", call. = FALSE)
    }
    if( !.is_a_bool(add.threshold) ){
        stop("'add.threshold' must be TRUE or FALSE.", call. = FALSE)
    }
    if( !.is_a_bool(add.significance) ){
        stop("'add.significance' must be TRUE or FALSE.", call. = FALSE)
    }
    # Check colData/rowData variables
    temp <- .check_metadata_variable(tse, row.var, row = TRUE)
    temp <- .check_metadata_variable(tse, col.var, col = TRUE)
    temp <- .check_metadata_variable(
        tse, x,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(
        tse, group.by,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(
        tse, fill.by,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(
        tse, colour.by,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(
        tse, size.by,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(
        tse, shape.by,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(
        tse, facet.by,
        row = length(c(row.var, assay.type))>0,
        col = length(c(col.var, assay.type))>0
    )
    temp <- .check_metadata_variable(tse, pair.by, col = TRUE)
    # The plotting data gets internal columns. Variables with the same name
    # would be overwritten.
    reserved <- c(
        "x_point", "y_point",
        if( is.null(x) ) "x_axis",
        if( !is.null(x) && !is.null(group.by) ) "x_box",
        if( isTRUE(add.change) ) "difference")
    used <- c(assay.type, row.var, col.var, x, group.by, fill.by, colour.by,
        size.by, shape.by, facet.by, pair.by)
    if( any(used %in% reserved) ){
        stop("Variable name(s) ",
            paste0("'", intersect(used, reserved), "'", collapse = ", "),
            " reserved for internal use. Please rename the variable.",
            call. = FALSE)
    }
    # Check that pairing variables are correct
    if( !.is_a_bool(add.change) ){
        stop("'add.change' must be TRUE or FALSE.", call. = FALSE)
    }
    if( add.change && is.null(pair.by) ){
        stop("When 'add.change' is specified, 'pair.by' must be specified.",
            call. = FALSE)
    }
    # We have to plot points in order to connect them
    if( !is.null(pair.by) && !add.points ){
        stop("When 'pair.by' is specified, 'add.points' must be enabled.",
            call. = FALSE)
    }
    # We can either color based on variable or the difference netween paired
    # samples. There cannot be multiple coloring schemes.
    if( add.change && !is.null(colour.by) ){
        stop("Both 'add.change' and 'colour.by' cannot be specified ",
            "simultaneously.", call. = FALSE)
    }
    # x must be character or factor in box plots
    if( !is.null(x) && is.numeric(tse[[x]]) ){
        stop("'x' must specify categorical value.", call. = FALSE)
    }
    # X axes does not line correctly
    # There should be no need to facet and group based on the same variable.
    # It leads to wrong scaling in x-axis which is why we just disable it.
    # Moreover, it cannot match with x-axis value for the same reason.
    g_match <- !is.null(facet.by) && !is.null(group.by) && facet.by == group.by
    f_match <- !is.null(facet.by) && !is.null(fill.by) && facet.by == fill.by
    x_match <- !is.null(facet.by) && !is.null(x) && facet.by == x
    if( g_match || f_match || x_match ){
        stop("'facet.by' must not match with 'x', 'group.by' or 'fill.by'.",
            call. = FALSE)
    }
    # scales is passed to faceting, but as we use it also to adjust the point
    # positions, we have to test that it has correct value.
    vals <- c("fixed", "free", "free_x", "free_y")
    if( !(.is_a_string(scales) && scales %in% vals) ){
        stop("'scales' must be a single character value from the following ",
            "options: '", paste0(vals, collapse = "', '"), "'", call. = FALSE)
    }
    # p.value defines p-values to be plotted. It should be in specific format.
    # It should have p-values and groups along with facetting variable
    # if it was specified.
    if( is.null(x) && !is.null(p.value) ){
        stop("If 'x' is not specified, 'p.value' must be NULL.", call. = FALSE)
    }
    if( !(is.null(p.value) || is.data.frame(p.value)) ){
        stop("'p.value' must be NULL or data.frame.", call. = FALSE)
    }
    cols <- c("group1", "group2")
    p_cols <- c("p", "p.adj", "p.adj.signif")
    if( is.data.frame(p.value) && (
            !all(cols %in% colnames(p.value)) ||
            sum(p_cols %in% colnames(p.value)) == 0L)
        ){
        stop("'p.value' must have columns '", paste0(cols, collapse = "', '"),
            "' and one of the following columns: '",
            paste0(p_cols, collapse = "', '"), "'", call. = FALSE)
    }
    # Check that grouping was correctly specified, i.e., the same grouping that
    # will be applied to boxplot can be found from p-values.
    grouping_vars <- c(facet.by, x)
    comparison_vars <- c(fill.by, group.by) |> unique()
    if( is.null(comparison_vars) ){
        comparison_vars <- x
    }
    grouping_vars <- grouping_vars[ !grouping_vars %in% comparison_vars ]
    if( is.data.frame(p.value) && !all(grouping_vars %in% colnames(p.value)) ){
        stop("'p.value' must include the following columns: '",
            paste0(grouping_vars, collapse = "', '"), "'", call. = FALSE)
    }
    return(NULL)
}

# This function retrieves the data from TreeSE and outputs a data.frame, ready
# for the plotter function.
.get_data_for_boxplot <- function(
        tse, x = NULL, assay.type, features, row.var, col.var, group.by,
        pair.by = NULL, add.change = FALSE,
        colour.by = color.by, color.by = NULL,
        size.by = NULL, shape.by = NULL, facet.by = NULL,
        fill.by = NULL, add.proportion = FALSE, p.value = NULL,
        add.significance = FALSE,
        ...){
    # If assay.type is specified, get melted data
    all_vars <- c(x, group.by, colour.by, size.by, shape.by, facet.by, fill.by)
    if( !is.null(assay.type) ){
        # Specify whether to retrieve data from rowData or colData
        row_vars <- vapply(all_vars, function(x){
            x %in% colnames(rowData(tse))
        }, logical(1L))
        col_vars <- all_vars[ !row_vars ]
        row_vars <- all_vars[ row_vars ]
        #
        df <- meltSE(
            tse, assay.type = assay.type,
            col.var = "id",
            add.col = c(col.var, pair.by, col_vars),
            add.row = c(row.var, row_vars)
        )
    }
    # If row.var was specified, get the data from rowData
    if( !is.null(row.var) ){
        cols_to_select <- c(row.var, all_vars) |> unique()
        df <- rowData(tse)[, cols_to_select, drop = FALSE]
    }
    # If col.var was specified, get the data from colData
    if( !is.null(col.var) ){
        cols_to_select <- c(col.var, pair.by, all_vars) |> unique()
        df <- colData(tse)[, cols_to_select, drop = FALSE]
    }
    # Check that y-axis is numeric
    if( !is.numeric(df[[c(assay.type, col.var, row.var)]]) ){
        stop("Y-axis must be numeric.", call. = FALSE)
    }
    # Prevalence can be added only if values are non-negative
    is_negative <- any(!is.na(df[[c(assay.type, col.var, row.var)]]) &
        df[[c(assay.type, col.var, row.var)]]<0)

    # If user wants to add significance, but p-value was not defined, calculate
    # them.
    if( add.significance && is.null(p.value) ){
        p.value <- .calculate_significance(
            df, c(assay.type, col.var, row.var),
            x, facet.by, fill.by, group.by, pair.by,
            features, ...)
    }

    # If features were specified, subset data. The subsetting is done after
    # calculating p-values to ensure that they are calculated for whole data
    # instead of subset so that the correction is done correctly.
    if( !is.null(features) ){
        df <- df[ df[["FeatureID"]] %in% features, , drop = FALSE]
        if( !is.null(p.value) ){
            p.value <- p.value[
                p.value[["rownames"]] %in% features, , drop = FALSE]
        }
    }
    # Facets by rownames follow the order of features (or rownames) instead
    # of alphabetical order
    if( identical(facet.by, "rownames") ){
        levels <- unique(if( is.null(features) ) rownames(tse) else features)
        df[[facet.by]] <- factor(df[[facet.by]], levels = levels)
        if( !is.null(p.value) ){
            p.value[[facet.by]] <- factor(p.value[[facet.by]], levels = levels)
        }
    }

    # If user specified, calculate difference
    difference <- NULL
    if( add.change ){
        df <- .calculate_paired_difference(
            df, x, c(assay.type, col.var, row.var), pair.by, group.by, fill.by,
            facet.by)
        difference <- "difference"
    }
    # If both group.by and x are specified, the groups get them x-axis
    # position based on these both variables in boxplot layer. fill.by works
    # fine without this kind of modification.
    x.box <- group.by
    if( !is.null(x) && !is.null(group.by) ){
        x.box <- "x_box"
        df[[x.box]] <- interaction(df[[x]], df[[group.by]])
    }
    # If x-axis was not specify, specify it to be 0.
    remove.x.axis <- FALSE
    if( is.null(x) ){
        x <- "x_axis"
        df[[x]] <- 0
        remove.x.axis <- TRUE
        if( !is.null(p.value) ){
            p.value[[x]] <- 0
        }
    }
    # We add jitter to points manually. The problem is that ggplot evaluates
    # jitter for each layer separately when rendering the plot. We could specify
    # seed, but the problem comes from facetting. Even though, we know the
    # points' positions before facetting, they are not the same after facetting.
    # Setting manually the jitter for points is much easier for us.
    df <- .add_fixed_jitterdodge(
        df, x, c(assay.type, col.var, row.var), group.by, fill.by, facet.by,
        ...)
    df <- df |>
        as.data.frame()

    # Add p-values placement
    if( !is.null(p.value) ){
        p.value <- .add_p_value_position(
            p.value, x, c(assay.type, col.var, row.var), group.by, fill.by,
            facet.by, df, ...)
    }

    # Check that p.value data.frame has the correct grouping variables. If
    # group.by or fill.by were specified the comparisons were made based on
    # them. If they are not specified, the comparison were made based on x axis
    # variable. Check that this is correct.
    if( !is.null(p.value) && length(c(group.by, fill.by)) > 0L &&
            !all(c(p.value[["group1"]], p.value[["group2"]]) %in%
                df[[c(fill.by, group.by)[[1L]]]]) ){
        stop("Groups in p.value[['group1']] and p.value[['group2']] ",
            "must match with 'fill.by'/'group.by'.", call. = FALSE)
    } else if( !is.null(p.value) && length(c(group.by, fill.by)) == 0L &&
            !all(c(p.value[["group1"]], p.value[["group2"]]) %in% df[[x]]) ){
        stop("Groups in p.value[['group1']] and p.value[['group2']] ",
            "must match with 'x'.", call. = FALSE)
    }
    # If grouping variables were specified, x was used as group_by variable and
    # not as comparison variable.
    if( !is.null(p.value) && !is.null(x) && !all(p.value[[x]] %in% df[[x]])){
        stop("Groups in p.value[['", x, "']] ",
            "must match with 'x'.", call. = FALSE)
    }
    # If facetting is specified in the plot, the same facet variable should be
    # found from p values.
    if( !is.null(facet.by) && !is.null(p.value) &&
            !all(p.value[[facet.by]] %in% df[[facet.by]]) ){
        stop("Groups in p.value[['", facet.by, "']] ",
            "must match with 'facet.by'.", call. = FALSE)
    }

    # Add plotting options to attributes of the data.frame. Now the data.frame
    # includes all the information for plotting.
    attributes(df) <- c(
        attributes(df),
        value = c(assay.type, col.var, row.var),
        x = x,
        group.by = group.by,
        pair.by = pair.by,
        add.change = add.change,
        colour.by = colour.by,
        fill.by = fill.by,
        size.by = size.by,
        shape.by = shape.by,
        facet.by = facet.by,
        x.box = x.box,
        difference = difference,
        remove.x.axis = remove.x.axis
    )
    attributes(df)[["p.value"]] <- p.value
    return(df)
}

# This function calculates difference between paired samples.
#' @importFrom dplyr arrange across all_of group_by mutate lead
.calculate_paired_difference <- function(
        df, x, y, pair.by, group.by, fill.by, facet.by){
    # Calculate difference from each point to the next point of the same pair.
    # Lines are drawn in this order, and each segment gets the color of its
    # start point, i.e., the difference to the next point.
    df <- df |>
        as.data.frame() |>
        arrange(across(all_of(c(pair.by, x, group.by, fill.by)))) |>
        group_by(across(all_of(c(pair.by, facet.by)))) |>
        mutate(
            difference = lead(.data[[y]]) - .data[[y]]
        ) |>
        ungroup()
    return(df)
}

# This function adjust jitter and dodging for points. Jitter means random noise
# for points' positions while dodging means that we separate groups in x-axis.
# This functions works with similar logic than position_jitterdodge. Dodge for
# boxplot is set with ggplot.
#' @importFrom dplyr ungroup
.add_fixed_jitterdodge <- function(
        df, x, y, group.by, fill.by, facet.by,
        jitter.width = 0.3, jitter.height = 0, dodge.width = 0.8,
        point.offset = "jitter", ...){
    if( !.is_a_numeric(jitter.width) ){
        stop("'jitter.width' must be numeric.", call. = FALSE)
    }
    if( !.is_a_numeric(jitter.height) ){
        stop("'jitter.height' must be numeric.", call. = FALSE)
    }
    if( !(.is_a_numeric(dodge.width) && (dodge.width >=0 && dodge.width <=1)) ){
        stop("'dodge.width' must be numeric (0,1).", call. = FALSE)
    }
    # Check that the offset method can be found from the supported methods
    beeswarm_methods <- c("swarm", "compactswarm", "center", "hex", "square")
    vipor_methods <- c(
        "quasirandom", "pseudorandom", "smiley", "maxout", "frowney", "minout",
        "tukey", "tukeyDense")
    jitter_methods <- c("jitter", "none")
    if( !(.is_a_string(point.offset) &&
            point.offset %in% c(
                beeswarm_methods, vipor_methods, jitter_methods)) ){
        stop("'point.offset' must be a single character value from the ",
            "following options: '",
            paste0(
                sort(c(beeswarm_methods, vipor_methods, jitter_methods)),
                collapse = "', '"),
            "'", call. = FALSE)
    }
    # If user do not want to offset points, we disable jitter
    if( point.offset == "none" ){
        jitter.width <- jitter.height <- 0
    }
    # Determine dodge grouping variable, if any
    dodge_var <- if (!is.null(fill.by)) fill.by else group.by
    # Convert categorical x-axis to numeric
    df <- .categorical_x_to_numeric(df, x, facet.by, ...)
    # Apply dodge
    df <- .apply_dodge(df, x, dodge_var, dodge.width)
    # Apply offset based on specified method
    if( point.offset %in% vipor_methods ){
        df <- .apply_vipor_spread(
            df, x, y, facet.by, dodge_var, dodge.width, jitter.width,
            vipor.method = point.offset, ...)
    } else if( point.offset %in% beeswarm_methods ){
        df <- .apply_beeswarm(
            df, x, y, facet.by, dodge_var, dodge.width, jitter.width,
            beeswarm.method = point.offset, ...)
    } else{
        df <- .apply_jitter(
            df, x, y, dodge_var, dodge.width, jitter.width, jitter.height)
    }
    df <- df |> ungroup()
    return(df)
}

# This function converts categorical x axis values to numeric so that we can use
# them to determine position of points
#' @importFrom dplyr group_by across all_of mutate
.categorical_x_to_numeric <- function(df, x, facet.by, scales = "fixed", ...){
    # To disable "no visible binding for global variable" message in cmdcheck
    x_point <- NULL

    # Ensure that the data is in data.frame format
    df <- df |>
        as.data.frame()
    # If there are facets, we specify jitter and dodge for each one
    # separately
    if( scales %in% c("free", "free_x") ){
        df <- df |>
            group_by(across(all_of(facet.by)))
    }
    # Add point positions
    df <- df |>
        mutate(
            # Get original x-axis position
            x_point = as.numeric(factor(.data[[x]])),
            # If x-axis was not specified, move base x-axis back to 0 as they
            # are currently starting from 1.
            x_point = if(all(.data[[x]] == 0)) x_point - 1 else x_point
        )
    return(df)
}

# If there are grouping with group.by or fill.by, we add dodge so that points
# are aligned correctly with the boxplots.
#' @importFrom dplyr mutate n_distinct
.apply_dodge <- function(df, x, dodge.var, dodge.width){
    # To disable "no visible binding for global variable" message in cmdcheck
    x_point <- NULL
    df <- df |>
        mutate(
            # Add dodge if there are groups
            x_point = if( !is.null(dodge.var) && dodge.var != x ) {
                group_index <- as.numeric(factor(.data[[dodge.var]]))
                n_groups <- n_distinct(.data[[dodge.var]])
                x_dodged <- x_point +
                    (group_index - 1 - (n_groups - 1) / 2) * dodge.width /
                    n_groups
            } else{
                x_point
            }
        )
    return(df)
}

# This function adds random jitter to points.
#' @importFrom dplyr mutate
#' @importFrom stats runif
.apply_jitter <- function(
        df, x, y, dodge.var, dodge.width, jitter.width, jitter.height){
    # To disable "no visible binding for global variable" message in cmdcheck
    x_point <-  NULL

    # Calculate spreading
    max_spread <- .get_jitter_spread(
        df, x, dodge.var, dodge.width, jitter.width)
    # Apply jitter
    df <- df |>
        mutate(
            # Add jitter for x axis
            x_point = x_point + runif(n(), -max_spread/2, max_spread/2),
            # Add jitter for y-axis
            y_point = .data[[y]] + runif(n(), -jitter.height, jitter.height)
        )
    return(df)
}

# This function calculates the jitter spread based on grouping and user-defined
# jitter width.
#' @importFrom dplyr n_distinct
.get_jitter_spread <- function(df, x, dodge.var, dodge.width, jitter.width){
    # Get the number of groups. If the coloring/grouping is the same as x axis,
    # it is not taken into account as x axis already have separate placement for
    # points.
    dodge.var <- if( !is.null(dodge.var) && dodge.var != x ) dodge.var
    n_groups <- if (is.null(dodge.var)) 1L else
        n_distinct(df[[dodge.var]])
    # We adjust jitter x axis position based on dodge and the user-
    # specified jitter width.
    max_spread <- dodge.width / n_groups
    max_spread <- jitter.width * max_spread
    return(max_spread)
}

# This function adds beeswarm to points.
#' @importFrom utils getFromNamespace
#' @importFrom dplyr group_by across all_of group_modify arrange select
#' @importFrom scales rescale
.apply_beeswarm <- function(
        df, x, y, facet.by, dodge.var, dodge.width, jitter.width,
        beeswarm.method = "swarm", beeswarm.corral = "none", ...){
    .require_package("beeswarm")
    # To suppress cmdcheck warning:
    # '::' or ':::' import not declared from: ‘beeswarm’
    point_fun <- getFromNamespace("beeswarm", "beeswarm")

    # Add row IDs to preserve original order
    df[[".row_id"]] <- seq_len(nrow(df))

    # Calculate spreading of beeswarm
    max_spread <- .get_jitter_spread(
        df, x, dodge.var, dodge.width, jitter.width)
    # We apply beeswarm for each facet, x axis variable and group
    grouping_vars <- c(facet.by, x, dodge.var) |> unique()

    # Apply beeswarm
    df <- df |>
        group_by(across(all_of(grouping_vars))) |>
        group_modify(~{
            # We calculate beeswarm with beeswarm::beeswarm()
            swarm <- point_fun(
                .x[[y]],
                method = beeswarm.method,
                corral = beeswarm.corral,
                do.plot = FALSE
            )
            # We adjust beeswarm x axis position based on dodge and the user-
            # specified jitter-width
            x_scaled <- rescale(
                swarm[["x"]], to = c(-max_spread/2, max_spread/2))
            .x[["x_point"]] <- mean(.x[["x_point"]]) + x_scaled
            .x[["y_point"]] <- swarm[["y"]]
            return(.x)
        }) |>
        arrange(.data[[".row_id"]]) |>
        select(-all_of(".row_id"))
    return(df)
}

#' @importFrom utils getFromNamespace
#' @importFrom dplyr group_by across all_of group_modify arrange select
#' @importFrom scales rescale
.apply_vipor_spread <- function(
        df, x, y, facet.by, dodge.var, dodge.width, jitter.width,
        vipor.method, ...){
    .require_package("vipor")
    # To suppress cmdcheck warning:
    # '::' or ':::' import not declared from: ‘vipor’
    point_fun <- getFromNamespace("offsetSingleGroup", "vipor")
    # vipor cannot be used with NA values as it calculates density, and density
    # cannot be calculated if there are missing values
    if( anyNA(df[[y]]) ){
        stop("Please choose another offset method. The current option, ",
            "point.offset='", vipor.method, "', cannot be used with ",
            "missing values.", call. = FALSE)
    }

    # Add row IDs to preserve original order
    df[[".row_id"]] <- seq_len(nrow(df))

    # Calculate spreading of beeswarm
    max_spread <- .get_jitter_spread(
        df, x, dodge.var, dodge.width, jitter.width)
    # We apply offset for each facet, x axis variable and group
    grouping_vars <- c(facet.by, x, dodge.var) |> unique()
    # Apply offset function from vipor package
    df <- df |>
        group_by(across(all_of(grouping_vars))) |>
        group_modify(~{
            # vipor offsets for swarm effect
            x_offsets <- point_fun(
                .x[[y]],
                method = vipor.method
            )
            # Adjust x position based on dodge + jitter width
            x_scaled <- rescale(
                x_offsets, to = c(-max_spread/2, max_spread/2))
            .x[["x_point"]] <- mean(.x[["x_point"]]) + x_scaled
            .x[["y_point"]] <- .x[[y]]
            return(.x)
        }) |>
        arrange(.data[[".row_id"]]) |>
        select(-all_of(".row_id"))
    return(df)
}

# This function calculates significance between the groups
#' @importFrom dplyr group_by across all_of arrange ungroup
#' @importFrom stats as.formula
.calculate_significance <- function(
        df, y, x, facet.by, fill.by, group.by, pair.by, features,
        paired = !is.null(pair.by),
        significance.method = "wilcox.test", p.adjust.method = "fdr",
        mark.significance = FALSE, digits = 3, ...){
    #
    if( !.is_a_bool(paired) ){
        stop("'paired' must be TRUE or FALSE.", call. = FALSE)
    }
    supported_methods <- c("wilcox.test", "wilcoxon", "t-test", "t.test")
    if( !(.is_a_string(significance.method) &&
            significance.method %in% supported_methods) ){
        stop("'significance.method' must be a single character value from the ",
            "the following options: '",
            paste0(supported_methods, collapse = "', '"), "'", call. = FALSE)
    }
    if( !.is_a_string(p.adjust.method) ){
        stop("'p.adjust.method' must be a single character value, e.g. ",
            "\"fdr\" or \"none\".", call. = FALSE)
    }
    if( !.is_a_bool(mark.significance) ){
        stop("'mark.significance' must be TRUE or FALSE.", call. = FALSE)
    }
    if( !.is_an_integer(digits) ){
        stop("'digits' must be a single integer value.", call. = FALSE)
    }
    .require_package("rstatix")
    #
    # Get correct test function
    FUN <- if( significance.method %in% c("wilcox.test", "wilcoxon") )
        rstatix::wilcox_test else rstatix::t_test
    # Get variables. facet.by and x will specify the grouping variables, i.e.,
    # we test the significance for these groups separately.
    grouping_vars <- c(facet.by, x)
    # fill.by. and group.by specify groups for comparison. If they are not
    # specified, we make comparison between x axis groups.
    comparison_vars <- c(fill.by, group.by) |> unique()
    if( is.null(comparison_vars) ){
        comparison_vars <- x
    }
    grouping_vars <- grouping_vars[ !grouping_vars %in% comparison_vars ]
    # Run test
    pvals <- df |>
        as.data.frame() |>
        # Create grouping to test these groups separately
        group_by(across(all_of(grouping_vars))) |>
        # If we calculate paired analysis, sort data so that correct samples
        # are matched with correct subjects.
        arrange(across(all_of(pair.by))) |>
        # This runs pairwise comparisons automatically if there are more than 2
        # groups
        FUN(
            as.formula(paste0(y, " ~ ", comparison_vars)),
            paired = paired,
            p.adjust.method = "none"
            ) |>
        ungroup() |>
        rstatix::adjust_pvalue(method = p.adjust.method)
    # If user wants to mark only significance levels with asterisks
    if( mark.significance ){
        pvals <- pvals |>
            rstatix::add_significance()
    } else{
        # Otherwise we round p-values
        pvals <- pvals |>
            rstatix::p_round(digits = digits)
    }

    # If user specified features, subset the p-values
    if( !is.null(features) ){
        pvals <- pvals[pvals[["rownames"]] %in% features, , drop = FALSE]
        # Subset also metadata as the data in there is used to define p-value
        # placement
        temp <- attributes(pvals)[["args"]][["data"]]
        temp <- temp[temp[["rownames"]] %in% features, , drop = FALSE]
        attributes(pvals)[["args"]][["data"]] <- temp
    }

    return(pvals)
}

# Add positions of p-values to the data.frame
#' @importFrom dplyr group_by across all_of summarise rename mutate
.add_p_value_position <- function(
        pvals, x, y, group.by, fill.by, facet.by, df, dodge.width = 0.8,
        step.increase = 0.12, scales = "fixed", hide.ns = FALSE, ...){
    if( !.is_a_numeric(step.increase) ){
        stop("'step.increase' must be a single numeric value.", call. = FALSE)
    }
    # Drop non-significant comparisons before the brackets are placed, so that
    # the shown brackets are stacked without gaps. ggpubr::stat_pvalue_manual
    # would drop them only after the placement.
    pvals <- .remove_ns_pvalues(pvals, hide.ns)
    if( any(!c("y.position", "xmin", "xmax") %in% colnames(pvals)) ){
        # We could use rstatix::add_xy_position for calculating position for
        # p-values. However, that approach would only work for p-values
        # calculated with rstatix. That is why we calculate the positions
        # manually; we know the positions, they are defined based on positions
        # of box and points.
        # In order to work, ggpubr::stat_pvalue_manual requires y.position
        # and xmin and xmax.
        grouping_vars <- c(facet.by, x)
        comparison_vars <- c(fill.by, group.by) |> unique()
        if( is.null(comparison_vars) ){
            comparison_vars <- x
        }
        grouping_vars <- grouping_vars[ !grouping_vars %in% comparison_vars ]

        # Calculate x axis positions. They are defined based on x axis and
        # grouping. Each facet gets own positions.
        # Determine dodge grouping variable, if any
        dodge_var <- if (!is.null(fill.by)) fill.by else group.by
        # Convert categorical x-axis to numeric
        xpos <- .categorical_x_to_numeric(df, x, facet.by)
        # Apply dodge to get position of center of box
        xpos <- .apply_dodge(xpos, x, dodge_var, dodge.width)
        # Get the center and the highest value of each box. The value is
        # taken from both the original values and the plotted points as
        # points might be jittered in y axis.
        box_vars <- c(facet.by, x, grouping_vars, comparison_vars) |> unique()
        boxes <- xpos |>
            as.data.frame() |>
            group_by(across(all_of(box_vars))) |>
            summarise(
                x_point = .data[["x_point"]][[1L]],
                y_max = .max_finite(c(.data[[y]], .data[["y_point"]])),
                .groups = "drop") |>
            as.data.frame()
        # Add x position to p-values
        variables <- c(x, grouping_vars, comparison_vars, "x_point") |>
            unique()
        xpos <- xpos[, variables] |> unique()
        pvals <- pvals |>
            dplyr::left_join(xpos, by = setNames(
                c(comparison_vars, grouping_vars), c("group1", grouping_vars))
                ) |>
            rename(x1 = "x_point") |>
            dplyr::left_join(xpos, by = setNames(
                c(comparison_vars, grouping_vars), c("group2", grouping_vars))
                ) |>
            rename(x2 = "x_point") |>
            mutate(
                xmin = pmin(.data[["x1"]], .data[["x2"]]),
                xmax = pmax(.data[["x1"]], .data[["x2"]])
            ) |>
            dplyr::select(-all_of(c("x1", "x2")))

        # Calculate y axis positions. A bracket is placed above all the boxes
        # it spans, i.e., also above the boxes between the compared groups.
        # Brackets that overlap in x axis are stacked so that they do not
        # cross each other. The distances are relative to the y axis range
        # of the panel.
        panel <- if( !is.null(facet.by) ) as.character(pvals[[facet.by]]) else
            rep("all", nrow(pvals))
        box_panel <- if( !is.null(facet.by) )
            as.character(boxes[[facet.by]]) else rep("all", nrow(boxes))
        # Each facet has its own y range if y axis is free. Otherwise, all
        # facets share the same range.
        free_y <- scales %in% c("free", "free_y")
        y_vals <- c(df[[y]], df[["y_point"]])
        y_panel <- if( !is.null(facet.by) && free_y )
            rep(as.character(df[[facet.by]]), 2L) else
            rep("all", length(y_vals))
        y.position <- rep(NA_real_, nrow(pvals))
        for( pan in unique(panel) ){
            ind <- which(panel == pan)
            vals <- y_vals[ y_panel == (if(free_y) pan else "all") ]
            vals <- vals[ is.finite(vals) ]
            y_range <- if( length(vals) > 0L ) diff(range(vals)) else 0
            # If all the values are equal, use the value itself as a scale.
            if( y_range == 0 ){
                y_range <- if( length(vals) > 0L && vals[[1L]] != 0 )
                    abs(vals[[1L]]) else 1
            }
            step <- step.increase * y_range
            panel_boxes <- boxes[box_panel == pan, , drop = FALSE]
            # Get the highest value among the boxes that each bracket spans
            base <- vapply(ind, function(i){
                spanned <- panel_boxes[["x_point"]] >=
                    pvals[["xmin"]][[i]] - 1e-8 &
                    panel_boxes[["x_point"]] <= pvals[["xmax"]][[i]] + 1e-8
                .max_finite(panel_boxes[["y_max"]][spanned])
            }, numeric(1L))
            y.position[ind] <- .stack_brackets(
                pvals[["xmin"]][ind], pvals[["xmax"]][ind], base + step, step)
        }
        pvals[["y.position"]] <- y.position
    }
    return(pvals)
}

# This function returns maximum of finite values or NA if there are none.
.max_finite <- function(x){
    x <- x[ is.finite(x) ]
    res <- if( length(x) > 0L ) max(x) else NA_real_
    return(res)
}

# This function stacks brackets so that brackets overlapping in x axis do not
# cross each other. Brackets are placed from the narrowest to the widest; each
# bracket is placed at its minimum height, or a step above the brackets it
# overlaps with if they are higher.
.stack_brackets <- function(xmin, xmax, base, step){
    y <- rep(NA_real_, length(base))
    ord <- order(xmax - xmin, xmin, xmax)
    placed <- integer(0L)
    for( i in ord ){
        if( is.na(base[[i]]) || is.na(xmin[[i]]) || is.na(xmax[[i]]) ){
            next
        }
        overlap <- placed[
            xmin[placed] <= xmax[[i]] + 1e-8 & xmax[placed] >= xmin[[i]] - 1e-8]
        y[[i]] <- max(c(base[[i]], y[overlap] + step))
        placed <- c(placed, i)
    }
    return(y)
}

# This function is the main plotter function
#' @importFrom stats as.formula
.plot_boxplot <- function(
        df, add.box = TRUE, add.points = TRUE, scales = "fixed",
        add.proportion = FALSE, add.threshold = FALSE,
        nrow = NULL, ncol = NULL, ...){
    if( !.is_a_string(scales) ){
        stop("'scales' must be a string.", call. = FALSE)
    }
    if( !(is.null(nrow) || .is_an_integer(nrow)) ){
        stop("'nrow' must be a single integer.", call. = FALSE)
    }
    if( !(is.null(ncol) || .is_an_integer(ncol)) ){
        stop("'ncol' must be a single integer.", call. = FALSE)
    }
    #
    # Initialize the plot
    p <- ggplot(df, aes(
        x = .data[[!!attributes(df)[["x"]]]],
        y = .data[[!!attributes(df)[["value"]]]],
        group = !!.data_or_null(attributes(df)[["group.by"]])
    ))
    # Add boxplot
    if( add.box ){
        p <- .add_boxplot_layer(p, df, add.points, ...)
    }
    # Add optional points layer
    if( add.points ){
        p <- .add_points_layer(p, df, ...)
    }
    # Add lines connecting points
    if( !is.null(attributes(df)[["pair.by"]]) ){
        p <- .add_line_layers(p, df, ...)
    }
    # If user wants to add prevalence bar under the boxplot
    if( add.proportion ){
        p <- .add_prevalence_bar(p, df, scales, ...)
    }
    # If user wants to add horizontal line to y-axis to denote threshold
    if( add.threshold || add.proportion ){
        p <- .add_threshold_line(p, ...)
    }
    # If facetting was specified, split plot to separate panels
    if( !is.null(attributes(df)[["facet.by"]]) ){
        p <- p +
            facet_wrap(
                as.formula(paste("~", attributes(df)[["facet.by"]])),
                scales = scales,
                nrow = nrow,
                ncol = ncol
            )
    }
    # If user wants to add p values
    if( !is.null(attributes(df)[["p.value"]]) ){
        p <- .add_pvalues_to_boxplot(p, df, ...)
    }
    # Adjust themes and titles
    p <- .adjust_boxplot_theme(p, df, add.box, ...)
    return(p)
}

# Map an aesthetic to a column, or to nothing if the column name is NULL. The
# name is injected into the mapping so that it is not evaluated in the data,
# where columns named, e.g., "x", "y" or "df" would mask the variables (#239).
#' @importFrom rlang expr
.data_or_null <- function(var){
    if( is.null(var) ) NULL else expr(.data[[!!var]])
}

# This function adds boxplot layer
.add_boxplot_layer <- function(
        p, df, add.points, box.alpha = 0.5, dodge.width = 0.8, box.width = 0.75,
        point.shape = 21, outlier.size = NULL,
        outlier.colour = outlier.color, outlier.color = NULL,
        outlier.alpha = NULL, outlier.shape = NULL, ...){
    if( !.is_a_numeric(box.width) ){
        stop("'box.width' must be numeric.", call. = FALSE)
    }
    if( !(is.null(outlier.size) || .is_a_numeric(outlier.size)) ){
        stop("'outlier.size' must be NULL or a single numeric value.",
            call. = FALSE)
    }
    if( !(is.null(outlier.alpha) || .is_a_numeric(outlier.alpha)) ){
        stop("'outlier.alpha' must be NULL or a single numeric value.",
            call. = FALSE)
    }
    if( !(is.null(outlier.colour) || .is_a_string(outlier.colour)) ){
        stop("'outlier.colour' must be NULL or a single character value.",
            call. = FALSE)
    }
    if( !(is.null(outlier.shape) || length(outlier.shape) == 1L) ){
        stop("'outlier.shape' must be NULL or a single value.",
            call. = FALSE)
    }
    # Optional styling of outliers. Only the specified ones are passed so
    # that ggplot2 defaults are used otherwise.
    outlier_args <- list(
        outlier.size = outlier.size, outlier.colour = outlier.colour,
        outlier.alpha = outlier.alpha)
    outlier_args <- outlier_args[ lengths(outlier_args) > 0L ]
    if( is.null(outlier.shape) ){
        outlier.shape <- point.shape
    }
    p <- p + do.call(geom_boxplot, c(list(
        mapping = aes(
            fill = !!.data_or_null(attributes(df)[["fill.by"]]),
            group = !!.data_or_null(attributes(df)[["x.box"]])
            ),
        # If user wants to add points, we do not add outliers as otherwise they
        # would be plotted twice.
        outlier.shape = if(add.points) NA else outlier.shape,
        alpha = box.alpha,
        # For boxplot, we can use ggplot's dodging functionality as these
        # positions are deterministic. For points, we set them manually with the
        # jitter.
        position = position_dodge(width = dodge.width),
        width = box.width
    ), outlier_args))
    return(p)
}

# This function adds points to plot
.add_points_layer <- function(
        p, df,
        x = NULL, y = NULL,
        point.alpha = 0.65, point.size = 2, point.shape = 19L,
        point.colour = point.color, point.color = "grey70", ...){
    # The column names are injected with !! so that they are not looked up
    # from the data, where columns named, e.g., "x" or "y" would mask them.
    x <- if( !is.null(x) ) x else "x_point"
    y <- if( !is.null(y) ) y else "y_point"
    args <- list(
        mapping = aes(
            x = .data[[!!x]],
            y = .data[[!!y]],
            colour = !!.data_or_null(attributes(df)[["colour.by"]]),
            shape = !!.data_or_null(attributes(df)[["shape.by"]]),
            size = !!.data_or_null(attributes(df)[["size.by"]]),
            fill = !!.data_or_null(attributes(df)[["fill.by"]])
        ),
        shape = if(is.null(attributes(df)[["shape.by"]])) point.shape,
        alpha = point.alpha,
        size = if(is.null(attributes(df)[["size.by"]])) point.size,
        colour = if(is.null(attributes(df)[["colour.by"]])) point.colour
    )
    args <- args[ lengths(args) > 0 ]
    p <- p + do.call(geom_point, args)
    return(p)
}

# This function connects points with a line
.add_line_layers <- function(
        p, df, line.alpha = 0.5, linetype = 1, linewidth = 1,
        line.colour = line.color, line.color = "grey70", ...){
    # To disable "no visible binding for global variable" message in cmdcheck
    x_point <- y_point <- NULL
    args <- list(
        mapping = aes(
            x = x_point,
            y = y_point,
            group = .data[[!!attributes(df)[["pair.by"]]]],
            color = !!.data_or_null(attributes(df)[["difference"]])
        ),
        alpha = line.alpha,
        linetype = linetype,
        linewidth = linewidth,
        colour = if(is.null(attributes(df)[["difference"]])) line.colour
    )
    args <- args[ lengths(args) > 0 ]
    p <- p + do.call(geom_path, args)
    # If user wanted to also visualize difference between consecutive samples,
    # we improve the color scale to blue-white-red
    if( !is.null(attributes(df)[["difference"]]) ){
        p <- p + scale_color_gradient2(
            low = "blue", mid = "white", high = "red",
            limits = c(
                -max(abs(df[[attributes(df)[["difference"]]]])),
                max(abs(df[[attributes(df)[["difference"]]]])))
            )
    }
    return(p)
}

# This function adds bar under the boxplot to denote prevalence.
#' @importFrom dplyr group_by across all_of mutate
.add_prevalence_bar <- function(
        p, df, scales, threshold = 0, dodge.width = 0.8, ...){
    # To disable "no visible binding for global variable" message in cmdcheck
    min_val <- max_val <- x_point <- width <- y_pos <- heigth <- prevalence <-
        NULL
    if( !.is_a_numeric(threshold) ){
        stop("'threshold' must be a single numeric value.", call. = FALSE)
    }
    if( !(.is_a_numeric(dodge.width) && (dodge.width >=0 && dodge.width <=1)) ){
        stop("'dodge.width' must be numeric (0,1).", call. = FALSE)
    }
    #
    # Get bar width based on box width
    bar_width <- .get_barplot_width(df, ...)
    # Determine dodge grouping variable, if any
    dodge_var <- if (!is.null(attributes(df)[["fill.by"]]))
        attributes(df)[["fill.by"]] else attributes(df)[["group.by"]]
    # Convert categorical x-axis to numeric
    df_prev <- .categorical_x_to_numeric(
        df, attributes(df)[["x"]], attributes(df)[["facet.by"]])
    # Apply dodge
    df_prev <- .apply_dodge(
        df_prev, attributes(df)[["x"]], dodge_var, dodge.width)

    # Calculate prevalence
    grouping_var <- c(
        "x_point", attributes(df)[["facet.by"]],
        attributes(df)[["group.by"]], attributes(df)[["fill.by"]]) |> unique()
    df_prev <- df_prev |>
        group_by(across(all_of(grouping_var))) |>
        summarise(
            prevalence = mean(
                .data[[attributes(df)[["value"]]]] > threshold, na.rm = TRUE),
            min_val = min(.data[[attributes(df)[["value"]]]], na.rm = TRUE),
            max_val = max(.data[[attributes(df)[["value"]]]], na.rm = TRUE),
            .groups = "keep"
            ) |>
        ungroup()

    # Depending on the scales, bar height can also be shared by facets. If the
    # y-axis is free, we adjust the height for each facet separately.
    if( scales %in% c("free", "free_y") ){
        grouping_var <- c(attributes(df)[["facet.by"]]) |> unique()
        df_prev <- df_prev |>
            group_by(across(all_of(grouping_var)))
    }
    # Calculate bars' y-position, height and width of the bar
    df_prev <- df_prev |>
        mutate(
            y_pos = min(min_val) - (max(max_val) - min(min_val))*0.1,
            heigth = (max(max_val) - min(min_val))*0.025,
            width = bar_width
        )

    # Add prevalence bar plot
    p <- p +
        # White background bar
        geom_rect(
            data = df_prev,
            mapping = aes(
                xmin = x_point - width / 2,
                xmax = x_point + width / 2,
                ymin = y_pos - heigth / 2,
                ymax = y_pos + heigth / 2),
            fill = "white", color = "black", inherit.aes = FALSE) +
        # Filled bar
        geom_rect(
            data = df_prev,
            mapping = aes(
                xmin = x_point - width / 2,
                xmax = x_point - width / 2 + prevalence * width,
                ymin = y_pos - heigth / 2,
                ymax = y_pos + heigth / 2),
            fill = "black", inherit.aes = FALSE)
    return(p)
}

# This function calculates the width of the prevalence bar plot based on width
# of boxplot.
.get_barplot_width <- function(df, box.width = 0.75, bar.width = NULL, ...){
    if( !(is.null(bar.width) || .is_a_numeric(bar.width)) ){
        stop("'bar.width' must be numeric.", call. = FALSE)
    }
    #
    if( is.null(bar.width) ){
        # If facetting is not specified, the bar width is simply the boxplot
        # width divided by number of groups as we have to fit all boxes
        # side-by-side.
        bar.width <- (1 - (1-box.width))
        # Get number of unique groups specified by groups
        grouping_vars <- c(
            attributes(df)[["group.by"]], attributes(df)[["fill.by"]]) |>
            unique()
        grouping_vars <- grouping_vars[
            !grouping_vars %in% attributes(df)[["x"]] ]
        n_groups <- nrow(unique(df[, grouping_vars, drop = FALSE]))
        n_groups <- if( n_groups == 0L ) 1L else n_groups
        # If grouping was not specified, we have to take into account the
        # number of x axis variables.
        n_xaxis <- length(unique(df[[attributes(df)[["x"]]]]))
        n_groups <- if( n_groups == 0L ) 1/n_xaxis else n_groups
        bar.width <- bar.width / n_groups
    }
    return(bar.width)
}

# Add horizontal line to plot to denote threshold
.add_threshold_line <- function(p, threshold = 0, ...){
    if( !.is_a_numeric(threshold) ){
        stop("'threshold' must be a single numeric value.", call. = FALSE)
    }
    p <- p + geom_hline(yintercept = threshold, linetype = 2)
    return(p)
}

# Remove non-significant comparisons in the same way as the 'hide.ns'
# argument of ggpubr::stat_pvalue_manual.
.remove_ns_pvalues <- function(pvals, hide.ns = FALSE){
    if( !(.is_a_bool(hide.ns) || (.is_a_string(hide.ns) &&
            hide.ns %in% c("p", "p.adj"))) ){
        stop("'hide.ns' must be TRUE, FALSE, \"p\" or \"p.adj\".",
            call. = FALSE)
    }
    cols <- colnames(pvals)
    keep <- rep(TRUE, nrow(pvals))
    if( isTRUE(hide.ns) ){
        if( "p.adj.signif" %in% cols ){
            keep <- pvals[["p.adj.signif"]] != "ns"
        } else if( "p.adj" %in% cols ){
            keep <- pvals[["p.adj"]] <= 0.05
        } else if( "p.signif" %in% cols ){
            keep <- pvals[["p.signif"]] != "ns"
        } else if( "p" %in% cols ){
            keep <- pvals[["p"]] <= 0.05
        }
    } else if( identical(hide.ns, "p") && "p" %in% cols ){
        keep <- pvals[["p"]] <= 0.05
    } else if( identical(hide.ns, "p.adj") && "p.adj" %in% cols ){
        keep <- pvals[["p.adj"]] <= 0.05
    }
    keep[ is.na(keep) ] <- FALSE
    pvals[keep, , drop = FALSE]
}

# This function adds user-defined p-values to the plot
.add_pvalues_to_boxplot <- function(p, df, step.increase = NULL, ...){
    .require_package("ggpubr")
    # step.increase is already used when the positions of brackets were
    # calculated. That is why it is not passed to ggpubr, as otherwise it would
    # be applied twice.
    # Add p-values. If all comparisons were hidden (hide.ns), there is
    # nothing to draw.
    pvals <- attributes(df)[["p.value"]]
    if( nrow(pvals) == 0L ){
        return(p)
    }
    p <- p + ggpubr::stat_pvalue_manual(pvals, ...)
    return(p)
}

# This function adjust the theme and titles of the plot
.adjust_boxplot_theme <- function(p, df, add.box, ...){
    p <- p + theme_classic()
    # If user did not specify x-axis, we remove all the titles and ticks from
    # x-axis.
    if( attributes(df)[["remove.x.axis"]] ){
        p <- p + theme(
            axis.title.x = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank()
            )
    } else{
        # Otherwise, we add correct title from original variable name
        p <- p + labs(
            x = attributes(df)[["x"]]
        )
    }
    # If user did not want to add boxplot player, the x axis is currently
    # numeric because of point layer. Make it categorical.
    if( !add.box ){
        p <- p + scale_x_discrete(limits = levels(
            as.factor(df[[attributes(df)[["x"]]]])))
    }
    # Add correct titles for aesthetics. The titles are the original variable
    # names.
    if( !is.null(attributes(df)[["fill.by"]]) ){
        p <- p + labs(fill = attributes(df)[["fill.by"]])
    }
    if( !is.null(attributes(df)[["colour.by"]]) ){
        p <- p + labs(colour = attributes(df)[["colour.by"]])
    }
    if( attributes(df)[["add.change"]] ){
        p <- p + labs(colour = "Difference")
    }
    if( !is.null(attributes(df)[["shape.by"]]) ){
        p <- p + labs(shape = attributes(df)[["shape.by"]])
    }
    if( !is.null(attributes(df)[["size.by"]]) ){
        p <- p + labs(size = attributes(df)[["size.by"]])
    }

    # Adjust colors
    if( !is.null(attributes(df)[["colour.by"]]) ){
        name <- attributes(df)[["colour.by"]]
        vals <- df[[name]]
        p <- .resolve_plot_colours(
            p, vals, name,
        )
    }
    if( !is.null(attributes(df)[["fill.by"]]) ){
        name <- attributes(df)[["fill.by"]]
        vals <- df[[name]]
        p <- .resolve_plot_colours(
            p, vals, name, fill = TRUE
        )
    }

    return(p)
}
