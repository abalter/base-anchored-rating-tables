# Base-anchored tables from a fitted model
#
#   g_S(x_S) = sum over R subset of S of (-1)^(|S| - |R|) * y(x_R, b_{-R})
#
# where y is the model's prediction on the link scale, x_R holds the variables
# in R at their table values, and every other variable is at its base level.
#
# Requires: dplyr, tidyr, tibble. Works with any model that has a predict()
# method returning link-scale predictions (glm, mgcv::gam, mgcv::bam). For
# other model classes, pass your own `predict_fun`.

library(dplyr)
library(tidyr)
library(tibble)

# ---- helpers ----------------------------------------------------------------

# Link-scale prediction. For bam() models fitted with discrete = TRUE, turn the
# discretised prediction shortcut off so that predictions are exact.
predict_link <- function(model, newdata) {
    if (inherits(model, "bam")) {
        as.numeric(predict(model, newdata = newdata, type = "link", discrete = FALSE))
    } else {
        as.numeric(predict(model, newdata = newdata, type = "link"))
    }
}

# Names of every variable the model needs for prediction (offset variables
# included, response excluded).
model_vars <- function(model) {
    if (!is.null(model$pred.formula)) {
        all.vars(model$pred.formula)
    } else {
        all.vars(stats::delete.response(stats::terms(model)))
    }
}

# Give `value` the same type as the column `template` it stands in for, so that
# factors keep their full set of levels (and their ordering) in newdata.
cast_like <- function(value, template, name) {
    if (is.null(template)) {
        stop("Variable '", name, "' is not a column of `data`.", call. = FALSE)
    }
    if (is.factor(template)) {
        value <- as.character(value)
        bad <- setdiff(value, levels(template))
        if (length(bad) > 0) {
            stop("'", paste(bad, collapse = "', '"), "' is not a level of '", name, "'.",
                 call. = FALSE)
        }
        factor(value, levels = levels(template), ordered = is.ordered(template))
    } else if (is.character(template)) {
        as.character(value)
    } else if (is.logical(template)) {
        as.logical(value)
    } else {
        as.numeric(value)
    }
}

# Default table levels for a variable: every level of a factor, or every
# distinct observed value of anything else.
default_levels <- function(template) {
    if (is.factor(template)) levels(template) else sort(unique(template))
}

# ---- the table for one variable set -----------------------------------------

#' Base-anchored table g_S for the variable set `vars`
#'
#' @param model  Fitted model.
#' @param vars   Character vector naming the variables in S. Use character(0)
#'               for the constant g_0 = y(b), the log base rate.
#' @param base   Named list giving the base level of EVERY variable the model
#'               uses, including any offset variable (e.g. Exposure = 1).
#' @param data   The data the model was fitted to. Used only for column types,
#'               factor levels, and the default table levels. No averaging over
#'               `data` takes place.
#' @param levels Optional named list of the values to tabulate for some or all
#'               of `vars`, e.g. list(DrivAge = 18:90). Defaults to every
#'               factor level / every distinct observed value.
#' @param predict_fun Function(model, newdata) returning link-scale predictions.
#'
#' @return A tibble with one row per cell x_S: the columns in `vars`, then
#'         `g` (link scale; zero whenever any variable is at base) and
#'         `r = exp(g)` (the multiplicative factor for a log-link model).
g_S <- function(model,
                vars = character(0),
                base,
                data,
                levels = NULL,
                predict_fun = predict_link) {

    vars   <- unique(as.character(vars))
    needed <- model_vars(model)

    not_in_model <- setdiff(vars, needed)
    if (length(not_in_model) > 0) {
        stop("Not model variables: ", paste(not_in_model, collapse = ", "), call. = FALSE)
    }
    no_base <- setdiff(needed, names(base))
    if (length(no_base) > 0) {
        stop("`base` needs a level for: ", paste(no_base, collapse = ", "), call. = FALSE)
    }

    # The base cell b, one typed value per model variable.
    base_cell <- lapply(
        stats::setNames(needed, needed),
        function(v) cast_like(base[[v]], data[[v]], v)
    )

    # The cells x_S to tabulate: the full cross of the levels of each variable in S.
    if (length(vars) == 0) {
        grid <- tibble(.rows = 1)
    } else {
        table_levels <- lapply(
            stats::setNames(vars, vars),
            function(v) {
                vals <- if (!is.null(levels[[v]])) levels[[v]] else default_levels(data[[v]])
                cast_like(vals, data[[v]], v)
            }
        )
        grid <- tidyr::expand_grid(!!!table_levels)
    }

    # Every subset R of S, from the empty set up to S itself.
    subsets <- list(character(0))
    for (m in seq_along(vars)) {
        subsets <- c(subsets, utils::combn(vars, m, simplify = FALSE))
    }

    # Inclusion-exclusion: variables in R at their table values, all others at base.
    g <- numeric(nrow(grid))
    for (R in subsets) {
        newdata <- grid
        for (v in setdiff(needed, R)) newdata[[v]] <- base_cell[[v]]
        sign <- (-1)^(length(vars) - length(R))
        g <- g + sign * predict_fun(model, newdata[needed])
    }

    grid$g <- g
    grid$r <- exp(g)
    grid
}

# ---- rating policies from a set of tables -----------------------------------

#' Rate policies by table lookup
#'
#' Looks each policy up in every table by that table's own variables and adds
#' the entries on the link scale. Comparing the result with the model's own
#' predictions is the fidelity check.
#'
#' @param tables  A list of tibbles returned by g_S(). Include the constant,
#'                g_S(model, character(0), ...), as one of them.
#' @param newdata Policies to rate. Their values must appear in the tables.
#'
#' @return `newdata` with two added columns: `y_tables` (link scale) and
#'         `rate_tables = exp(y_tables)`.
rate_from_tables <- function(tables, newdata) {
    y <- numeric(nrow(newdata))
    for (tab in tables) {
        by <- setdiff(names(tab), c("g", "r"))
        if (length(by) == 0) {
            y <- y + tab$g
        } else {
            looked_up <- dplyr::left_join(newdata[by], tab[c(by, "g")], by = by)
            if (anyNA(looked_up$g)) {
                stop("Some policies have no row in the table for: ",
                     paste(by, collapse = ", "), call. = FALSE)
            }
            y <- y + looked_up$g
        }
    }
    newdata$y_tables    <- y
    newdata$rate_tables <- exp(y)
    newdata
}
