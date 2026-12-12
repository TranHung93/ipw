# ==========================================================================
# Internal helpers shared by ipwpoint() and ipwtm()
# ==========================================================================

.valid_links <- list(
  binomial = c("logit", "probit", "cauchit", "log", "cloglog"),
  ordinal  = c("logit", "probit", "cauchit", "cloglog")
)

.check_link <- function(family, link) {
  valid <- .valid_links[[family]]
  if (is.null(valid)) return(invisible(TRUE))
  if (is.null(link) || length(link) != 1 || !(link %in% valid)) {
    stop("Invalid 'link' specified for family = \"", family, "\". Must be one of: ",
         paste(sprintf('"%s"', valid), collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

.polr_method <- function(link) {
  switch(link, logit = "logistic", probit = "probit", cloglog = "cloglog", cauchit = "cauchit")
}

.check_trunc <- function(trunc) {
  if (!is.null(trunc) &&
      (!is.numeric(trunc) || length(trunc) != 1 || is.na(trunc) || trunc < 0 || trunc > 0.5)) {
    stop("'trunc' must be a single numeric percentile between 0 and 0.5.", call. = FALSE)
  }
  invisible(TRUE)
}

# Arguments in `...` that would change which rows the exposure models are
# fitted on, or replace what ipwpoint()/ipwtm() set, are an error: the weights
# are computed for every row of 'data', so a model fitted on fewer rows gives
# wrong weights (ifelse() recycles the fitted probabilities). A name that is
# a prefix of one of these is caught too, because R matches it partially.
.check_dots <- function(dots, fun) {
  reserved <- c("subset", "na.action", "data", "formula", "family")
  nms <- names(dots)
  nms <- nms[!is.na(nms) & nzchar(nms)]
  bad <- nms[vapply(nms, function(nm) any(startsWith(reserved, nm)), logical(1))]
  if (length(bad) > 0) {
    stop("Argument", if (length(bad) > 1) "s", " ", paste(sprintf("'%s'", bad), collapse = ", "),
         " cannot be passed to ", fun, "() through '...' (", paste(reserved, collapse = ", "),
         " are set by ", fun, "(), which needs the models fitted on all rows of 'data'). ",
         "To use part of the data, subset the data before calling ", fun,
         "(), e.g. data = subset(mydata, v == 1).", call. = FALSE)
  }
  invisible(TRUE)
}

# Number of observations an exposure model was fitted on
.n_fitted <- function(mod) {
  if (inherits(mod, "coxph")) mod$n else NROW(mod$fitted.values)
}

# Every exposure model must be fitted on the rows the weights are computed for
.check_n_fitted <- function(mod, expected, fun) {
  n_fit <- .n_fitted(mod)
  if (!identical(as.integer(n_fit), as.integer(expected))) {
    stop("An exposure model in ", fun, "() was fitted on ", n_fit, " rows, but ",
         expected, " were expected, so the weights would be wrong. Do not pass ",
         "arguments that drop rows (such as subset or na.action) through '...'; ",
         "subset the data before calling ", fun, "().", call. = FALSE)
  }
  invisible(TRUE)
}

# Infinite values in numeric model variables give an error that names them
.check_infinite <- function(data, vars) {
  inf_vars <- vars[vapply(vars, function(v) {
    x <- data[[v]]
    is.numeric(x) && any(is.infinite(x))
  }, logical(1))]
  if (length(inf_vars) > 0) {
    stop("Non-finite (infinite) values detected in: ", paste(inf_vars, collapse = ", "), ".", call. = FALSE)
  }
  invisible(TRUE)
}

# A 0/1 exposure stored as a factor or character is converted by its labels,
# so the order of factor levels cannot swap the two exposure values.
.as_binary01 <- function(x) {
  if ((is.factor(x) || is.character(x)) && all(as.character(x) %in% c("0", "1"))) {
    as.numeric(as.character(x))
  } else {
    x
  }
}

# A character exposure has no defined order: as.factor() would sort it alphabetically
.check_ordinal_exposure <- function(x) {
  if (is.character(x)) {
    stop("Ordinal exposure is a character vector, whose order is not defined ",
         "(it would be sorted alphabetically). Use an ordered factor or numeric codes.",
         call. = FALSE)
  }
  if (is.factor(x) && !is.ordered(x) &&
      anyNA(suppressWarnings(as.numeric(levels(x))))) {
    warning("Ordinal exposure is an unordered factor; its levels are used in the order ",
            paste(levels(x), collapse = " < "), ". Use an ordered factor to make the ",
            "order explicit.", call. = FALSE)
  }
  invisible(TRUE)
}

# Column name from an unquoted symbol or a string
.get_col_name <- function(expr) {
  if (is.symbol(expr) || is.character(expr)) as.character(expr) else deparse(expr, width.cutoff = 500)
}

# Build "lhs ~ rhs" from a one-sided formula, keeping its environment. The
# right-hand side is used as written, so offset(), "- 1" and "." are kept.
.build_model_formula <- function(lhs_str, rhs_formula) {
  rhs <- rhs_formula[[length(rhs_formula)]]
  lhs <- parse(text = lhs_str, keep.source = FALSE)[[1]]
  stats::as.formula(call("~", lhs, rhs), env = environment(rhs_formula))
}

# Truncate weights at the trunc and 1 - trunc quantiles. With 'keep' (a
# logical vector: the focal group of ATT/ATC weights, whose weights are 1 by
# definition), the quantiles are taken over the other rows only, only those
# rows are clipped, and the kept rows are returned unchanged.
.truncate_weights <- function(w, trunc, keep = NULL) {
  if (is.null(keep) || !any(keep)) {
    q <- stats::quantile(w, probs = c(trunc, 1 - trunc), na.rm = TRUE, names = FALSE)
    return(pmin(pmax(w, q[1]), q[2]))
  }
  out <- w
  if (any(!keep)) out[!keep] <- .truncate_weights(w[!keep], trunc)
  out
}

# Matrix of fitted probabilities (n rows, one column per level, named by level)
# from predict(<multinom/polr>, type = "probs"). Handles the vector that
# multinom returns for a two-level exposure (P of the second level), and the
# vector returned for a single row.
.prob_matrix <- function(probs, levels_all, n) {
  if (is.null(dim(probs))) {
    if (length(levels_all) == 2L && length(probs) == n) {
      probs <- cbind(1 - probs, probs)
    } else {
      probs <- matrix(probs, nrow = n, byrow = TRUE)
    }
    colnames(probs) <- levels_all
  }
  as.matrix(probs)
}

# Probability of the observed category from predict(<multinom/polr>, type = "probs").
# Columns are matched by level name, never by position.
.prob_of_observed <- function(probs, obs, levels_all) {
  probs <- .prob_matrix(probs, levels_all, length(obs))
  idx <- match(as.character(obs), colnames(probs))
  if (anyNA(idx)) {
    stop("Observed exposure levels do not match fitted probability levels: ",
         paste(unique(as.character(obs)[is.na(idx)]), collapse = ", "), call. = FALSE)
  }
  probs[cbind(seq_len(nrow(probs)), idx)]
}

# Add default arguments unless the user supplied them through `...`
.with_defaults <- function(args, dots, defaults) {
  defaults <- defaults[setdiff(names(defaults), names(dots))]
  c(args, defaults, dots)
}

# Replace data copies that do.call() inlines into a model's call with the
# user's own expressions, so print()/summary() of the model stay readable.
.tidy_model_call <- function(mod, replacements) {
  if (is.null(mod) || is.null(mod$call)) return(mod)
  for (nm in names(replacements)) {
    if (!is.null(mod$call[[nm]]) && !is.null(replacements[[nm]])) {
      mod$call[[nm]] <- replacements[[nm]]
    }
  }
  mod
}

# ---- Generalized additive models (mgcv) --------------------------------------

.smooth_fns <- c("s", "te", "ti", "t2")

# TRUE if a formula calls an mgcv smooth such as s(x), te(x, z) or mgcv::s(x).
# Only function calls count: a covariate that happens to be named s, te, ti or
# t2 is an ordinary variable.
.uses_smooths <- function(f) {
  if (is.null(f)) return(FALSE)
  is_smooth_call <- function(e) {
    if (!is.call(e)) return(FALSE)
    fn <- e[[1]]
    if (is.name(fn) && as.character(fn) %in% .smooth_fns) return(TRUE)
    if (is.call(fn) && identical(fn[[1]], as.name("::")) &&
        as.character(fn[[3]]) %in% .smooth_fns) return(TRUE)
    any(vapply(as.list(e)[-1], is_smooth_call, logical(1)))
  }
  is_smooth_call(f)
}

.require_mgcv <- function() {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is needed for smooth terms (s(), te(), ti(), t2()). ",
         "Please install it.", call. = FALSE)
  }
}

# Give a formula an environment in which s(), te(), ti() and t2() are mgcv's,
# so smooth terms work without the user attaching mgcv.
.gam_formula <- function(form) {
  env <- new.env(parent = environment(form))
  for (fn in .smooth_fns) assign(fn, getExportedValue("mgcv", fn), envir = env)
  environment(form) <- env
  form
}

# Fit a GLM, or a GAM when the formula has smooth terms. `args` holds formula,
# data, family and any further arguments for glm()/gam().
.fit_glm_or_gam <- function(args) {
  if (.uses_smooths(args$formula)) {
    .require_mgcv()
    args$formula <- .gam_formula(args$formula)
    args$na.action <- NULL
    do.call(mgcv::gam, args)
  } else {
    do.call(stats::glm, args)
  }
}
