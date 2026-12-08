# Input checks shared by the exported functions.

# Only least-squares linear regression is implemented. The `family` argument is
# kept so that GLM families can be added later without an interface change.
.check_family <- function(family) {
  if (!identical(family, "gaussian")) {
    stop("family = \"", paste(family, collapse = ""), "\" is not supported yet. ",
         "Only \"gaussian\" (least-squares linear regression, the setting of ",
         "Minnier, Tian and Cai 2011) is implemented.", call. = FALSE)
  }
  invisible(TRUE)
}

# Coerce x to a numeric matrix with column names and check y.
.check_xy <- function(x, y) {
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, logical(1)))) {
      stop("All columns of `x` must be numeric. Use model.matrix() to code ",
           "factors.", call. = FALSE)
    }
    x <- as.matrix(x)
  }
  if (is.vector(x) && is.numeric(x)) x <- matrix(x, ncol = 1)
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("`x` must be a numeric matrix or data frame.", call. = FALSE)
  }
  if (!is.numeric(y) || !is.null(dim(y)) && ncol(as.matrix(y)) != 1) {
    stop("`y` must be a numeric vector.", call. = FALSE)
  }
  y <- as.numeric(y)
  if (length(y) != nrow(x)) {
    stop("`y` has length ", length(y), " but `x` has ", nrow(x), " rows.",
         call. = FALSE)
  }
  if (anyNA(x) || anyNA(y)) {
    stop("`x` and `y` must not contain missing values.", call. = FALSE)
  }
  if (!all(is.finite(x)) || !all(is.finite(y))) {
    stop("`x` and `y` must be finite.", call. = FALSE)
  }
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))
  list(x = x, y = y)
}

.check_weights <- function(weights, n) {
  if (is.null(weights)) return(rep(1, n))
  if (!is.numeric(weights) || length(weights) != n || anyNA(weights) ||
      any(weights < 0) || sum(weights) <= 0) {
    stop("`weights` must be ", n, " nonnegative numbers with a positive sum.",
         call. = FALSE)
  }
  as.numeric(weights)
}

.check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }
  invisible(TRUE)
}
