# Internal utility functions for rdstagger
# Not exported

# Input validation
.check_data <- function(data, yname, xname, gname, tname) {
  if (!is.data.frame(data))
    stop("'data' must be a data.frame.")
  for (v in c(yname, xname, gname, tname)) {
    if (!v %in% names(data))
      stop(sprintf("Variable '%s' not found in 'data'.", v))
  }
  if (anyNA(data[[xname]]))
    warning("Running variable contains NAs; these rows will be excluded.")
  if (length(unique(data[[tname]])) < 2L)
    stop("'tname' must have at least 2 distinct time periods.")
}

# .data pronoun placeholder to avoid R CMD check NOTE
utils::globalVariables(".data")
