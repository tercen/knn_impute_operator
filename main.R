# knn_impute_operator
# Impute missing values using k-nearest neighbors algorithm
#
# Uses Bioconductor's impute::impute.knn() function which finds k nearest
# neighbors using Euclidean distance on available values, then imputes
# missing values as weighted average of neighbors.
#
# Inputs:
#   - y-axis: Numeric measurement values (with NA for missing)
#   - row: Feature/variable identifier (required)
#   - column: Observation/sample identifier (required)
#
# Outputs:
#   - .imputed: Imputed value (original if not missing)
#   - .was_imputed: "yes" if imputed, "no" if original
#
# Parameters:
#   - k: Number of nearest neighbors (default: 10)
#   - rowmax: Max missing fraction per row (default: 0.5)
#   - colmax: Max missing fraction per column (default: 0.8)

library(tercen)
library(dplyr)
library(tidyr)

# Check for Bioconductor impute package
if (!requireNamespace("impute", quietly = TRUE)) {
  stop("Package 'impute' is required. Install from Bioconductor with:\n",
       "BiocManager::install('impute')")
}
library(impute)

# Initialize Tercen context
ctx <- tercenCtx()

# Get operator parameters
k <- as.integer(ctx$op.value("k", type = as.double, default = 10))
rowmax <- ctx$op.value("rowmax", type = as.double, default = 0.5)
colmax <- ctx$op.value("colmax", type = as.double, default = 0.8)

# Validate parameters
if (k < 1 || k > 50) {
  stop("Parameter 'k' must be between 1 and 50")
}
if (rowmax < 0 || rowmax > 1) {
  stop("Parameter 'rowmax' must be between 0 and 1")
}
if (colmax < 0 || colmax > 1) {
  stop("Parameter 'colmax' must be between 0 and 1")
}

# Get input data
# Using as.matrix() for matrix-based operations
# The matrix has features as rows and samples as columns
mat <- ctx$as.matrix(fill = NaN)

# Store original dimensions and indices
n_rows <- nrow(mat)
n_cols <- ncol(mat)

# Track which values were originally missing
was_na_mat <- is.na(mat)

# Check if there's anything to impute
n_missing <- sum(was_na_mat)

# Build .ri/.ci grid matching matrix layout
# as.vector() on a matrix goes column-by-column: all rows of col 1, then all rows of col 2, etc.
# This matches .ri varying fastest within each .ci
ri_vec <- rep(0:(n_rows - 1), times = n_cols)
ci_vec <- rep(0:(n_cols - 1), each = n_rows)

if (n_missing == 0) {
  # No missing values - return original data with flags
  result <- tibble(
    .ci = as.integer(ci_vec),
    .ri = as.integer(ri_vec),
    .imputed = as.vector(mat),
    .was_imputed = "no"
  )

} else if (all(was_na_mat)) {
  # All values missing - cannot impute
  stop("Cannot impute: all values are missing")

} else {
  # Perform kNN imputation
  # impute.knn expects genes/features as rows and samples as columns
  # Adjust k if it exceeds the number of available neighbors
  effective_k <- min(k, n_cols - 1)

  if (effective_k < 1) {
    stop("Not enough samples for kNN imputation (need at least 2 samples)")
  }

  if (effective_k != k) {
    warning(sprintf("Adjusted k from %d to %d (number of samples - 1)", k, effective_k))
  }

  # Run kNN imputation
  imputed_result <- tryCatch({
    impute.knn(
      mat,
      k = effective_k,
      rowmax = rowmax,
      colmax = colmax,
      maxp = nrow(mat),  # Consider all features for distance calculation
      rng.seed = 362436069  # For reproducibility
    )
  }, error = function(e) {
    stop(sprintf("kNN imputation failed: %s", e$message))
  })

  imputed_mat <- imputed_result$data

  # Build result from matrix indices directly (avoids ctx$select() duplicate column issues)
  result <- tibble(
    .ci = as.integer(ci_vec),
    .ri = as.integer(ri_vec),
    .imputed = as.vector(imputed_mat),
    .was_imputed = ifelse(as.vector(was_na_mat), "yes", "no")
  )
}

# Return result to Tercen
result %>%
  ctx$addNamespace() %>%
  ctx$save()
