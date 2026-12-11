#' Generate all candidate pairs
#'
#' Generate pairs between two datasets (for bipartite record linkage) or unordered pairs within a single dataset
#' (for deduplication).
#'
#' @param n1 Number of rows in the first dataset.
#' @param n2 Number of rows in the second dataset. Ignored when \code{deduplication = TRUE}.
#' @param deduplication Logical. If \code{TRUE}, generate pairs within the first
#'   dataset.
#' @return A data frame with columns \code{i1} and \code{i2}, containing the row
#' indices of the observations in the dataset(s) forming the pairs.
#' For deduplication, only pairs with \code{i1 < i2} are returned.
#' @seealso \code{\link{pair_indices_blocked}}, \code{\link{pair_compare}}
#' @examples
#' pair_indices_all(3, 2)
#' pair_indices_all(3, deduplication = TRUE)
#' @export
pair_indices_all <- function(n1, n2 = NULL, deduplication = FALSE) {
  if (isFALSE(deduplication) && is.null(n2)){
    stop("Size of second dataset (n2) must be provided when deduplication = FALSE.")
  }
  
  stopifnot(length(n1) == 1L, n1 >= 2, n1 == floor(n1))
  
  if (isTRUE(deduplication)) {
    i <- seq_len(n1 - 1L)
    pairs <- data.frame(i1 = rep.int(x = i, times = n1 - i),
                        i2 = sequence(nvec = n1 - i, from = i + 1L))
  } else {
    stopifnot(length(n2) == 1L, n2 >= 2, n2 == floor(n2))
    pairs <- data.frame(i1 = rep.int(seq_len(n1), n2),
                        i2 = rep(seq_len(n2), each = n1))
  }
  return(pairs)
}

#' Generate candidate pairs using blocking
#'
#' Generate pairs that agree on all selected blocking variables.
#'
#' @param X1 Data frame or matrix containing the first dataset.
#' @param X2 Data frame or matrix containing the second dataset. Ignored when \code{deduplication = TRUE}.
#' @inheritParams pair_indices_all
#' @param blocking_vars Column names of the blocking variables.
#' @return A data frame with columns \code{i1} and \code{i2}, containing the row
#' indices of the observations in the dataset(s) forming the pairs.
#' For deduplication, only pairs with \code{i1 < i2} are returned.
#' @seealso \code{\link{pair_indices_all}}, \code{\link{pair_compare}}
#' @export
pair_indices_blocked <- function(X1,
                                  X2 = NULL,
                                  deduplication = FALSE,
                                  blocking_vars) {
  if (isFALSE(deduplication) && is.null(X2)){
    stop("Second dataset (X2) must be provided when deduplication = FALSE.")
  }
  
  X1 <- as.data.frame(X1)
  
  if(isTRUE(deduplication)){
    X2 <- X1
  }else{
    X2 <- as.data.frame(X2)
  }
  
  stopifnot(length(blocking_vars) >= 1)

  X1 <- X1[, blocking_vars, drop = FALSE]
  X2 <- X2[, blocking_vars, drop = FALSE]
  vars <- paste0("b", seq_len(ncol(X1)))
  names(X1) <- names(X2) <- vars
  X1$i1 <- seq_len(nrow(X1))
  X2$i2 <- seq_len(nrow(X2))
  
  by <- if (deduplication) dplyr::join_by(!!!vars, "i1" < "i2") else vars
  pairs <- dplyr::inner_join(X1,
                             X2,
                             by = by,
                             na_matches = "never",
                             relationship = "many-to-many")
  
  return(pairs[, c("i1", "i2")])
}


#' Compare candidate record pairs
#'
#' Compare candidate pairs across selected variables. By default, exact
#' similarity is used giving \code{1} for identical values and \code{0} otherwise.
#'
#' @param pair_indices Data frame or matrix with row-index columns \code{i1}
#'   and \code{i2}, referring to \code{X1} and \code{X2}, respectively.
#' @inheritParams pair_indices_blocked
#' @param deduplication Logical. If \code{TRUE}, both indices refer to \code{X1}.
#' @param linking_vars Names of the variables to compare.
#' @param similarity_funs Optional list specifying custom similarity functions for
#'   a subset of the linking variables. Each entry must be named after a linking
#'   variable and contain a function that takes two vectors as input and returns
#'   one comparison value per pair.
#' @param default_similarity_fun Similarity function used for all linking
#'   variables without a corresponding function in \code{similarity_funs}.
#'   It must take two vectors as input and return one comparison value
#'   per pair. Defaults to exact similarity.
#' @return A matrix with one row per supplied pair and columns named by
#'   \code{linking_vars}.
#' @seealso \code{\link{pair_indices_all}}, \code{\link{pair_indices_blocked}}
#' @examples
#' X1 <- data.frame(name = c("Ada", "Ben", "Carla"), area = c("A", "B", "A"))
#' X2 <- data.frame(name = c("Ada", "Cara"), area = c("A", "A"))
#' pairs <- pair_indices_all(nrow(X1), nrow(X2))
#' pair_compare(pairs, X1, X2, linking_vars = "name")
#' pairs <- pair_indices_blocked(X1, X2, blocking_vars = "area")
#' pair_compare(pairs, X1, X2, linking_vars = "name")
#' @export
pair_compare <- function(pair_indices,
                         X1,
                         X2 = NULL,
                         deduplication = FALSE,
                         linking_vars,
                         similarity_funs = NULL,
                         default_similarity_fun = sim_exact){
  
  if(isFALSE(deduplication) && is.null(X2)){
    stop("Second dataset (X2) must be provided when deduplication = FALSE.")
  }
  if (!is.function(default_similarity_fun)) {
    stop("default_similarity_fun must be a function.")
  }

  X1 <- as.data.frame(X1)
  if(isTRUE(deduplication)){
    X2 <- X1
  }else{
    X2 <- as.data.frame(X2)
  }
  pair_indices <- as.data.frame(pair_indices)
  i1 <- pair_indices[["i1"]]
  i2 <- pair_indices[["i2"]]
  
  n <- nrow(pair_indices)
  p <- length(linking_vars)
  comparison_data <- matrix(data = NA_integer_,
                            nrow = n,
                            ncol = p,
                            dimnames = list(NULL, linking_vars))
  
  for (j in seq_along(linking_vars)) {
    a <- X1[[linking_vars[j]]]
    b <- X2[[linking_vars[j]]]
    if (is.null(similarity_funs[[linking_vars[j]]])) {
      value <- default_similarity_fun(a[i1], b[i2])
    } else {
      value <- similarity_funs[[linking_vars[j]]](a[i1], b[i2])
    }
    if (length(value) != n){
      stop("Similarity functions must return one value per candidate pair.")
    }
    comparison_data[, j] <- value
  }
  return(comparison_data)
}


sim_exact <- function(x, y){
  if (is.factor(x)) {
    x <- as.character(x)
  }
  if (is.factor(y)) {
    y <- as.character(y)
  }
  return(as.integer(x == y))
}

