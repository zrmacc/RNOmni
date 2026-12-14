# Purpose: Cauchy combination.
# Updated: 2022-08-15


#' Convert P-value to Cauchy Random
#' 
#' @param p Numeric p-value.
#' @return Numeric Cauchy random variable. 
PtoCauchy <- function(p) {
  if (p < 1e-10) {
    out <- 1 / (p * pi)
  } else {
    out <- tanpi(0.5 - p)
  }
  return(out)
}


#' Convert Cauchy Random Variable to P
#' 
#' @param z Numeric Cauchy random variable. 
#' @return Numeric p-value.

CauchyToP <- function(z) {
  if (z > 1e10) {
    out <- (1 / z) / pi
  } else {
    out <- stats::pcauchy(q = z, lower.tail = FALSE)
  }
  return(out)
}


# -----------------------------------------------------------------------------

#' Omnibus P-value (Cauchy combination)
#'
#' Combines a vector of potentially dependent p-values into a single p-value
#' using the Cauchy combination method: p-values are converted to Cauchy
#' random deviates, then weighted and summed; the sum is again Cauchy, and is
#' converted back to a p-value.
#'
#' @param p Numeric vector of p-values (each in [0, 1]; cannot mix 0 and 1).
#' @param w Optional numeric weight vector of the same length as \code{p}. If
#'   \code{NULL}, equal weights are used.
#' @return A single numeric p-value.
#' @references
#' Liu Y, Xie J (2020). Cauchy combination test: a powerful test with
#' bimodal distributions. \emph{J Am Stat Assoc},
#' \doi{10.1080/01621459.2018.1554485}.
#' @seealso \code{\link{OINT}}, which uses \code{OmniP} to combine D-INT and
#'   I-INT p-values.
#' @export

OmniP <- function(p, w = NULL) {
  if (!length(p) || any(!is.finite(p))) stop("Supply finite p-values.")
  if (is.null(w)) w <- rep(1, length(p))
  if (length(p) != length(w)) stop("w and p must have the same length.")
  if (any(!is.finite(w) | w < 0) || max(w) <= 0)
    stop("Supply finite nonnegative weights with a positive total.")
  if (any(p < 0 | p > 1)) stop("Cannot have p-values < 0 or > 1.")
  keep <- w > 0
  p <- p[keep]
  w <- w[keep] / max(w)
  m <- min(p)
  M <- max(p)

  # Cases
  if ((m == 0) & (M == 1)) {
    stop("Cannot have p-values of 0 and 1 simultaneously.")
  }
  if ((m == 0) & (M < 1)) {
    return(0)
  }
  if ((m > 0) & (M == 1)) {
    return(1)
  }
  
  # Convert to Cauchy.
  small <- p < 1e-10
  q <- numeric(length(p))
  q[small] <- 1 / (p[small] * pi)
  q[!small] <- tanpi(0.5 - p[!small])
  
  # Mean of Cauchy random variables, which is again Cauchy.
  z <- sum(w * q)
  
  # Invert to obtain p-value.
  p <- CauchyToP(z / sum(w))
  return(p)
}
