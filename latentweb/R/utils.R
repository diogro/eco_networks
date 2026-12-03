logaddexp <- function(a, b) pmax(a, b) + log1p(exp(-abs(a - b)))

row_lse <- function(m) {
  mx <- apply(m, 1L, max)
  mx + log(rowSums(exp(m - mx)))
}

# Gauss-Hermite nodes and weights for a standard normal (Golub-Welsch)
gh_normal <- function(n) {
  if (n == 1L) return(list(x = 0, w = 1))
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = e$vectors[1L, o]^2)
}

key <- function(...) paste(..., sep = "\r")

chain_range <- function(m) apply(m, 1L, function(x) diff(range(x)))
