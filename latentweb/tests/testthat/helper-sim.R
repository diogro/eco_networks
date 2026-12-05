# a small simulated study: 6 networks on 2 sites, 5 dates each
sim <- function(seed = 1) {
  set.seed(seed)
  P <- 6; B <- 7
  M <- matrix(runif(P * B) < 0.4, P, B)
  rows <- list()
  for (k in 1:6) for (t in 1:5) for (i in 1:P) for (j in 1:B) {
    n <- if (M[i, j]) rnbinom(1, size = 0.6, mu = 0.6) else 0L
    if (n > 0) rows[[length(rows) + 1L]] <- data.frame(
      net = paste0("s", (k - 1) %% 2 + 1, ".", 2000 + (k + 1) %/% 2), site = paste0("s", (k - 1) %% 2 + 1),
      date = sprintf("%d-06-%02d", 2000 + (k + 1) %/% 2, 5 * t), plant = paste0("P", i), bee = paste0("B", j), n = n)
  }
  do.call(rbind, rows)
}
