# Exact randomization check. Every balanced assignment is equally likely
# under the sharp null. Missingness stays fixed by subject and feature.
library(fmrigds)
set.seed(42)
G <- t(combn(8, 4, function(i) as.integer(1:8 %in% i)))
alphas <- c(.05, .10, .20)
check_fixture <- function(iteration) {
  y <- matrix(rnorm(8 * 10), 8)
  for (j in 1:8) y[sample(8, 1 + j %% 4), j] <- NA_real_
  y[, 9] <- 0
  minimum <- 2L + iteration %% 2L
  stat <- apply(G, 1L, function(g) apply(y, 2L, function(x) {
    a <- x[g == 1L & is.finite(x)]
    b <- x[g == 0L & is.finite(x)]
    if (min(length(a), length(b)) < minimum) return(NA_real_)
    se <- sqrt(var(a) / length(a) + var(b) / length(b))
    if (se == 0) return(NA_real_)
    abs(mean(a) - mean(b)) / se
  }))
  maxima <- apply(stat, 2, max, na.rm = TRUE)
  results <- vapply(seq_len(nrow(G)), function(i) {
    order <- c(i, setdiff(seq_len(nrow(G)), i))
    out <- fmrigds:::core_perm_twosample_kernel(y, opts = list(
      group = G[i, ], group_mat = G[order, ], min_group = minimum
    ))
    marginal <- rowMeans(stat >= stat[, i] - 1e-10, na.rm = TRUE)
    marginal[is.nan(marginal)] <- NA_real_
    joint <- vapply(stat[, i], function(obs) mean(maxima >= obs - 1e-10), numeric(1))
    stopifnot(isTRUE(all.equal(out$p_perm, marginal)),
              isTRUE(all.equal(out$p_fwer, pmax(marginal, joint))))
    min(out$p_fwer, na.rm = TRUE)
  }, numeric(1))
  rates <- vapply(alphas, function(alpha) mean(results <= alpha), numeric(1))
  stopifnot(all(rates <= alphas + 1e-12))
  rates
}
rates <- vapply(1:40, check_fixture, numeric(length(alphas)))
print(data.frame(alpha = alphas, worst_family_rejection_rate = apply(rates, 1, max)))
cat("All", ncol(rates) * nrow(G), "observed assignments matched the R reference.\n")
