library(fmrigds)
set.seed(3421)
test <- function(i){
  n <- sample(2:25,1)
  v <- 10^runif(n,-8,8)
  y <- rnorm(n)*sqrt(v)*10^runif(n,-2,2)
  tau <- fmrigds:::.meta_re_tau2_reml(y,v)
  ll <- function(a) fmrigds:::.meta_re_reml_objective(a,y,v)
  grid <- c(0,10^seq(-14,14,by=.1))
  max(vapply(grid,ll,numeric(1)))-ll(tau)
}
print(system.time(z <- vapply(1:1000,test,numeric(1))))
print(summary(z))
stopifnot(all(z<1e-6))
