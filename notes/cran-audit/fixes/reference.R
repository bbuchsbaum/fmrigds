library(fmrigds)
set.seed(16)
z <- matrix(rnorm(8*13), 8)
groups <- t(combn(8,4,function(i) as.integer(1:8 %in% i)))[70:1,]
signs <- as.matrix(expand.grid(rep(list(c(1,-1)),8)))
for (mode in c("one", "two")) {
  if(mode=="one"){
    calc <- function(row) apply(z*row,2,function(y) unname(t.test(y)$statistic))
    fit <- fmrigds:::core_perm_onesample_kernel(z,opts=list(signs=signs))
    null <- apply(signs,1,calc)
  } else {
    calc <- function(row) apply(z,2,function(y) unname(t.test(y[row==1],y[row==0])$statistic))
    fit <- fmrigds:::core_perm_twosample_kernel(z,opts=list(group=groups[1,],group_mat=groups))
    null <- apply(groups,1,calc)
  }
  delta <- abs(null)-abs(null[,1])
  p <- rowMeans(delta >= -1e-12)
  q <- rowMeans(outer(abs(null[,1]),apply(abs(null),2,max),"-") <= 1e-12)
  print(c(mode, max(abs(fit$t_g-null[,1])), max(abs(fit$p_perm-p)), max(abs(fit$p_fwer-q))))
  stopifnot(max(abs(fit$t_g-null[,1]))<1e-10, max(abs(fit$p_perm-p))<1e-10, max(abs(fit$p_fwer-q))<1e-10)
}
