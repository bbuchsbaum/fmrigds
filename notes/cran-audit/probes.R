library(fmrigds)
cat("Package",find.package("fmrigds"),"\n")
probe <- function(id, expr) {
  cat("\n",id,"\n")
  tryCatch(print(force(expr)),error=function(e) cat("ERROR:",conditionMessage(e),"\n"))
}
make <- function(y) new_gds(list(beta=array(y,c(1,length(y),1)),var=array(1,c(1,length(y),1))),
                            space_sample_labels("v"),paste0("s",seq_along(y)),"c")
fit <- function(g,m,...) compute(reduce(g,method=m,options=list(...)))
g <- make(1:6)
probe("A subject reversal", {
  x <- compute(g,block=list(subject=6:1))
  data.frame(id=x$subjects,value=c(x$assays$beta))
})
probe("A short block",compute(g,block=list(subject=2:4))$subjects)
probe("A contrast reversal",{
  x <- new_gds(list(z=array(1:2,c(1,1,2))),space_sample_labels("v"),"s",c("first","last"))
  y <- compute(x,block=list(contrast=2:1))
  setNames(c(y$assays$z),y$contrasts)
})
probe("B synthetic variance",{
  f <- file.path(tempdir(),paste0("sub-0",1:2,"_beta.nii"))
  for(i in 1:2) RNifti::writeNifti(array(i,c(2,2,2)),f[i])
  x <- gds_from_nifti_maps(data.frame(file=f,subject=c("a","b"),contrast="task"),mask=NULL)
  print(tryCatch(fit(x,"fixed")$assays$se_g,error=conditionMessage))
  h <- tempfile(fileext=".h5")
  invisible(compute(x,sink="h5",path=h))
  y <- compute(gds(h,format="h5"))
  list(before=x$metadata$synthetic_var,after=y$metadata$synthetic_var,se=fit(y,"fixed")$assays$se_g[1])
})
probe("C H5 row data",{
  x <- new_gds(list(z=array(1:2,c(2,1,1))),space_sample_labels(c("left","right")),"s","c",row_data=data.frame(score=c(42,75)))
  h <- tempfile(fileext=".h5")
  invisible(compute(x,sink="h5",path=h))
  compute(gds(h,format="h5"))$row_data
})
probe("D two-sample exact null",{
  group <- rep(0:1,each=3)
  mat <- t(combn(6,3,function(i) as.integer(1:6 %in% i)))
  mat <- mat[nrow(mat):1,]
  y <- c(1,2,NA,4,5,NA)
  tt <- apply(mat,1,function(a) {
    z <- split(y,a)
    if(all(sapply(z,function(x) sum(is.finite(x)))>=2)) unname(t.test(z[[2]],z[[1]])$statistic) else NA_real_
  })
  print(c(valid=sum(is.finite(tt)),total=length(tt),conditional=mean(abs(tt)>=abs(tt[1]),na.rm=TRUE)))
  unlist(fit(make(y),"perm:twosample",group=group,group_mat=mat)$assays[c("t_g","p_perm","p_fwer")])
})
probe("E invalid flips",fit(g,"perm:onesample",signs=matrix(0,99,6))$assays$p_perm)
probe("F missing group",fit(g,"perm:twosample",group=c(0,0,NA,1,1,1),seed=4,n_perm=30)$assays$beta_g)
probe("G invalid p",fit(new_gds(list(p=array(c(-1,.5),c(1,2,1))),space_sample_labels("v"),c("s","t"),"c"),"fisher")$assays$p_g)
probe("H factor effect",compute(gds(data.frame(sample="x",subject=c("a","b"),contrast="c",beta=factor(c("10","20")),var=1),format="tabular"))$assays$beta)
probe("I se map",compute(map_to(new_gds(list(beta=array(2,c(1,1,1)),se=array(1,c(1,1,1))),space_sample_labels("v"),"s","c"),space_sample_labels("v"),diag(1)))$assays)
probe("J FDR Fisher",compute(posthoc(reduce(new_gds(list(p=array(c(.1,.2),c(1,2,1))),space_sample_labels("v"),c("s","t"),"c"),method="fisher"),"fdr:bh"))$assays)
probe("K subset covariance",{
  y <- new_gds(list(beta=array(1:12,c(2,6,1)),var=array(1,c(2,6,1))),space_sample_labels(c("a","b")),g$subjects,"c")
  z <- compute(subset(reduce(y,method="ols:voxelwise",formula=~1,options=list(return_cov="tri")),sample=2))
  c(samples=dim(z$assays[[1]])[1],packed=ncol(z$metadata$attachments[[1]]$cov_tri))
})
probe("L permutation shift",{
  v <- c(1,2,3,4,6,8)
  test <- function(v) fit(make(v),"perm:twosample",group=rep(0:1,each=3),n_perm=100,seed=4)$assays$t_g[1]
  c(original=test(v),shifted=test(v+1e9),reference=t.test(v[4:6],v[1:3])$statistic)
})
print(sessionInfo())
vox <- function(idx,offset=0) {
  a <- diag(4); a[1,4] <- offset
  new_gds(list(z=array(idx,c(length(idx),1,1))),
    space_voxel(c(3,2,2),a,mask_idx=idx,storage="packed"),"s","c",row_data=data.frame(id=idx))
}
probe("M common masks",{
  x <- vox(1:2); y <- vox(2:3)
  z <- apply_common_mask(x,y)
  u <- apply_common_mask(x,y,"union")
  list(intersection_z=c(z$g1$assays$z),row_id=z$g1$row_data$id,
       union1=u$g1$space$mask_idx,union2=u$g2$space$mask_idx,
       shifted=common_mask(x,vox(1:2,100)))
})
probe("N shifted NIfTI mask",{
  ff <- file.path(tempdir(),"s01_beta.nii")
  mm <- file.path(tempdir(),"m.nii")
  for (i in 1:2) {
    a <- diag(4); a[1,4] <- 100*(i-1)
    neuroim2::write_vol(neuroim2::NeuroVol(array(1:8,c(2,2,2)),neuroim2::NeuroSpace(dim=c(2L,2L,2L),trans=a)),c(ff,mm)[i])
  }
  print(sapply(c(ff,mm),function(f) neuroim2::trans(neuroim2::read_header(f))[1,4]))
  dim(compute(gds(list(beta=ff),format="nifti",mask=mm))$assays$beta)
})
probe("O memory plan",{
  path <- tempfile(); save_plan(reduce(g,method="fixed"),path)
  compute(load_plan(path))$assays$beta_g
})
tab <- data.frame(sample="A",subject=g$subjects,contrast="c",beta=1:6,var=1)
csv <- tempfile(fileext=".csv")
write.csv(tab,csv,row.names=FALSE)
probe("P identical digest",{
  f <- function(age) {
    z <- compute(reduce(gds(csv,col_data=data.frame(age=age,row.names=g$subjects)),method="ols:voxelwise",formula=~age))
    list(digest=z$metadata$provenance$digest,slope=z$assays[["coef:age"]][1])
  }
  list(f(1:6),f(6:1))
})
probe("Q saved signs",{
  signs <- matrix(c(1,-1,-1,1,1,-1),3,6)
  p <- reduce(gds(csv),method="perm:onesample",options=list(signs=signs))
  print(compute(p)$assays$p_perm)
  file <- tempfile()
  save_plan(p,file)
  compute(load_plan(file))$assays$p_perm
})
probe("R changed file order",{
  plan <- gds(csv)
  write.csv(tab[6:1,],csv,row.names=FALSE)
  z <- compute(plan)
  setNames(c(z$assays$beta),z$subjects)
})
probe("S zero weight",{
  z <- new_gds(list(z=array(c(2,5),c(1,2,1))),space_sample_labels("s"),c("a","b"),"c")
  fit(z,"stouffer",weights=c(1,0),min_subjects=2)$assays$z_g
})
probe("T zero variance null",{
  signs <- as.matrix(expand.grid(rep(list(c(1,-1)),4)))
  fit(make(c(1,1,1,-1)),"perm:onesample",signs=signs)$assays$p_perm
})
probe("U preview write",{
  f <- tempfile(fileext=".csv")
  p <- write_out(vox(1:6),f,"csv")
  invisible(compute(p)); before <- nrow(read.csv(f))
  invisible(preview(p,n=1))
  c(before=before,after=nrow(read.csv(f)))
})
probe("V unused group levels",{
  x <- new_gds(list(p=array(c(.01,.4),c(2,1,1))),space_sample_labels(c("a","b")),"s","c")
  adj <- function(gr) c(compute(posthoc(x,"fdr:spatial",options=list(group=gr)))$assays$q)
  rbind(character=adj(c("a","b")),factor=adj(factor(c("a","b"),levels=letters[1:4])))
})
probe("W OLS deletion",{
  set.seed(42)
  b <- array(rnorm(120,.7),c(20,6,1)); b[1:10,1,1] <- NA
  x <- new_gds(list(beta=b,var=array(1,dim(b))),space_sample_labels(letters[1:20]),g$subjects,"c")
  model <- function(x) posthoc(reduce(x,method="ols:voxelwise",formula=~1),"fdr:bh")
  e <- examine_group(model(x),retain="s1")
  print(names(e$conclusion$deleted_maps$assays))
  brute <- compute(model(subset(x,subject=2:6)))
  z <- e$conclusion$deleted_maps$assays
  print(head(cbind(exam=c(z[[grep("adjusted_p",names(z))[1]]]),refit=c(brute$assays[["q_coef:(Intercept)"]]))))
  names(e$group_maps$assays)
})
probe("X design stability",{
  v <- c(1,2,3,4,6,8)
  X <- cbind(int=1,age=1:6+1e5)
  c(fit=fit(make(v),"ols:voxelwise",X=X)$assays[["coef:age"]][1],qr=lm.fit(X,v)$coefficients[2])
})
probe("Y size of read",{
  a <- get_adapter("memory")
  reads <- numeric()
  register_adapter("audit",function(...) FALSE,a$open,a$probe,function(...) {
    z <- a$read(...); reads <<- c(reads,dim(z[[1]])[1]); z
  },a$close,capabilities=a$capabilities)
  b <- array(1,c(50000,10,1))
  x <- new_gds(list(beta=b,var=b),space_sample_labels(as.character(seq_len(nrow(b)))),letters[1:10],"c")
  p <- gds(x,format="audit")
  invisible(compute(reduce(subset(p,sample=1:2),method="fixed")))
  reads
})
probe("Z missing beta and var",{
  z <- new_gds(list(z=array(1:4,c(1,4,1))),space_sample_labels("x"),letters[1:4],"c")
  fit(z,"fixed")$assays$beta_g
})
probe("AA numeric voxel CSV",{
  x <- vox(1:4); x$assays <- list(beta=x$assays$z,var=array(1,c(4,1,1)))
  f <- tempfile(fileext=".csv")
  invisible(compute(write_out(x,f,"csv")))
  print(head(read.csv(f)))
  compute(gds(f))$assays$beta
})
probe("AB stale mapping",{
  x <- new_gds(list(beta=array(c(10,20),c(2,1,1)),var=array(1,c(2,1,1))),
               space_sample_labels(c("A","B")),"s","c")
  m <- map_linear(x$space,space_sample_labels("A"),matrix(c(1,0),1))
  compute(map_to(subset(x,sample=2:1),m$to,m))$assays$beta
})
probe("AC duplicate voxel positions",{
  x <- vox(c(1,1)); x$assays$z[] <- c(10,20)
  f <- tempfile(fileext=".nii")
  invisible(compute(write_out(x,f,"nifti")))
  c(RNifti::readNifti(f))[1:3]
})
probe("AD export collision",{
  x <- with_col_data(g,data.frame(beta=101:106,row.names=g$subjects))
  f <- tempfile(fileext=".csv")
  invisible(compute(write_out(x,f,"csv",options=list(include_col_data=TRUE))))
  read.csv(f)$beta
})
probe("AE single subject Fisher",{
  x <- new_gds(list(p=array(.01,c(1,1,1))),space_sample_labels("v"),"s","c")
  fit(x,"fisher",min_subjects=2)$assays
})
probe("AF perm default FDR",{
  p <- reduce(g,method="perm:onesample",options=list(n_perm=99,seed=1))
  compute(posthoc(p,"fdr:bh"))$assays
})
probe("AG reference checks",{
  set.seed(53)
  n <- 12; m <- 40
  b <- array(rnorm(n*m),c(m,n,1)); v <- array(runif(n*m,.3,2),dim(b))
  b[cbind(1:15,1:15%%n+1,1)] <- NA_real_
  x <- new_gds(list(beta=b,var=v),space_sample_labels(as.character(1:m)),paste0("s",1:n),"c")
  d <- rep(0:1,each=n/2)
  fe <- fit(x,"fixed")$assays
  re <- fit(x,"random")$assays
  ols <- fit(x,"ols:voxelwise",X=cbind(int=1,d=d))$assays
  wel <- fit(x,"ttest:welch",group=d)$assays
  r <- t(sapply(1:m,function(i){
    y <- b[i,,1]; w <- 1/v[i,,1]; sel <- is.finite(y)
    mu <- weighted.mean(y,w,na.rm=TRUE)
    tau <- max(0,(sum(w*(y-mu)^2,na.rm=TRUE)-sum(sel)+1)/(sum(w[sel])-sum(w[sel]^2)/sum(w[sel])))
    c(mu,weighted.mean(y,1/(v[i,,1]+tau),na.rm=TRUE),tau,summary(lm(y~d))$coefficients[2,4],t.test(y[d==1],y[d==0])$p.value)
  }))
  err <- abs(r-cbind(FE=c(fe$beta_g),DL=c(re$beta_g),tau=c(re$tau2),OLS=c(ols[["p_coef:d"]]),Welch=c(wel$p_g)))
  print(apply(err,2,max))
  stopifnot(all(err<1e-10))
  "passed"
})
probe("AH factor reference level",{
  grp <- factor(rep(c("treatment","control"),each=3),levels=c("treatment","control"))
  x <- with_col_data(g,data.frame(grp=grp,row.names=g$subjects))
  h <- tempfile(fileext=".h5")
  invisible(compute(x,sink="h5",path=h))
  z <- compute(gds(h))
  get_est <- function(x) compute(reduce(x,method="ttest:welch",formula=~grp))$assays$beta_g[1]
  c(before=get_est(x),after=get_est(z))
})
probe("AI saved NIfTI",{
  p <- gds(list(beta=file.path(tempdir(),paste0("sub-0",1:2,"_beta.nii"))),format="nifti")
  print(dim(compute(p)$assays$beta))
  j <- tempfile()
  save_plan(p,j)
  dim(compute(load_plan(j))$assays$beta)
})
probe("AJ explicit permutation FDR",{
  p <- reduce(g,method="perm:onesample",options=list(n_perm=99,seed=1))
  print(compute(p)$assays$p_perm)
  compute(posthoc(p,"fdr:bh",options=list(source="p_perm")))$assays$q
})
probe("AK competing REML modes",{
  y <- c(-.65214,-27.138,-117.874,1.99688,.04199,.99673)
  v <- c(.16899,232.0824,386.3691,5.05162,.006729,.033485)
  x <- make(y); x$assays$var[] <- v
  a <- fit(x,"random",tau2="REML")$assays
  # Independent restricted likelihood on five linearly independent differences.
  D <- diff(diag(length(y)))
  u <- D %*% y
  ll <- function(t) {
    V <- D %*% diag(v+t) %*% t(D)
    -.5 * (as.numeric(determinant(V,logarithm=TRUE)$modulus)+drop(crossprod(u,solve(V,u))))
  }
  opt <- optimize(ll,c(100,10000),maximum=TRUE)$maximum
  rbind(package=c(tau2=a$tau2[1],effect=a$beta_g[1],se=a$se_g[1],logLik=ll(a$tau2[1])),
        alternative=c(opt,weighted.mean(y,1/(v+opt)),sqrt(1/sum(1/(v+opt))),ll(opt)))
})
