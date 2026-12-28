source("code/design.R")
res=list()
for(cl in unique(spec$cell)){
 dat=getdata(cl)
 for(i in which(spec$cell==cl)){
  v=spec[i,];a=setup(dat,i)
  d=dat$d; good=Reduce(intersect,lapply(core,function(r)d$id[d$region==r]))
  if(v$model%in%c('M3','M4'))d=d[d$id%in%good,]
  if(v$model%in%c('M2','M3'))d=d[d$region%in%core,]
  stopifnot(identical(d$key,rownames(a$X)),all(d$lib==a$lib),all(d$nuc==a$nuc),all(d[[v$axis]]==a$meta$z))
  d$u=d[[v$axis]];d$v=d$multi-ave(d$multi,d$region)
  X=model.matrix(~u+age+sex+pmi+region+v,d)
  if(v$model=="B")X=model.matrix(~u+age+sex+pmi+region+v+u:region,d)
  m=qr.coef(qr(a$X),X)
  lev=rep(0,ncol(X));lev[2]=1
  if(v$model=='B')lev[grep("u:region",colnames(X))]=1/6
  err=c(span=max(abs(a$X%*%m-X)),contrast=max(abs(m["z",]-lev)))
  stopifnot(max(err)<1e-9)
  res[[i]]=data.frame(v,span_error=err[[1]],target_error=err[[2]])
 }
}
report=do.call(rbind,res)
export(report,'results/design_check.tsv')
cat("PASS | 50 matched matrices incl. M1-M4 and equal slope B | independent span and target checks | max span error",max(report$span_error),"max contrast error",max(report$target_error),"\n")
