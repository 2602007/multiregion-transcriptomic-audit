options(digits=16,contrasts=c("contr.treatment","contr.poly"))
n13="../../../N13"
source(file.path(n13,"Fig3_SEAAD_01/nb2.R"))
eval(parse(text=readLines(file.path(n13,'Fig3_SEAAD_02/stable.R'))[-(1:3)]))
source(file.path(n13,'Fig3_SEAAD_03/package.R'))
d=read.delim(file("stdin"),check.names=FALSE,stringsAsFactors=FALSE)
draw=read.delim("results/benchmark_draw.tsv",stringsAsFactors=FALSE)
lo=as.integer(Sys.getenv("LO","1"));hi=as.integer(Sys.getenv("HI","100"))
draw=draw[draw$order>=lo & draw$order<=hi,]
axes=c('CPS_Global_ABeta','CPS_Global_pTau')
stopifnot(nrow(draw)==6*(hi-lo+1),hi<=100,lo>=1,all(draw$gene%in%names(d)),!anyNA(d))
design=function(cell,gene,nm){
 z=d[d$cell==cell,];z$y=z[[gene]]
 z$sex=factor(z$sex,levels=c('Female','Male'));z$region=factor(z$region,levels=c('AnG','DFC','HIP','LEC','MEC','MTG'))
 once=!duplicated(z$id)
 for(k in c("age","pmi"))z[[k]]=(z[[k]]-mean(z[[k]][once]))/sd(z[[k]][once])
 z$tech=z$multi-ave(z$multi,z$region)
 X=model.matrix(reformulate(c(nm,'age','sex','pmi','region','tech')),z)
 stopifnot(qr(X)$rank==ncol(X),all(X[,2]==z[[nm]]),all(z$lib>0),median(z$y)>=5)
 list(X=X,y=z$y,id=z$id,off=log(z$lib))
}
fast=function(a){
 X=a$X;D=precon(X,a$id);p=ncol(X)
 for(k in c(9,17)){
  f=engine(X,a$y,a$off,a$id,k)
  o=fit2(a,f,D,'nlminb',if(k==9)'A' else 'B',TRUE)
  z=f(o$th,TRUE)
  b=validate_fit(o$exit,max(abs(z$g)),exp(o$th[p+2]),exp(o$th[p+1]),z$H)
  se=spread(z$H)[2]
  if(!is.finite(se)||se<=0)b='invalid_SE'
  if(b=='OK'){
   v=engine(X,a$y,a$off,a$id,k+8)(o$th,TRUE)
   if(abs(v$f-z$f)>1e-5||max(abs(v$g-z$g))>1e-4||abs(spread(v$H)[2]-se)>1e-5)b='quadrature'
  }
  if(b=='OK')break
 }
 list(beta=o$th[2],SE=se,valid=b,k=k,grad=max(abs(z$g)),conv=o$exit==0)
}
timer=function()unname(proc.time()[3])
work=function(j){
 r=draw[(j+1)%/%2,];nm=axes[2-j%%2]
 a=design(r$cell,r$gene,nm);t=timer()
 fail=function(e)list(beta=NA_real_,SE=NA_real_,valid='error',k=NA,grad=NA,conv=FALSE,convergence=FALSE,max_abs_score=NA)
 f=tryCatch(fast(a),error=fail);t1=timer()
 g=tryCatch(ga(a,25,1),error=fail);t2=timer()
 ok=f$valid=='OK' && g$valid=='OK'
 data.frame(r,axis=nm,donors=length(unique(a$id)),rows=length(a$id),fast_sec=t1-t,GA_sec=t2-t1,k=f$k,
 fast_status=f$valid,GA_status=g$valid,fast_conv=f$conv,GA_conv=g$convergence,fast_grad=f$grad,GA_grad=g$max_abs_score,
 fast_beta=if(f$valid=='OK')f$beta else NA,GA_beta=if(g$valid=='OK')g$beta else NA,
 fast_SE=if(f$valid=='OK')f$SE else NA,GA_SE=if(g$valid=='OK')g$SE else NA,
 abs_db=if(ok)abs(f$beta-g$beta)else NA,rel_SE=if(ok)abs(f$SE/g$SE-1)else NA)
}
jobs=seq_len(nrow(draw)*2)
set.seed(20261225+lo);jobs=sample(jobs)
t0=timer()
ans=parallel::mclapply(jobs,work,mc.cores=4,mc.set.seed=FALSE)
elapsed=timer()-t0;stopifnot(all(sapply(ans,is.data.frame)))
tab=do.call(rbind,ans);tab$batch=lo;tab$wall_sec=elapsed
write.table(tab,sprintf("results/batch_%03d.tsv",lo),sep="\t",row.names=FALSE,quote=FALSE)
print(table(tab$fast_status,tab$GA_status));print(c(wall=elapsed,fast=mean(tab$fast_sec),GA=mean(tab$GA_sec)))
