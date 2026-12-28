# Run from audit_toolkit using Rscript --vanilla example.R
source('nb2.R');source('models.R');source('deep.R')
stopifnot(requireNamespace('statmod',quietly=TRUE))
set.seed(114)
N=84;id=seq_len(N)
v=data.frame(id,age=rnorm(N,83,6),sex=sample(c('Female','Male'),N,TRUE),pmi=runif(N,2,15),burden=rnorm(N),latent=rnorm(N,0,.16))
r=expand.grid(id=id,region=c('AnG','DFC','HIP','LEC','MEC','MTG'))
x=merge(r,v,by='id')
x=x[!(x$region=='DFC'&x$burden>1.1)&!(x$region%in%c('AnG','HIP','LEC')&x$id%%2==0),]
x$multi=runif(nrow(x));x$lib=round(runif(nrow(x),8e5,2e6))
x$y=rnbinom(nrow(x),size=25,mu=x$lib*1e-4*exp(x$latent+ifelse(x$region=='HIP',.19,.08)*x$burden))
m=audit_masks(x,draws=10)
print(audit_smd(v$burden,v$id%in%x$id[m$sets$M3]))
f=audit_four(x,'burden')
print(sapply(f,function(a)a$status))
stopifnot(all(sapply(f,function(a)a$status=='OK')))
a=audit_design(x,'burden')
lo=audit_delete(a,f$M1,m$ids)
print(audit_lodo(lo,f$M1,.05))
for(k in 1:2){
 ref=f[[k]];target=f[[5-k]]
 r=audit_random(audit_design(x[m$sets[[k]],],'burden'),ref,m$draws)
 print(audit_tail(r,ref,target))
}
# compare warm vs independent cold deletions
u=audit_delete(a,f$M1,m$ids,FALSE)
stopifnot(all(is.finite(lo[,1:3])),all(is.finite(u[,1:3])),max(abs(u[,1:2]-lo[,1:2]))<1e-4)
tab=as.data.frame(as.list(sapply(f,function(g)g$beta)))
write.table(tab,'example_slopes.tsv',sep='\t',quote=F,row.names=F)
audit_plot(tab,'example_diagnostic.pdf')
cat('PASS: synthetic data only\n')
