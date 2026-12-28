source('audit_toolkit/nb2.R');source('audit_toolkit/models.R')
options(digits=16)
d=read.delim(file("stdin"),check.names=FALSE)
axisNames=c('CPS_Global_ABeta','CPS_Global_pTau')
gs=names(d)[-(1:10)]
runs=list()
for(cl in unique(d$cell)){
 dc=d[d$cell==cl,];sets=regions_for_audit(dc)
 for(ax in axisNames)for(m in names(sets)){
  x=dc[sets[[m]],];des=audit_design(x,ax)
  runs[[length(runs)+1]]=list(cell=cl,ax=ax,m=m,des=des,y=x[,gs,drop=F])
 }
}
work=function(i){
 v=runs[[i]]
 do.call(rbind,lapply(gs,function(g){
  a=v$des;a$y=v$y[[g]]
  if(median(d[[g]][d$cell==v$cell])<5||sum(rowsum(d[[g]][d$cell==v$cell],d$id[d$cell==v$cell])>0)<.2*length(unique(d$id[d$cell==v$cell])))return(NULL)
  f=audit_fast(a)
  data.frame(gene=g,cell=v$cell,axis=v$ax,model=v$m,n=length(unique(a$id)),rows=length(a$id),as.data.frame(f[1:9]))
 }))
}
a=parallel::mclapply(seq_along(runs),work,mc.cores=4,mc.set.seed=FALSE)
stopifnot(!any(sapply(a,inherits,'try-error')))
write.table(do.call(rbind,a),commandArgs(TRUE)[1],sep='\t',row.names=F,quote=F)
