for(u in c('nb2','models'))source(paste0('../v0.5_methods_audit/audit_toolkit/',u,'.R'))
a=read.delim('results/locked.tsv');a$idx=0:(nrow(a)-1);a=subset(a,panel=="True")
rin=scan('private/rin.tsv',quiet=T)
ans=list()
for(c in unique(a$cell)){
 d=read.delim(paste0('private/',c,'.tsv'))
 sets=regions_for_audit(d)
 for(i in which(a$cell==c)){
  key=a[i,];d$y=d[[paste0('g',key$idx)]]
  for(t in names(sets)){
   x=d[sets[[t]],];h=audit_design(x,key$axis)
   h$X=cbind(h$X,x$ph-6.6,rin[x$id+1]-mean(rin))
   fit=audit_fast(h)
   ans[[length(ans)+1]]=data.frame(key[,1:4],scenario='ph_RIN',model=t,n=length(unique(x$id)),rows=nrow(x),status=fit$status,beta=fit$beta,se=fit$se,min_reg=NA_real_,max_reg=NA_real_)
  }
 }
}
o=do.call(rbind,ans);print(table(o$status))
write.table(o,'results/rin_fit.tsv',quote=FALSE,row.names=FALSE,sep='\t')
