for(u in c('nb2','models'))source(paste0('../v0.5_methods_audit/audit_toolkit/',u,'.R'))
a=read.delim('results/locked.tsv');a$idx=0:(nrow(a)-1);a=subset(a,panel=="True")
ans=list()
for(c in unique(a$cell)){
 f=read.delim(paste0('private/',c,'.tsv'))
 pure=read.delim(paste0('private/',c,'_gex.tsv'))
 for(i in which(a$cell==c)){
  key=a[i,]
  for(label in c('ph_PC','separate_multi','pure_V31')){
   d=if(label=='pure_V31')pure else f
   d$y=d[[paste0('g',key$idx)]]
   sets=regions_for_audit(d)
   for(t in if(label=='pure_V31')c('M2','M3')else names(sets)){
    x=d[sets[[t]],];h=audit_design(x,key$axis)
    if(label=='pure_V31')h$X=h$X[,colnames(h$X)!='tech']
    if(label=='ph_PC')h$X=cbind(h$X,x$ph-6.6,x$pc1,x$pc2,x$pc3)
    if(label=='separate_multi')h$X=cbind(h$X,h$X[,'tech']*(x$region=='MTG'))
    fit=audit_fast(h)
    ans[[length(ans)+1]]=data.frame(key[,1:4],scenario=label,model=t,n=length(unique(x$id)),rows=nrow(x),status=fit$status,beta=fit$beta,se=fit$se,min_reg=NA_real_,max_reg=NA_real_)
   }
  }
 }
}
o=do.call(rbind,ans);print(table(o$scenario,o$status))
write.table(o,'results/technical.tsv',quote=FALSE,row.names=FALSE,sep='\t')
