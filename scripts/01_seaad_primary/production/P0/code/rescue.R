options(digits=16)
for (u in c('nb2','models'))source(paste0('../v0.5_methods_audit/audit_toolkit/',u,'.R'))
b=commandArgs(TRUE)[1]
a=read.delim(paste0('private/rescue_',b,'.tsv'))
k=unique(a$cell)
d=setNames(lapply(k,function(c) read.delim(paste0('private/',c,'.tsv'))),k)
m=setNames(lapply(k,function(c) as.matrix(read.delim(paste0('private/',c,'_mask.tsv'),header=FALSE))),k)
run=function(i){
 t=a[i,];x=d[[t$cell]]
 x$y=x[[paste0('g',t$idx)]]
 use=m[[t$cell]][t$draw+1,x$id+1]==1
 if(t$j==1)use=use&x$region%in%c('DFC','MEC','MTG')
 base=audit_fast(audit_design(x[use,],t$axis))
 data.frame(t,status=base$status,reference=base$beta)
}
g=do.call(rbind,parallel::mclapply(seq_len(nrow(a)),run,mc.cores=if (b=='700') 7 else 3))
print(table(g$role,g$status));print(max(abs(g$cpp-g$reference),na.rm=T))
write.table(g,paste0('results/refit_',b,'.tsv'),sep='\t',quote=F,row.names=F)
