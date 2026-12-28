source('../v0.5_methods_audit/audit_toolkit/models.R')
source('../../N13/Fig3_SEAAD_03/package.R')
options(digits=16)
z=subset(read.delim('results/refit_0.tsv'),role=='verify')
z=z[!duplicated(z[,c('cell','axis','j')]),]
work=function(i){
 t=z[i,];x=read.delim(paste0('private/',t$cell,'.tsv'))
 x$y=x[[paste0('g',t$idx)]]
 m=read.delim(paste0('private/',t$cell,'_mask.tsv'),header=FALSE)
 use=as.matrix(m)[t$draw+1,x$id+1]==1
 if(t$j==1)use=use&x$region%in%c('DFC','MEC','MTG')
 h=audit_design(x[use,],t$axis)
 for(j in 1:3){
  fit=tryCatch(ga(h,25,j),error=function(e)list(valid="error",beta=NA_real_,max_abs_score=NA_real_))
  if(fit$valid=='OK')break
 }
 data.frame(t,GA_status=fit$valid,GA_beta=fit$beta,GA_score=fit$max_abs_score,starts=j)
}
a=do.call(rbind,parallel::mclapply(1:nrow(z),work,mc.cores=2))
print(table(a$GA_status)); print(max(abs(a$cpp-a$GA_beta)[a$GA_status=='OK']))
write.table(a,'results/GLMMadaptive.tsv',row.names=FALSE,quote=FALSE,sep='\t')
