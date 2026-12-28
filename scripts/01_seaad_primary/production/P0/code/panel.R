options(digits=16)
for(u in c('nb2','models'))source(paste0('../v0.5_methods_audit/audit_toolkit/',u,'.R'))
a=read.delim("results/locked.tsv"); a$idx=0:(nrow(a)-1); a=subset(a,panel=="True")
# independent filtering contrast only for prespecified panel.
core=c('DFC','MEC','MTG')
classes=unique(a$cell)
D=setNames(lapply(classes,function(c)read.delim(paste0('private/',c,'.tsv'))),classes)
one=function(i){
 t=a[i,]; x=D[[t$cell]]; x$y=x[[paste0('g',t$idx)]]
 # protein-matched genes only, alternative size factor derived from matched strict panel here avoided
 test=function(label,cc=core){
  z=x
  if(label=='exclude_SA')z=subset(x,SA==0)
  if(label=='nuc100')z=subset(x,nuc>=100)
  if(label=='support'){
   keep=regions_for_audit(x,cc)$M3;lim=range(x[[t$axis]][keep]);z=x[x[[t$axis]]>=lim[1]&x[[t$axis]]<=lim[2],]
  }
  mask=regions_for_audit(z,cc)
  run=function(model){
   q=z[mask[[model]],];n=length(unique(q$id));j=nrow(q)
   bad=function(status)data.frame(scenario=label,model=model,n=n,rows=j,status=status,beta=NA_real_,se=NA_real_,min_reg=NA_real_,max_reg=NA_real_)
   if(n<50||sum(table(q$id)>=2)<20||min(table(q$region))<10)return(bad('coverage'))
   eq=label%in%c('equal','support')
   h=audit_design(q,t$axis,type=if(eq)'interaction' else 'main')
   if(label%in%c('ph','ph_ht','ph_ht_PC','SA_adjust'))h$X=cbind(h$X,ph=q$ph-6.6)
   if(label%in%c('ph_ht','ph_ht_PC'))h$X=cbind(h$X,ht=q$ht-ave(q$ht,q$region))
   if(label=='ph_ht_PC')h$X=cbind(h$X,q$pc1,q$pc2,q$pc3)
   if(label=='SA_adjust')h$X=cbind(h$X,q$SA)
   if(label=='median_ratio')h$off=log(q$alt)
   f=audit_fast(h)
   if(f$status!='OK')return(bad(f$status))
   L=rep(0,length(f$coef));L[2]=1;mn=mx=NA_real_
   if(eq){
    ii=grep(':',names(f$coef),fixed=TRUE);stopifnot(length(ii)==2);L[ii]=1/3
    slopes=f$coef[2]+c(0,f$coef[ii]);mn=min(slopes);mx=max(slopes)
   }
   data.frame(scenario=label,model=model,n=n,rows=j,status='OK',beta=sum(L*f$coef),se=sqrt(drop(t(L)%*%f$cov%*%L)),min_reg=mn,max_reg=mx)
  }
  do.call(rbind,lapply(if(label%in%c('equal','support'))c('M2','M3')else if(startsWith(label,'core_'))c('M2','M3','M4')else c('M1','M2','M3','M4'),run))
 }
 x$alt=read.delim(paste0('private/',t$cell,'_norm.tsv'))$alt
 l=lapply(c('exclude_SA','nuc100','ph','ph_ht','ph_ht_PC','SA_adjust','median_ratio','equal','support'),test)
 for(k in core)l[[length(l)+1]]=test(paste0('core_no_',k),setdiff(core,k))
 data.frame(t[,c('gene','cell','axis','event')],do.call(rbind,l))
}
ans=do.call(rbind,parallel::mclapply(seq_len(nrow(a)),one,mc.cores=3))
print(table(ans$scenario,ans$status))
write.table(ans,'results/nb_panel.tsv',sep='\t',row.names=FALSE,quote=FALSE)
